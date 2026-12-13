"""Delta-surrogate transition-state search (Delta-Sella) for quarry.

Combines a fast conservative baseline potential (e.g., an OMol25-trained
energy-conserving MLIP such as OrbMol-conservative, a cheap lower-tier QM
method, or a zero baseline for pure GP-Sella) with an online exact
derivative-observation Gaussian Process learning the residual:

    Delta E(x) = E_target(x) - E_base(x)
    Delta g(x) = grad_x Delta E(x) = F_base(x) - F_target(x)

All inner saddle-point iterations run on the cheap conservative surrogate
``E_base + Delta E_hat`` inside an adaptive trust radius, while convergence is
gated strictly fail-closed on the *unwrapped* target DFT forces.  MLIPs and
surrogates propose geometries; exact DFT owns every accepted stationary point.
"""

from __future__ import annotations

import math
import sys
import threading
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
from scipy.linalg import cho_factor, cho_solve, solve_triangular

from quarry.clusters import Cluster
from quarry.pipeline import DftSettings
from quarry.ts import (
    make_ase_calculator,
    saddle_search_frozen_indices,
)

_DEFAULT_LENGTHSCALE_GRID = (0.35, 0.55, 0.85, 1.30, 2.00)


def _movable_indices(n_atoms: int, frozen_indices: list[int] | None) -> list[int]:
    frozen = set(frozen_indices or ())
    return [i for i in range(n_atoms) if i not in frozen]


def _force_fmax(forces: np.ndarray, frozen_indices: list[int] | None) -> float:
    """Per-atom Euclidean force norm maximum over movable atoms (eV/A)."""
    arr = np.asarray(forces, dtype=float).copy()
    if frozen_indices:
        arr[np.asarray(sorted(frozen_indices), dtype=int)] = 0.0
    if arr.size == 0:
        return 0.0
    norms = np.linalg.norm(arr, axis=1)
    return float(np.max(norms))


def _max_atom_disp(
    coords_a: np.ndarray,
    coords_b: np.ndarray,
    movable: list[int],
) -> float:
    if not movable:
        return 0.0
    idx = np.asarray(movable, dtype=int)
    return float(np.max(np.linalg.norm(coords_a[idx] - coords_b[idx], axis=1)))


def _kabsch_align_to_reference(
    coords: np.ndarray,
    reference: np.ndarray,
    *,
    forces: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray | None]:
    """Align ``coords`` (and optionally ``forces``) rigidly onto ``reference``."""
    ref_com = reference.mean(axis=0)
    cur_com = coords.mean(axis=0)
    p = coords - cur_com
    q = reference - ref_com
    cov = p.T @ q
    u, _, vt = np.linalg.svd(cov)
    d = np.linalg.det(vt.T @ u.T)
    sign = np.diag([1.0, 1.0, -1.0 if d < 0.0 else 1.0])
    rot = u @ sign @ vt  # p @ rot aligns p onto q
    aligned = p @ rot + ref_com
    aligned_forces = forces @ rot if forces is not None else None
    return aligned, aligned_forces


@dataclass(frozen=True)
class DeltaGPHyperparams:
    """Kernel hyperparameters for the RBF energy+force residual GP."""

    lengthscale: float = 0.85  # Angstrom
    signal_std: float = 0.50  # eV
    energy_noise: float = 1.0e-4  # eV
    grad_noise: float = 1.0e-3  # eV/A

    def __post_init__(self) -> None:
        if not np.isfinite(self.lengthscale) or self.lengthscale <= 0.0:
            raise ValueError("lengthscale must be finite and positive")
        if not np.isfinite(self.signal_std) or self.signal_std <= 0.0:
            raise ValueError("signal_std must be finite and positive")
        if not np.isfinite(self.energy_noise) or self.energy_noise < 0.0:
            raise ValueError("energy_noise must be finite and non-negative")
        if not np.isfinite(self.grad_noise) or self.grad_noise < 0.0:
            raise ValueError("grad_noise must be finite and non-negative")


class DeltaGP:
    """Exact energy + gradient Squared-Exponential Gaussian Process in R^D.

    Models ``Delta E(x) = mu_0 + f(x)`` with ``f ~ GP(0, k(x, x'))`` where
    ``k(x, x') = sigma_f^2 * exp(-||x - x'||^2 / (2 * l^2))``.

    Because exact gradient observations are incorporated via analytical kernel
    derivatives, predictions are strictly conservative:
    ``predict_energy_and_grad(x)[1] == grad_x predict_energy_and_grad(x)[0]``
    to machine precision, and the analytical Hessian is available in closed form.
    """

    def __init__(
        self,
        dim: int,
        *,
        hyperparams: DeltaGPHyperparams | None = None,
        tune_lengthscale: bool = True,
        lengthscale_grid: tuple[float, ...] = _DEFAULT_LENGTHSCALE_GRID,
        max_observations: int | None = None,
        max_matrix_dim: int = 2400,
        tune_every: int = 3,
    ) -> None:
        if dim <= 0:
            raise ValueError("DeltaGP dimension must be positive")
        if max_observations is not None and max_observations < 2:
            raise ValueError("max_observations must be at least 2")
        if max_matrix_dim < 2 * (1 + dim):
            max_matrix_dim = 2 * (1 + dim)
        if tune_every < 1:
            raise ValueError("tune_every must be at least 1")
        self.dim = int(dim)
        self._base_hyperparams = hyperparams or DeltaGPHyperparams()
        self.hyperparams = self._base_hyperparams
        self.tune_lengthscale = bool(tune_lengthscale)
        self.lengthscale_grid = tuple(float(v) for v in lengthscale_grid)
        if not self.lengthscale_grid or any(v <= 0.0 for v in self.lengthscale_grid):
            raise ValueError("lengthscale_grid must contain positive floats")
        dim_cap = max(2, max_matrix_dim // (1 + self.dim))
        self.max_observations = (
            min(int(max_observations), dim_cap)
            if max_observations is not None
            else dim_cap
        )
        self.tune_every = int(tune_every)
        self._last_tuned_obs_count: int = 0

        self._xs: list[np.ndarray] = []
        self._es: list[float] = []
        self._gs: list[np.ndarray] = []

        # Fitted state
        self._mu0: float = 0.0
        self._cho: tuple[np.ndarray, bool] | None = None
        self._alpha_e: np.ndarray | None = None  # (M_fit,)
        self._alpha_g: np.ndarray | None = None  # (M_fit, D)
        self._X: np.ndarray | None = None  # (M_fit, D)

    @property
    def n_obs(self) -> int:
        return len(self._xs)

    def add_observation(
        self,
        x: np.ndarray,
        delta_e: float,
        delta_g: np.ndarray,
        *,
        refit: bool = True,
    ) -> None:
        """Append one exact residual ``(x, Delta E, grad Delta E)`` observation."""
        x_vec = np.asarray(x, dtype=float).reshape(-1)
        g_vec = np.asarray(delta_g, dtype=float).reshape(-1)
        if x_vec.shape != (self.dim,) or g_vec.shape != (self.dim,):
            raise ValueError(
                f"Expected vectors of length {self.dim}, "
                f"got {x_vec.shape}/{g_vec.shape}"
            )
        if not (
            np.all(np.isfinite(x_vec))
            and np.isfinite(delta_e)
            and np.all(np.isfinite(g_vec))
        ):
            raise ValueError("DeltaGP observation contains non-finite values")
        self._xs.append(x_vec.copy())
        self._es.append(float(delta_e))
        self._gs.append(g_vec.copy())
        if refit:
            try:
                self.fit()
            except BaseException:
                self._xs.pop()
                self._es.pop()
                self._gs.pop()
                raise

    def _build_kernel_matrix(
        self,
        X: np.ndarray,
        lengthscale: float,
        signal_std: float,
        energy_noise: float,
        grad_noise: float,
    ) -> np.ndarray:
        """Assemble the ``M*(1+D) x M*(1+D)`` energy+gradient covariance."""
        m, d = X.shape
        b = 1 + d
        inv_l2 = 1.0 / (lengthscale * lengthscale)
        sf2 = signal_std * signal_std

        diffs = X[:, None, :] - X[None, :, :]  # (M, M, D)
        r2 = np.sum(diffs * diffs, axis=-1)  # (M, M)
        k_mat = sf2 * np.exp(-0.5 * r2 * inv_l2)  # (M, M)
        k_inv_l2 = k_mat * inv_l2

        blocks = np.empty((m, b, m, b), dtype=float)
        blocks[:, 0, :, 0] = k_mat
        # d/dx_j k(x_i, x_j) = +(k / l^2) (x_i - x_j)
        blocks[:, 0, :, 1:] = k_inv_l2[:, :, None] * diffs
        # d/dx_i k(x_i, x_j) = -(k / l^2) (x_i - x_j)
        blocks[:, 1:, :, 0] = -np.swapaxes(blocks[:, 0, :, 1:], 1, 2)
        # d^2/(dx_i dx_j) k = (k / l^2) (I - diff diff^T / l^2)
        eye_d = np.eye(d, dtype=float)
        outer_diffs = diffs[:, :, :, None] * diffs[:, :, None, :]  # (M, M, D, D)
        blocks[:, 1:, :, 1:] = np.swapaxes(
            k_inv_l2[:, :, None, None]
            * (eye_d[None, None, :, :] - inv_l2 * outer_diffs),
            1,
            2,
        )

        K = blocks.reshape(m * b, m * b)
        e_var = energy_noise * energy_noise
        g_var = grad_noise * grad_noise
        diag_noise = np.full(m * b, g_var, dtype=float)
        diag_noise[::b] = e_var
        K[np.diag_indices(m * b)] += diag_noise
        return K

    def _pack_targets(
        self, es: list[float], gs: list[np.ndarray]
    ) -> tuple[np.ndarray, float]:
        m = len(es)
        b = 1 + self.dim
        mu0 = float(np.mean(es))
        y = np.empty(m * b, dtype=float)
        for i in range(m):
            base = i * b
            y[base] = es[i] - mu0
            y[base + 1 : base + b] = gs[i]
        return y, mu0

    def _fit_for_params(
        self,
        X: np.ndarray,
        y: np.ndarray,
        lengthscale: float,
        signal_std: float,
    ) -> tuple[tuple[np.ndarray, bool], np.ndarray, float]:
        """Cholesky factorize and compute exact log marginal likelihood."""
        hp = self._base_hyperparams
        e_noise = hp.energy_noise
        g_noise = hp.grad_noise
        jitter_scale = 1.0
        cho = None
        for attempt in range(6):
            # When explicit noise is zero, only inject tiny rescue jitter after
            # the exact noiseless factorization fails (and never if exact
            # duplicate points exist at zero noise).
            if attempt == 0 or (e_noise > 0.0 and g_noise > 0.0):
                cur_e_noise = e_noise * jitter_scale
                cur_g_noise = g_noise * jitter_scale
            else:
                break
            K = self._build_kernel_matrix(
                X,
                lengthscale=lengthscale,
                signal_std=signal_std,
                energy_noise=cur_e_noise,
                grad_noise=cur_g_noise,
            )
            try:
                cho = cho_factor(K, lower=True, check_finite=False)
                break
            except np.linalg.LinAlgError:
                jitter_scale *= 3.0
        if cho is None:
            raise RuntimeError("DeltaGP kernel matrix failed Cholesky factorization")
        alpha = cho_solve(cho, y, check_finite=False)
        logdet = 2.0 * float(np.sum(np.log(np.diag(cho[0]))))
        n = y.size
        lml = -0.5 * (float(np.dot(y, alpha)) + logdet + n * math.log(2.0 * math.pi))
        return cho, alpha, lml

    def fit(self) -> None:
        """Fit (and periodically empirical-Bayes tune) the active residual GP window."""
        if not self._xs:
            self._cho = None
            self._alpha_e = None
            self._alpha_g = None
            self._X = None
            self._last_tuned_obs_count = 0
            return

        win = slice(-self.max_observations, None)
        xs_win = self._xs[win]
        es_win = self._es[win]
        gs_win = self._gs[win]

        X = np.vstack(xs_win)
        y, mu0 = self._pack_targets(es_win, gs_win)
        hp = self._base_hyperparams

        grad_rms = float(np.sqrt(np.mean(np.concatenate(gs_win) ** 2)))
        e_span = float(np.max(es_win) - np.min(es_win)) if len(es_win) > 1 else 0.0
        active_l = (
            self.hyperparams.lengthscale
            if self._last_tuned_obs_count > 0
            else hp.lengthscale
        )
        default_sf = max(
            1e-3, min(50.0, max(hp.signal_std, e_span, grad_rms * active_l))
        )

        best_l = active_l
        best_sf = (
            self.hyperparams.signal_std
            if self._last_tuned_obs_count > 0
            else default_sf
        )
        best_cho, best_alpha, best_lml = self._fit_for_params(X, y, best_l, best_sf)

        total_obs = len(self._xs)
        should_tune = (
            self.tune_lengthscale
            and len(xs_win) >= 3
            and (
                self._last_tuned_obs_count == 0
                or (total_obs - self._last_tuned_obs_count) >= self.tune_every
            )
        )
        if should_tune:
            candidates = tuple(dict.fromkeys((hp.lengthscale, *self.lengthscale_grid)))
            for cand_l in candidates:
                sf_probe = max(1e-3, min(50.0, max(e_span, grad_rms * cand_l)))
                try:
                    _, alpha_u, _ = self._fit_for_params(X, y, cand_l, sf_probe)
                except RuntimeError:
                    continue
                quad = float(np.dot(y, alpha_u))
                scale_factor = math.sqrt(max(1e-4, quad / max(1, y.size)))
                cand_sf = max(1e-3, min(50.0, sf_probe * scale_factor))
                try:
                    cho_c, alpha_c, lml_c = self._fit_for_params(X, y, cand_l, cand_sf)
                except RuntimeError:
                    continue
                if lml_c > best_lml:
                    best_lml = lml_c
                    best_l = cand_l
                    best_sf = cand_sf
                    best_cho = cho_c
                    best_alpha = alpha_c
            self._last_tuned_obs_count = total_obs

        m = len(xs_win)
        b = 1 + self.dim
        reshaped = best_alpha.reshape(m, b)
        self.hyperparams = replace(hp, lengthscale=best_l, signal_std=best_sf)
        self._mu0 = mu0
        self._X = X
        self._cho = best_cho
        self._alpha_e = reshaped[:, 0].copy()
        self._alpha_g = reshaped[:, 1:].copy()

    def predict(
        self,
        x: np.ndarray,
        *,
        with_std: bool = False,
        with_hessian: bool = False,
    ) -> dict[str, Any]:
        """Predict residual energy, exact gradient, and optional std / Hessian."""
        x_vec = np.asarray(x, dtype=float).reshape(-1)
        if x_vec.shape != (self.dim,):
            raise ValueError(f"Expected vector of length {self.dim}, got {x_vec.shape}")
        if self._X is None or self._alpha_e is None or self._alpha_g is None:
            out: dict[str, Any] = {
                "energy": 0.0,
                "gradient": np.zeros(self.dim, dtype=float),
            }
            if with_std:
                hp = self.hyperparams
                out["energy_std"] = hp.signal_std
                out["force_std"] = np.full(
                    self.dim, hp.signal_std / hp.lengthscale, dtype=float
                )
            if with_hessian:
                out["hessian"] = np.zeros((self.dim, self.dim), dtype=float)
            return out

        hp = self.hyperparams
        inv_l2 = 1.0 / (hp.lengthscale * hp.lengthscale)
        sf2 = hp.signal_std * hp.signal_std

        diffs = x_vec[None, :] - self._X  # (M, D)
        r2 = np.sum(diffs * diffs, axis=1)  # (M,)
        k = sf2 * np.exp(-0.5 * r2 * inv_l2)  # (M,)
        dot_ag = np.sum(diffs * self._alpha_g, axis=1)  # (M,)
        c = self._alpha_e + inv_l2 * dot_ag  # (M,)

        pred_e = self._mu0 + float(np.dot(k, c))
        k_inv_l2 = k * inv_l2
        pred_g = np.sum(
            k_inv_l2[:, None] * (self._alpha_g - c[:, None] * diffs), axis=0
        )

        result: dict[str, Any] = {"energy": pred_e, "gradient": pred_g}

        m_fit = len(self._X)
        if with_hessian:
            d = self.dim
            hess = np.zeros((d, d), dtype=float)
            eye_d = np.eye(d, dtype=float)
            for m in range(m_fit):
                km = float(k_inv_l2[m])
                cm = float(c[m])
                dm = diffs[m]
                ag = self._alpha_g[m]
                hess += km * (
                    -cm * eye_d
                    - inv_l2 * (np.outer(dm, ag) + np.outer(ag, dm))
                    + (cm * inv_l2) * np.outer(dm, dm)
                )
            result["hessian"] = 0.5 * (hess + hess.T)

        if with_std:
            if self._cho is None:
                raise RuntimeError("DeltaGP Cholesky factor is unavailable")
            L = self._cho[0]
            d = self.dim
            b = 1 + d
            # Energy cross-covariance k_* (M_fit*b,)
            k_star_e = np.empty(m_fit * b, dtype=float)
            for i in range(m_fit):
                base = i * b
                k_star_e[base] = k[i]
                k_star_e[base + 1 : base + b] = k_inv_l2[i] * diffs[i]
            v_e = solve_triangular(L, k_star_e, lower=True, check_finite=False)
            e_var = max(0.0, sf2 - float(np.dot(v_e, v_e)))
            result["energy_std"] = math.sqrt(e_var)

            # Force/gradient cross-covariance K_{*g} (M_fit*b, D)
            K_star_g = np.empty((m_fit * b, d), dtype=float)
            eye_d = np.eye(d, dtype=float)
            for i in range(m_fit):
                base = i * b
                diff = diffs[i]
                ki = float(k_inv_l2[i])
                # Row 0: cov(E_i, g_*) = d/dx_* k(x_i, x_*) = -(k/l^2)(x_* - x_i)
                K_star_g[base, :] = -ki * diff
                # Rows 1..D: cov(g_i, g_*) = (k/l^2)(I - diff diff^T / l^2)
                K_star_g[base + 1 : base + b, :] = ki * (
                    eye_d - inv_l2 * np.outer(diff, diff)
                )
            V_g = solve_triangular(L, K_star_g, lower=True, check_finite=False)
            g_var = np.maximum(0.0, sf2 * inv_l2 - np.sum(V_g * V_g, axis=0))
            result["force_std"] = np.sqrt(g_var)

        return result


def make_zero_baseline_calculator():
    """Trivial zero-energy baseline ASE calculator (enables pure GP-Sella)."""
    from ase.calculators.calculator import Calculator, all_changes

    class ZeroBaselineCalculator(Calculator):
        implemented_properties = ["energy", "forces"]

        def __init__(self) -> None:
            super().__init__()
            self._lock = threading.RLock()

        def calculate(
            self, atoms=None, properties=("energy",), system_changes=all_changes
        ):
            with self._lock:
                super().calculate(atoms, properties, system_changes)
                if atoms is None:
                    raise ValueError("ZeroBaselineCalculator requires Atoms")
                self.results = {
                    "energy": 0.0,
                    "forces": np.zeros_like(atoms.positions, dtype=float),
                }

    return ZeroBaselineCalculator()


def make_orbmol_calculator(
    *,
    charge: int = 0,
    spin: int = 0,
    model: str = "orb_v3_conservative_omol",
    device: str | None = None,
    precision: str = "float64",
    compile: bool = False,
):
    """Conservative OMol25-trained OrbMol ASE calculator (Apache-2.0).

    Translates quarry/PySCF's ``spin = 2S`` convention to OrbMol's spin
    multiplicity ``2S + 1`` automatically via ``atoms.info``. Requires the
    optional ``mlip`` extra (``orb-models`` + ``torch``).

    Supported ``model`` names include ``"orb_v3_conservative_omol"`` and
    ``"orbmol_v2"`` (learnable long-range electrostatics, ideal for charged
    aluminosilicate clusters). Defaults to ``precision="float64"`` because
    silicate total energies (~-30,000 eV) suffer significant finite-difference
    quantization noise under float32/TF32 during Sella's Lanczos curvature
    probes, and ``compile=False`` so startup stays fast and GPU memory coexists
    cleanly with GPU4PySCF.
    """
    try:
        import torch
        from ase.calculators.calculator import Calculator, all_changes
        from orb_models.forcefield import pretrained

        try:
            from orb_models.forcefield.inference.calculator import ORBCalculator
        except ImportError:  # orb-models < 0.7 layout
            from orb_models.forcefield.calculator import ORBCalculator
    except ImportError as exc:
        raise ImportError(
            "OrbMol requires the optional 'mlip' dependency ('orb-models' + 'torch'). "
            "Install with: uv sync --extra mlip"
        ) from exc

    resolved_device = device or ("cuda" if torch.cuda.is_available() else "cpu")
    loader = getattr(pretrained, model, None)
    if loader is None:
        raise ValueError(f"Unknown orb_models pretrained model '{model}'")
    try:
        loaded = loader(device=resolved_device, precision=precision, compile=compile)
    except TypeError:
        loaded = loader(device=resolved_device, precision=precision)
    if isinstance(loaded, tuple):
        orbff, atoms_adapter = loaded
        inner = ORBCalculator(
            orbff, atoms_adapter=atoms_adapter, device=resolved_device
        )
    else:
        inner = ORBCalculator(loaded, device=resolved_device)
    multiplicity = int(spin) + 1  # PySCF spin = 2S -> multiplicity = 2S + 1

    class QuarryOrbMolCalculator(Calculator):
        implemented_properties = ["energy", "forces"]

        def __init__(self) -> None:
            super().__init__()
            self._lock = threading.RLock()
            self.eval_calls = 0
            self.model_name = model
            self.device = resolved_device

        def calculate(
            self, atoms=None, properties=("energy",), system_changes=all_changes
        ):
            with self._lock:
                super().calculate(atoms, properties, system_changes)
                if atoms is None:
                    raise ValueError("QuarryOrbMolCalculator requires Atoms")
                work = atoms.copy()
                work.info["charge"] = int(charge)
                work.info["spin"] = multiplicity
                work.pbc = False
                inner.calculate(work, ("energy", "forces"), all_changes)
                self.eval_calls += 1
                self.results = {
                    "energy": float(np.asarray(inner.results["energy"]).reshape(-1)[0]),
                    "forces": np.asarray(inner.results["forces"], dtype=float).copy(),
                }

    return QuarryOrbMolCalculator()


def make_delta_surrogate_calculator(
    baseline_calculator: Any,
    delta_gp: DeltaGP,
    *,
    movable_indices: list[int],
    frozen_indices: list[int] | None = None,
):
    """Conservative ASE calculator returning ``baseline + DeltaGP``."""
    from ase.calculators.calculator import Calculator, all_changes

    movable = np.asarray(movable_indices, dtype=int)
    frozen = np.asarray(sorted(frozen_indices or ()), dtype=int)

    class DeltaSurrogateCalculator(Calculator):
        implemented_properties = ["energy", "forces"]

        def __init__(self) -> None:
            super().__init__()
            self._lock = threading.RLock()
            self.eval_calls = 0
            self.last_energy_std = 0.0
            self.last_max_force_std = 0.0

        def calculate(
            self, atoms=None, properties=("energy",), system_changes=all_changes
        ):
            with self._lock:
                super().calculate(atoms, properties, system_changes)
                if atoms is None:
                    raise ValueError("DeltaSurrogateCalculator requires Atoms")
                base_e, base_f = _eval_calculator_atomic(baseline_calculator, atoms)

                x = atoms.positions[movable].reshape(-1)
                pred = delta_gp.predict(x, with_std=True)
                delta_e = float(pred["energy"])
                delta_g = np.asarray(pred["gradient"], dtype=float).reshape(-1, 3)

                forces = base_f.copy()
                forces[movable] -= delta_g  # F_target = F_base - grad(Delta E)
                if frozen.size:
                    forces[frozen] = 0.0

                self.eval_calls += 1
                self.last_energy_std = float(pred["energy_std"])
                f_std = np.asarray(pred["force_std"], dtype=float).reshape(-1, 3)
                self.last_max_force_std = (
                    float(np.max(np.linalg.norm(f_std, axis=1))) if f_std.size else 0.0
                )
                self.results = {
                    "energy": base_e + delta_e,
                    "forces": forces,
                }

    return DeltaSurrogateCalculator()


_CALC_LOCKS: dict[int, threading.RLock] = {}
_CALC_LOCKS_GUARD = threading.Lock()


def _calculator_lock(calc: Any) -> threading.RLock:
    lock = getattr(calc, "_lock", None)
    if lock is not None:
        return lock
    key = id(calc)
    with _CALC_LOCKS_GUARD:
        if key not in _CALC_LOCKS:
            _CALC_LOCKS[key] = threading.RLock()
        return _CALC_LOCKS[key]


def _eval_calculator_atomic(calc: Any, atoms: Any) -> tuple[float, np.ndarray]:
    """Serialize calculator execution and result readout as one critical section."""
    from ase.calculators.calculator import all_changes

    with _calculator_lock(calc):
        calc.calculate(atoms, ("energy", "forces"), all_changes)
        energy_val = float(calc.results["energy"])
        forces_val = np.asarray(calc.results["forces"], dtype=float).copy()
    return energy_val, forces_val


def _is_sella_zero_step_assertion(err: AssertionError) -> bool:
    """True only when Sella itself asserts on a zero-norm RestrictedAtomicStep."""
    tb = err.__traceback__
    last_tb = None
    while tb is not None:
        last_tb = tb
        tb = tb.tb_next
    if last_tb is None:
        return False
    filename = last_tb.tb_frame.f_code.co_filename.replace("\\", "/").lower()
    return "/sella/" in filename or filename.endswith("sella.py")


def _in_trust_region(
    coords: np.ndarray,
    *,
    history: list[np.ndarray],
    anchor: np.ndarray,
    movable: list[int],
    trust_radius: float,
    outer_disp_cap: float,
) -> bool:
    nearest = min(_max_atom_disp(coords, prev, movable) for prev in history)
    anchor_disp = _max_atom_disp(coords, anchor, movable)
    return nearest <= trust_radius + 1e-12 and anchor_disp <= outer_disp_cap + 1e-12


def _clamp_to_trust_region(
    start_in_bounds: np.ndarray,
    candidate: np.ndarray,
    *,
    history: list[np.ndarray],
    anchor: np.ndarray,
    movable: list[int],
    trust_radius: float,
    outer_disp_cap: float,
    align_ref: np.ndarray | None,
) -> tuple[np.ndarray, bool]:
    """Project an out-of-bounds candidate back onto the union of DFT trust balls."""
    if _in_trust_region(
        candidate,
        history=history,
        anchor=anchor,
        movable=movable,
        trust_radius=trust_radius,
        outer_disp_cap=outer_disp_cap,
    ):
        return candidate, False

    lo, hi = 0.0, 1.0
    best = start_in_bounds.copy()
    delta = candidate - start_in_bounds
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        trial = start_in_bounds + mid * delta
        if align_ref is not None:
            trial, _ = _kabsch_align_to_reference(trial, align_ref)
        if _in_trust_region(
            trial,
            history=history,
            anchor=anchor,
            movable=movable,
            trust_radius=trust_radius,
            outer_disp_cap=outer_disp_cap,
        ):
            best = trial
            lo = mid
        else:
            hi = mid
    return best, True


def _lowest_projected_curvature(
    coords: np.ndarray,
    *,
    symbols: list[str],
    calc: Any,
    search_frozen: list[int],
    internal: bool,
    mode: np.ndarray | None,
) -> float:
    """Evaluate Sella's lowest projected Hessian eigenvalue at ``coords``."""
    from ase import Atoms
    from ase.constraints import FixAtoms
    from sella import Sella

    probe_atoms = Atoms(symbols=symbols, positions=coords.copy())
    probe_atoms.calc = calc
    if search_frozen:
        probe_atoms.set_constraint(FixAtoms(indices=search_frozen))
    kwargs: dict[str, Any] = {
        "order": 1,
        "internal": internal,
        "logfile": "/dev/null",
    }
    if not internal and search_frozen:
        kwargs["proj_rot"] = False
        kwargs["proj_trans"] = False
    dyn = Sella(probe_atoms, **kwargs)
    if mode is not None:
        free_basis = dyn.pes.get_Ufree()
        if free_basis is not None:
            projected = mode.reshape(-1) @ np.asarray(free_basis)
            pnorm = float(np.linalg.norm(projected))
            if pnorm >= 1e-12:
                dyn.pes.v0 = projected / pnorm
    probe_atoms.get_forces()
    free_basis = dyn.pes.get_Ufree()
    if dyn.pes.v0 is None and free_basis is not None:
        g_free = np.asarray(dyn.pes.get_g(), dtype=float) @ np.asarray(free_basis)
        if float(np.linalg.norm(g_free)) < 1e-10 and g_free.size > 0:
            seed = np.arange(1, g_free.size + 1, dtype=float)
            dyn.pes.v0 = seed / float(np.linalg.norm(seed))
    dyn.pes.diag(**dyn.diagkwargs)
    evals = np.asarray(dyn.pes.get_HL_projected(dyn.pes.get_Unred()).evals, dtype=float)
    return float(evals[0]) if evals.size else float("nan")


def find_ts_delta(
    cluster: Cluster,
    settings: DftSettings,
    *,
    baseline_calculator: Any | None = None,
    baseline_name: str = "custom",
    fmax_ev_a: float = 0.02,
    max_dft_calls: int = 35,
    inner_max_steps: int = 120,
    initial_trust_radius_a: float = 0.12,
    min_trust_radius_a: float = 0.03,
    max_trust_radius_a: float = 0.40,
    initial_mode: np.ndarray | None = None,
    internal: bool = True,
    active_indices: list[int] | None = None,
    hyperparams: DeltaGPHyperparams | None = None,
    tune_lengthscale: bool = True,
    target_calculator: Any | None = None,
) -> tuple[Cluster, dict[str, Any]]:
    """Fail-closed Delta-Sella first-order saddle search.

    Minimizes exact target DFT energy/gradient calls by running Sella on the
    cheap conservative surrogate ``E_base + DeltaGP(E_DFT - E_base)`` inside an
    adaptive trust region around evaluated DFT points.

    Acceptance is strictly fail-closed: returns only when the *unwrapped*
    exact target calculator satisfies ``physical_fmax < fmax_ev_a`` over every
    atom that remains movable in the returned cluster AND projected saddle
    curvature is negative. When ``active_indices`` is supplied, the returned
    cluster preserves the active-subspace freeze set ``search_frozen`` so
    omitted spectators are never misrepresented as force-converged movable
    atoms. Supplied calculator instances are serialized per evaluation and
    should not be shared concurrently across unrelated searches.
    """
    from ase import Atoms
    from ase.calculators.calculator import Calculator, all_changes
    from ase.constraints import FixAtoms
    from sella import Sella

    if fmax_ev_a <= 0.0 or not np.isfinite(fmax_ev_a):
        raise ValueError("fmax_ev_a must be finite and positive")
    if max_dft_calls < 2:
        raise ValueError("max_dft_calls must be at least 2")
    if inner_max_steps <= 0:
        raise ValueError("inner_max_steps must be positive")
    if not (
        np.isfinite(min_trust_radius_a)
        and np.isfinite(initial_trust_radius_a)
        and np.isfinite(max_trust_radius_a)
        and 0.0 < min_trust_radius_a <= initial_trust_radius_a <= max_trust_radius_a
    ):
        raise ValueError(
            "trust radii must be finite and satisfy 0 < min <= initial <= max"
        )

    mode: np.ndarray | None = None
    if initial_mode is not None:
        mode = np.asarray(initial_mode, dtype=float)
        if mode.shape != cluster.coords.shape:
            raise ValueError(
                f"initial_mode shape mismatch: got {mode.shape}, "
                f"expected {cluster.coords.shape}"
            )
        if internal:
            raise ValueError("a Cartesian initial_mode requires internal=False")
        if not np.all(np.isfinite(mode)):
            raise ValueError("initial_mode contains non-finite values")
        mode_norm = float(np.linalg.norm(mode))
        if mode_norm < 1e-12:
            raise ValueError("initial_mode has zero norm")
        mode = mode / mode_norm

    search_frozen = saddle_search_frozen_indices(cluster, active_indices)
    returned_frozen = (
        list(search_frozen)
        if active_indices is not None
        else list(cluster.frozen_indices)
    )
    movable = _movable_indices(len(cluster.symbols), search_frozen)
    if not movable:
        raise ValueError("find_ts_delta requires at least one movable atom")
    movable_arr = np.asarray(movable, dtype=int)

    if baseline_calculator is None:
        base_calc = make_zero_baseline_calculator()
        resolved_baseline_name = "zero"
    else:
        base_calc = baseline_calculator
        resolved_baseline_name = str(getattr(base_calc, "model_name", baseline_name))

    dft_calc = (
        target_calculator
        if target_calculator is not None
        else make_ase_calculator(settings, cluster.charge, cluster.spin)
    )

    gp = DeltaGP(
        dim=3 * len(movable),
        hyperparams=hyperparams,
        tune_lengthscale=tune_lengthscale,
    )

    dft_coords_history: list[np.ndarray] = []
    dft_energy_history: list[float] = []
    dft_forces_history: list[np.ndarray] = []
    dft_fmax_history: list[float] = []
    trace: list[dict[str, Any]] = []
    total_surrogate_calls = 0

    align_free = not bool(search_frozen)
    ref_coords = cluster.coords.copy()

    def _eval_exact(
        coords: np.ndarray,
    ) -> tuple[float, np.ndarray, float, np.ndarray, float | None, float | None]:
        work_coords = coords.copy()
        if align_free and dft_coords_history:
            work_coords, _ = _kabsch_align_to_reference(work_coords, ref_coords)
        atoms = Atoms(symbols=cluster.symbols, positions=work_coords)
        e_dft, f_dft = _eval_calculator_atomic(dft_calc, atoms)
        if not (np.isfinite(e_dft) and np.all(np.isfinite(f_dft))):
            raise RuntimeError("target calculator returned non-finite energy or forces")

        e_base, f_base = _eval_calculator_atomic(base_calc, atoms)
        if not (np.isfinite(e_base) and np.all(np.isfinite(f_base))):
            raise RuntimeError(
                "baseline calculator returned non-finite energy or forces"
            )

        x_vec = work_coords[movable_arr].reshape(-1)
        pred_fmax: float | None = None
        force_pred_err: float | None = None
        if gp.n_obs > 0:
            pred_before = gp.predict(x_vec)
            pred_f = f_base.copy()
            pred_f[movable_arr] -= np.asarray(
                pred_before["gradient"], dtype=float
            ).reshape(-1, 3)
            if search_frozen:
                pred_f[np.asarray(search_frozen, dtype=int)] = 0.0
            pred_fmax = _force_fmax(pred_f, search_frozen)
            force_pred_err = _force_fmax(f_dft - pred_f, search_frozen)

        delta_e = e_dft - e_base
        delta_g = (f_base[movable_arr] - f_dft[movable_arr]).reshape(-1)
        gp.add_observation(x_vec, delta_e, delta_g)

        fmax = _force_fmax(f_dft, returned_frozen)
        dft_coords_history.append(work_coords)
        dft_energy_history.append(e_dft)
        dft_forces_history.append(f_dft)
        dft_fmax_history.append(fmax)
        return e_dft, f_dft, fmax, work_coords, pred_fmax, force_pred_err

    # Step 0: exact target evaluation at initial guess.
    e0, _, fmax0, coords0, _, _ = _eval_exact(cluster.coords)
    trace.append(
        {
            "dft_call": 1,
            "dft_energy_ev": e0,
            "dft_fmax_ev_a": fmax0,
            "step_disp_a": 0.0,
            "trust_radius_a": initial_trust_radius_a,
            "reason": "initial",
        }
    )
    if fmax0 < fmax_ev_a:
        # Never shortcut on forces alone: probe exact target projected curvature
        # within the remaining DFT call budget to distinguish a true saddle from
        # a force-converged minimum.
        class _BudgetProbeCalc(Calculator):
            implemented_properties = ["energy", "forces"]

            def calculate(
                self, atoms=None, properties=("energy",), system_changes=all_changes
            ) -> None:
                super().calculate(atoms, properties, system_changes)
                if atoms is None:
                    raise ValueError("BudgetProbeCalc requires Atoms")
                pos = atoms.positions.copy()
                if np.allclose(pos, coords0, atol=1e-12, rtol=0.0):
                    self.results = {
                        "energy": e0,
                        "forces": dft_forces_history[0].copy(),
                    }
                    return
                if len(dft_coords_history) >= max_dft_calls:
                    raise RuntimeError(
                        f"Delta-Sella exhausted {max_dft_calls} DFT calls while "
                        f"probing initial stationary-point curvature for {cluster.name}"
                    )
                ep, fp, _, _, _, _ = _eval_exact(pos)
                self.results = {"energy": ep, "forces": fp}

        lowest_curv0 = _lowest_projected_curvature(
            coords0,
            symbols=cluster.symbols,
            calc=_BudgetProbeCalc(),
            search_frozen=search_frozen,
            internal=internal,
            mode=mode,
        )
        if not np.isfinite(lowest_curv0) or lowest_curv0 >= -1e-6:
            raise RuntimeError(
                f"initial stationary geometry for {cluster.name} is not a "
                "first-order saddle "
                f"(lowest projected curvature {lowest_curv0:.6f} >= 0)"
            )
        return (
            replace(
                cluster,
                coords=coords0.copy(),
                frozen_indices=returned_frozen,
                name=f"{cluster.name}-delta-ts",
            ),
            {
                "method": "delta-sella-v1",
                "baseline": resolved_baseline_name,
                "dft_force_calls": len(dft_coords_history),
                "surrogate_force_calls": 0,
                "outer_iterations": 0,
                "physical_fmax_ev_a": fmax0,
                "unmasked_movable_fmax_ev_a": _force_fmax(
                    dft_forces_history[0], cluster.frozen_indices
                ),
                "active_subspace_frozen": active_indices is not None,
                "lowest_projected_curvature": lowest_curv0,
                "required_fmax_ev_a": fmax_ev_a,
                "final_energy_ev": e0,
                "gp_lengthscale_a": gp.hyperparams.lengthscale,
                "gp_signal_std_ev": gp.hyperparams.signal_std,
                "trace": trace,
            },
        )

    trust_radius = float(initial_trust_radius_a)
    surr_fmax_tol = min(fmax_ev_a * 0.25, 5e-3)
    last_stop_reason = "initial"
    last_pred_err = 0.0

    while len(dft_coords_history) < max_dft_calls:
        outer_iter = len(trace)
        # Continue from the latest evaluated point when walking along a clean
        # trust-region chain (saddle forces can rise transiently over an
        # inflection ridge), otherwise re-anchor at the lowest-fmax DFT point.
        best_idx = int(np.argmin(dft_fmax_history))
        best_fmax = dft_fmax_history[best_idx]
        if (
            last_stop_reason == "trust_boundary"
            and last_pred_err < 1.0
            and dft_fmax_history[-1] <= max(2.5 * best_fmax, 0.5)
        ):
            anchor_idx = len(dft_coords_history) - 1
        else:
            anchor_idx = best_idx
        anchor_coords = dft_coords_history[anchor_idx].copy()

        surr_calc = make_delta_surrogate_calculator(
            base_calc,
            gp,
            movable_indices=movable,
            frozen_indices=search_frozen,
        )
        atoms = Atoms(symbols=cluster.symbols, positions=anchor_coords.copy())
        atoms.calc = surr_calc
        if search_frozen:
            atoms.set_constraint(FixAtoms(indices=search_frozen))

        # Bound Sella's per-step trust radius so inner optimization walks
        # smoothly up to the active trust boundary without overshooting.
        # In Cartesian mode with frozen atoms, disable Sella's default rigid
        # rotation/translation projection so all 3*N_free DOFs remain active.
        step_cap = max(0.01, min(0.08, 0.5 * trust_radius))
        sella_kwargs: dict[str, Any] = {
            "order": 1,
            "internal": internal,
            "delta0": step_cap,
            "logfile": "/dev/null",
        }
        if not internal and search_frozen:
            sella_kwargs["proj_rot"] = False
            sella_kwargs["proj_trans"] = False
        dyn = Sella(atoms, **sella_kwargs)
        dyn.delta = min(float(dyn.delta), step_cap)

        if mode is not None:
            free_basis = dyn.pes.get_Ufree()
            if free_basis is None:
                raise RuntimeError("Sella did not expose a free-coordinate basis")
            projected = mode.reshape(-1) @ np.asarray(free_basis)
            pnorm = float(np.linalg.norm(projected))
            if pnorm < 1e-12:
                raise ValueError(
                    "initial_mode has no component in the free coordinate subspace"
                )
            dyn.pes.v0 = projected / pnorm

        stop_reason = "inner_max_steps"
        cand_coords = anchor_coords.copy()
        prev_in_bounds = anchor_coords.copy()
        prev_cur = anchor_coords.copy()
        stall_count = 0
        outer_disp_cap = max(0.80, 4.0 * trust_radius)
        align_target = ref_coords if align_free else None
        for _ in range(inner_max_steps):
            try:
                dyn.step()
            except AssertionError as exc:
                if not _is_sella_zero_step_assertion(exc):
                    raise
                if _force_fmax(atoms.get_forces(), search_frozen) >= surr_fmax_tol:
                    raise
                stop_reason = "surrogate_converged"
                break
            dyn.delta = min(float(dyn.delta), step_cap)
            cur = atoms.positions.copy()
            step_move = _max_atom_disp(cur, prev_cur, movable)
            prev_cur = cur
            if align_free:
                cur_aligned, _ = _kabsch_align_to_reference(cur, ref_coords)
            else:
                cur_aligned = cur

            # Enforce trust-ball containment BEFORE checking surrogate force
            # convergence so out-of-bounds candidates never reach DFT.
            clamped_coords, crossed_boundary = _clamp_to_trust_region(
                prev_in_bounds,
                cur_aligned,
                history=dft_coords_history,
                anchor=anchor_coords,
                movable=movable,
                trust_radius=trust_radius,
                outer_disp_cap=outer_disp_cap,
                align_ref=align_target,
            )
            if crossed_boundary:
                cand_coords = clamped_coords
                stop_reason = "trust_boundary"
                break

            prev_in_bounds = cur_aligned
            cand_coords = cur_aligned
            surr_fmax = _force_fmax(atoms.get_forces(), search_frozen)
            if surr_fmax < surr_fmax_tol:
                stop_reason = "surrogate_converged"
                break
            if step_move < 1e-6:
                stall_count += 1
                if stall_count >= 3:
                    stop_reason = "surrogate_stalled"
                    break
            else:
                stall_count = 0

        total_surrogate_calls += surr_calc.eval_calls
        torch_mod = sys.modules.get("torch")
        if (
            torch_mod is not None
            and hasattr(torch_mod, "cuda")
            and torch_mod.cuda.is_available()
        ):
            torch_mod.cuda.empty_cache()

        # Anti-duplication guard: if surrogate stalled on top of an existing DFT
        # point, nudge cleanly along the exact DFT force direction at anchor,
        # constrained strictly inside the active trust region.
        min_hist_disp = min(
            _max_atom_disp(cand_coords, prev, movable) for prev in dft_coords_history
        )
        if min_hist_disp < 1e-4:
            f_anchor = dft_forces_history[anchor_idx].copy()
            if search_frozen:
                f_anchor[np.asarray(search_frozen, dtype=int)] = 0.0
            fnorm = float(np.linalg.norm(f_anchor))
            if fnorm > 1e-12:
                nudge = min(0.01, 0.25 * trust_radius)
                unit_f = f_anchor / fnorm
                cand_plus = anchor_coords + nudge * unit_f
                plus_dist = min(
                    _max_atom_disp(cand_plus, prev, movable)
                    for prev in dft_coords_history
                )
                raw_nudge = (
                    cand_plus if plus_dist >= 1e-4 else anchor_coords - nudge * unit_f
                )
                cand_coords, _ = _clamp_to_trust_region(
                    anchor_coords,
                    raw_nudge,
                    history=dft_coords_history,
                    anchor=anchor_coords,
                    movable=movable,
                    trust_radius=trust_radius,
                    outer_disp_cap=outer_disp_cap,
                    align_ref=align_target,
                )
                stop_reason = "antidup_nudge"

        step_disp = _max_atom_disp(cand_coords, anchor_coords, movable)
        (
            e_dft,
            f_dft,
            fmax_dft,
            accepted_coords,
            pred_fmax,
            force_pred_err,
        ) = _eval_exact(cand_coords)
        if pred_fmax is None or force_pred_err is None:
            raise RuntimeError("DeltaGP prior observation missing before outer step")
        last_stop_reason = stop_reason
        last_pred_err = force_pred_err

        # Adaptive trust-radius update based on true force prediction accuracy.
        if force_pred_err < max(0.05, 2.0 * fmax_ev_a):
            trust_radius = min(max_trust_radius_a, trust_radius * 1.4)
        elif force_pred_err > max(0.35, 10.0 * fmax_ev_a):
            trust_radius = max(min_trust_radius_a, trust_radius * 0.5)

        trace.append(
            {
                "dft_call": len(dft_coords_history),
                "dft_energy_ev": e_dft,
                "dft_fmax_ev_a": fmax_dft,
                "surrogate_fmax_ev_a": pred_fmax,
                "force_pred_err_ev_a": force_pred_err,
                "step_disp_a": step_disp,
                "trust_radius_a": trust_radius,
                "reason": stop_reason,
                "gp_lengthscale_a": gp.hyperparams.lengthscale,
            }
        )

        if fmax_dft < fmax_ev_a:
            # Verify negative projected saddle curvature on the updated
            # surrogate (which interpolates exact DFT energy & forces at
            # accepted_coords and prior steps) before accepting as a TS.
            verify_surr = make_delta_surrogate_calculator(
                base_calc,
                gp,
                movable_indices=movable,
                frozen_indices=search_frozen,
            )
            lowest_curv = _lowest_projected_curvature(
                accepted_coords,
                symbols=cluster.symbols,
                calc=verify_surr,
                search_frozen=search_frozen,
                internal=internal,
                mode=mode,
            )
            total_surrogate_calls += verify_surr.eval_calls
            if not np.isfinite(lowest_curv) or lowest_curv >= -1e-6:
                raise RuntimeError(
                    f"Delta-Sella converged to a non-saddle stationary point for "
                    f"{cluster.name} "
                    f"(lowest projected curvature {lowest_curv:.6f} >= 0)"
                )
            return (
                replace(
                    cluster,
                    coords=accepted_coords.copy(),
                    frozen_indices=returned_frozen,
                    name=f"{cluster.name}-delta-ts",
                ),
                {
                    "method": "delta-sella-v1",
                    "baseline": resolved_baseline_name,
                    "dft_force_calls": len(dft_coords_history),
                    "surrogate_force_calls": total_surrogate_calls,
                    "outer_iterations": outer_iter,
                    "physical_fmax_ev_a": fmax_dft,
                    "unmasked_movable_fmax_ev_a": _force_fmax(
                        f_dft, cluster.frozen_indices
                    ),
                    "active_subspace_frozen": active_indices is not None,
                    "lowest_projected_curvature": lowest_curv,
                    "required_fmax_ev_a": fmax_ev_a,
                    "final_energy_ev": e_dft,
                    "gp_lengthscale_a": gp.hyperparams.lengthscale,
                    "gp_signal_std_ev": gp.hyperparams.signal_std,
                    "trace": trace,
                },
            )

    best_idx = int(np.argmin(dft_fmax_history))
    raise RuntimeError(
        f"Delta-Sella did not converge a saddle for {cluster.name} within "
        f"{max_dft_calls} DFT calls (best physical fmax "
        f"{dft_fmax_history[best_idx]:.6f} eV/A >= {fmax_ev_a:.6f} eV/A)"
    )
