"""The tiered barrier protocol as composable steps (SURVEY.md §6.1, §8).

Full ladder: xtb screen -> composite/hybrid DFT opt+freq -> geomeTRIC/
Sella TS + IRC verification -> high-level single points (+ solvation).
Phase 0 implements the PySCF-backed rungs (energy, gradient, opt, freq)
against the ``Cluster`` contract, engine-selectable so GPU4PySCF slots
in on the workstation without touching call sites. TS search and IRC
land with Phase 1; xtb screening is optional-detected.

Everything here is CPU-testable on tiny molecules at small basis — the
default test gate exercises each rung on H2O/Si(OH)4.
"""

from __future__ import annotations

import hashlib
import os
import tempfile
import warnings
from contextlib import contextmanager
from dataclasses import dataclass, replace
from types import MethodType
from typing import Any

import numpy as np

from quarry.clusters import Cluster

HARTREE_TO_KJ = 2625.4996394798254  # CODATA 2018
BOHR_TO_ANGSTROM = 0.529177210903


@dataclass(frozen=True)
class DftSettings:
    """One rung's electronic-structure settings.

    ``xc = "hf"`` runs Hartree-Fock (cheap tests); anything else is a
    libxc functional name. ``solvent`` of ``None`` is gas phase; "smd" /
    "pcm" attach the corresponding implicit model (water parameters).
    """

    xc: str = "b3lyp"
    basis: str = "def2-svp"
    solvent: str | None = None
    dispersion: str | None = None  # e.g. "d3bj", "d4" (needs pyscf[dispersion])
    # Exact composite-method contract. ``r2scan3c`` is not merely r2SCAN plus
    # an arbitrary basis: it also carries method-specific D4 and gCP terms.
    composite: str | None = None
    grid_level: int | None = None
    # RI-JK. Off here so cheap tests and comparisons are explicit;
    # production call sites and the smoke benchmark turn it on
    # (SURVEY §2.2, §3.2).
    density_fit: bool = False
    use_gpu: bool = False


def build_mol(cluster: Cluster, settings: DftSettings) -> Any:
    """A pyscf Mole for the cluster (Angstrom in, pyscf defaults out)."""
    from pyscf import gto

    return gto.M(
        atom=cluster.to_pyscf_atom(),
        charge=cluster.charge,
        spin=cluster.spin,
        basis=settings.basis,
        verbose=0,
    )


def _normalized_composite(settings: DftSettings) -> str | None:
    if settings.composite is None:
        return None
    name = settings.composite.lower().replace("-", "")
    if name != "r2scan3c":
        raise ValueError(f"unsupported composite method '{settings.composite}'")
    if settings.xc.lower() != "r2scan" or settings.basis.lower() != "def2-mtzvpp":
        raise ValueError("r2scan3c requires xc='r2scan' and basis='def2-mtzvpp'")
    if settings.dispersion is not None:
        raise ValueError("r2scan3c supplies its own D4 correction")
    return name


def _r2scan3c_correction(mol: Any, *, gradient: bool, use_gpu: bool) -> dict[str, Any]:
    """Return the exact r2SCAN-3c D4 + gCP correction."""
    if use_gpu:
        from gpu4pyscf.dispersion import dftd4, gcp
    else:
        from pyscf.dispersion import dftd4, gcp

    d4_model = dftd4.DFTD4Dispersion(
        mol,
        xc="r2scan-3c",
        atm=True,
        ga=2.0,
        gc=1.0,
    )
    # pyscf-dispersion DFTD4Dispersion.set_param(s8, a1, a2, s6=1.0, s9=1.0).
    # Official r2SCAN-3c D4 (Grimme et al., JCP 154, 064103 (2021);
    # dftd4 parameters.toml r2scan-3c): s6=1.0, s8=0.0, a1=0.42, a2=5.65, s9=2.0.
    d4_model.set_param(s8=0.0, a1=0.42, a2=5.65, s6=1.0, s9=2.0)
    d4 = d4_model.get_dispersion(grad=gradient)
    counterpoise = gcp.GCP(mol, method="r2scan3c").get_counterpoise(grad=gradient)
    result = {"energy": d4["energy"] + counterpoise["energy"]}
    if gradient:
        result["gradient"] = d4["gradient"] + counterpoise["gradient"]
    return result


def _attach_composite_energy(mf: Any, settings: DftSettings) -> Any:
    if _normalized_composite(settings) is None:
        return mf

    def get_dispersion(
        method: Any,
        disp: str | None = None,
        with_3body: bool | None = None,
        verbose: int | None = None,
    ) -> Any:
        correction = _r2scan3c_correction(
            method.mol,
            gradient=False,
            use_gpu=settings.use_gpu,
        )["energy"]
        method.scf_summary["dispersion"] = correction
        return correction

    # CPU/GPU conversion drops instance monkeypatches, so this runs only after
    # ``to_gpu`` in ``_make_scf``.
    mf.get_dispersion = MethodType(get_dispersion, mf)
    mf.do_disp = lambda: True

    # PySCF's geomeTRIC bridge calls ``mf.nuc_grad_method()`` directly.  Patch
    # that factory too; otherwise optimization sees plain r2SCAN forces while
    # energies carry D4+gCP, a mixed surface that can "converge" far from a
    # stationary point of the advertised composite method.
    original_nuc_grad_method = mf.nuc_grad_method

    def nuc_grad_method(method: Any) -> Any:
        gradient = original_nuc_grad_method()

        def get_gradient_dispersion(
            derivative: Any,
            disp: str | None = None,
            with_3body: bool | None = None,
            verbose: int | None = None,
        ) -> Any:
            return _r2scan3c_correction(
                derivative.base.mol,
                gradient=True,
                use_gpu=settings.use_gpu,
            )["gradient"]

        gradient.get_dispersion = MethodType(get_gradient_dispersion, gradient)
        return gradient

    mf.nuc_grad_method = MethodType(nuc_grad_method, mf)
    return mf


def _gradient_method(mf: Any, settings: DftSettings) -> Any:
    gradient = mf.nuc_grad_method()
    if _normalized_composite(settings) is None:
        return gradient

    def get_dispersion(
        method: Any,
        disp: str | None = None,
        with_3body: bool | None = None,
        verbose: int | None = None,
    ) -> Any:
        return _r2scan3c_correction(
            method.base.mol,
            gradient=True,
            use_gpu=settings.use_gpu,
        )["gradient"]

    gradient.get_dispersion = MethodType(get_dispersion, gradient)
    return gradient


def _r2scan3c_hessian_correction(
    mol: Any,
    settings: DftSettings,
    *,
    step_bohr: float = 1e-5,
    atmlst: list[int] | None = None,
) -> np.ndarray:
    """Finite-difference the cheap D4+gCP gradient for the analytic Hessian.

    When ``atmlst`` is provided, only displacements of those atoms are evaluated;
    the returned tensor still has shape ``(natm, natm, 3, 3)`` with untouched rows
    zeroed so callers slicing ``np.ix_(free, free)`` obtain the exact PHVA block.
    """
    coords = np.asarray(mol.atom_coords(), dtype=float)
    work = mol.copy()
    correction = np.zeros((mol.natm, mol.natm, 3, 3))
    atoms_to_diff = range(mol.natm) if atmlst is None else atmlst
    for atom in atoms_to_diff:
        for axis in range(3):
            displaced = coords.copy()
            displaced[atom, axis] += step_bohr
            work.set_geom_(displaced, unit="Bohr")
            plus = _r2scan3c_correction(
                work,
                gradient=True,
                use_gpu=settings.use_gpu,
            )["gradient"]
            displaced[atom, axis] -= 2.0 * step_bohr
            work.set_geom_(displaced, unit="Bohr")
            minus = _r2scan3c_correction(
                work,
                gradient=True,
                use_gpu=settings.use_gpu,
            )["gradient"]
            if hasattr(plus, "get"):
                plus = plus.get()
            if hasattr(minus, "get"):
                minus = minus.get()
            correction[atom, :, axis, :] = (plus - minus) / (2.0 * step_bohr)
    return correction


def _hessian_method(
    mf: Any, settings: DftSettings, *, atmlst: list[int] | None = None
) -> Any:
    hessian = mf.Hessian()
    if _normalized_composite(settings) is None:
        return hessian

    def get_dispersion(
        method: Any,
        disp: str | None = None,
        with_3body: bool | None = None,
    ) -> np.ndarray:
        return _r2scan3c_hessian_correction(method.base.mol, settings, atmlst=atmlst)

    hessian.get_dispersion = MethodType(get_dispersion, hessian)
    return hessian


def _make_scf(mol: Any, settings: DftSettings) -> Any:
    from pyscf import dft, scf

    restricted = mol.spin == 0
    if settings.xc.lower() == "hf":
        mf = scf.RHF(mol) if restricted else scf.UHF(mol)
    else:
        mf = dft.RKS(mol) if restricted else dft.UKS(mol)
        mf.xc = settings.xc
        if settings.grid_level is not None:
            mf.grids.level = settings.grid_level
    # Hand-built cluster guesses and stretched scan geometries need more
    # than the default 50 cycles; DIIS usually gets there given room.
    mf.max_cycle = 150
    if settings.dispersion is not None:
        mf.disp = settings.dispersion
    if settings.density_fit:
        mf = mf.density_fit()
    if settings.solvent is not None:
        mf = mf.SMD() if settings.solvent.lower() == "smd" else mf.PCM()
    if settings.use_gpu:
        mf = mf.to_gpu()
    return _attach_composite_energy(mf, settings)


def _to_host_dm(dm: Any) -> np.ndarray:
    """Copy an SCF density matrix (RHF/RKS or UHF/UKS, CPU or CuPy) to host float64."""
    if hasattr(dm, "get"):
        return np.asarray(dm.get(), dtype=float)
    if isinstance(dm, tuple | list):
        return np.asarray(
            [part.get() if hasattr(part, "get") else part for part in dm],
            dtype=float,
        )
    return np.asarray(dm, dtype=float)


def _solve_scf_warm_or_cold(
    cluster: Cluster,
    settings: DftSettings,
    *,
    dm0: np.ndarray | None = None,
    conv_tol: float | None = None,
    conv_tol_grad: float | None = None,
) -> tuple[Any, float]:
    """Run SCF, optionally seeded from ``dm0`` with fail-safe cold MINAO retry.

    Warm-starting from a nearby geometry's density matrix cuts SCF cycles 2--6x
    while preserving the exact same converged electronic state. If a warm-started
    SCF ever fails to converge, we discard the guess and run a clean cold SCF
    from PySCF's default MINAO guess before raising.
    """

    def _build_mf() -> Any:
        mf_obj = _make_scf(build_mol(cluster, settings), settings)
        if conv_tol is not None:
            mf_obj.conv_tol = min(
                float(getattr(mf_obj, "conv_tol", conv_tol)), conv_tol
            )
        if conv_tol_grad is not None:
            existing_grad_tol = getattr(mf_obj, "conv_tol_grad", None)
            mf_obj.conv_tol_grad = (
                min(float(existing_grad_tol), conv_tol_grad)
                if existing_grad_tol is not None
                else conv_tol_grad
            )
        return mf_obj

    mf = _build_mf()
    if dm0 is not None:
        try:
            e = mf.kernel(dm0=dm0)
        except Exception:
            mf = _build_mf()
        else:
            if mf.converged:
                return mf, float(e)
            mf = _build_mf()
    e = mf.kernel()
    if not mf.converged:
        raise RuntimeError(f"SCF did not converge for {cluster.name}")
    return mf, float(e)


def energy(cluster: Cluster, settings: DftSettings) -> float:
    """Single-point energy, Hartree."""
    _, e = _solve_scf_warm_or_cold(cluster, settings)
    return e


def _gradient_with_dm0(
    cluster: Cluster,
    settings: DftSettings,
    *,
    dm0: np.ndarray | None = None,
    conv_tol: float | None = None,
    conv_tol_grad: float | None = None,
) -> np.ndarray:
    """Nuclear gradient, Hartree/Bohr, optionally warm-started from ``dm0``."""
    mf, _ = _solve_scf_warm_or_cold(
        cluster,
        settings,
        dm0=dm0,
        conv_tol=conv_tol,
        conv_tol_grad=conv_tol_grad,
    )
    value = _gradient_method(mf, settings).kernel()
    if hasattr(value, "get"):
        value = value.get()
    return np.asarray(value)


def gradient(cluster: Cluster, settings: DftSettings) -> np.ndarray:
    """Nuclear gradient, Hartree/Bohr, shape (n, 3)."""
    return _gradient_with_dm0(cluster, settings)


@contextmanager
def constraints_file(text: str):
    """geomeTRIC takes constraints as a *file path*, not inline text
    (passing text raises FileNotFoundError on the constraint string —
    found live in the phase-1 scan). Yields a temp-file path."""
    fd, path = tempfile.mkstemp(suffix=".constraints", text=True)
    try:
        with os.fdopen(fd, "w") as fh:
            fh.write(text)
        yield path
    finally:
        os.unlink(path)


@dataclass(frozen=True)
class OptimizationResult:
    cluster: Cluster
    converged: bool
    max_steps: int


def optimize_bounded(
    cluster: Cluster,
    settings: DftSettings,
    *,
    max_steps: int = 100,
    fixed_distances: list[tuple[int, int, float]] | None = None,
) -> OptimizationResult:
    """Run a bounded geomeTRIC relaxation while preserving its convergence bit.

    ``fixed_distances`` is intentionally narrow: it supplies exact ``$set``
    distance constraints for temporary basin conditioning.  A caller must make
    a fresh unconstrained call when those coordinates are released; optimizer
    state and the approximate Hessian are never carried across that boundary.
    """
    from pyscf.geomopt.geometric_solver import kernel as geometric_kernel

    mf = _make_scf(build_mol(cluster, settings), settings)
    constraint = ""
    if fixed_distances:
        records: list[str] = []
        seen: set[tuple[int, int]] = set()
        for atom_i, atom_j, target_a in fixed_distances:
            if atom_i == atom_j or not (
                0 <= atom_i < len(cluster.symbols)
                and 0 <= atom_j < len(cluster.symbols)
            ):
                raise ValueError("fixed-distance atom index is invalid")
            pair = (min(atom_i, atom_j), max(atom_i, atom_j))
            if pair in seen:
                raise ValueError(f"duplicate fixed-distance pair: {pair}")
            if not np.isfinite(target_a) or target_a <= 0.0:
                raise ValueError("fixed-distance target must be finite and positive")
            seen.add(pair)
            records.append(f"distance {atom_i + 1} {atom_j + 1} {target_a:.8f}")
        constraint += "$set\n" + "\n".join(records) + "\n"
    if cluster.frozen_indices:
        # geomeTRIC constraint block: freeze xyz of the peripheral atoms (the
        # lattice-resistance contract, SURVEY.md §6.2).
        atoms = ",".join(str(i + 1) for i in sorted(cluster.frozen_indices))
        constraint += f"$freeze\nxyz {atoms}\n"
    if constraint:
        with constraints_file(constraint) as path:
            converged, mol_opt = geometric_kernel(
                mf,
                maxsteps=max_steps,
                constraints=path,
            )
    else:
        converged, mol_opt = geometric_kernel(mf, maxsteps=max_steps)
    optimized = replace(
        cluster,
        symbols=[mol_opt.atom_symbol(i) for i in range(mol_opt.natm)],
        coords=mol_opt.atom_coords() * BOHR_TO_ANGSTROM,
    )
    return OptimizationResult(optimized, bool(converged), max_steps)


def optimize(
    cluster: Cluster, settings: DftSettings, *, max_steps: int = 100
) -> Cluster:
    """Minimum-energy geometry via geomeTRIC; reject an exhausted step bound."""
    result = optimize_bounded(cluster, settings, max_steps=max_steps)
    if not result.converged:
        raise RuntimeError(
            f"geometry optimization did not converge within {max_steps} steps"
        )
    return result.cluster


@dataclass(frozen=True)
class FrequencyResult:
    """Projected harmonic frequencies (cm^-1) and the pieces rates.py needs."""

    frequencies_cm: np.ndarray  # real (positive) modes only
    imaginary_cm: np.ndarray  # magnitudes of imaginary modes
    electronic_hartree: float
    molar_mass_kg: float
    rotational_temperatures_k: tuple[float, ...] | None
    linear: bool
    # Cartesian displacement of the largest imaginary mode, shape (n, 3);
    # None when there is no imaginary mode. This is the reaction mode a
    # TS hands to quick-IRC and to the tunneling correction.
    imaginary_mode: np.ndarray | None = None
    imaginary_modes: np.ndarray | None = None
    geometry_fingerprint: str | None = None
    settings_fingerprint: str | None = None

    @property
    def n_imaginary(self) -> int:
        return int(self.imaginary_cm.size)


def frequency_geometry_fingerprint(cluster: Cluster) -> str:
    """Exact geometry/electronic-state identity for reusable Hessian results.

    Includes the frozen-atom set: PHVA (partial Hessian) and TS verification
    depend on which atoms are frozen, so a Hessian computed with a different
    frozen set must never be reused for this geometry.
    """
    digest = hashlib.sha256()
    digest.update("\0".join(cluster.symbols).encode())
    digest.update(f"\0{cluster.charge}\0{cluster.spin}\0".encode())
    coords = np.ascontiguousarray(cluster.coords, dtype="<f8")
    digest.update(coords.tobytes())
    frozen = ",".join(str(i) for i in sorted(cluster.frozen_indices))
    digest.update(f"\0frozen:{frozen}\0".encode())
    return digest.hexdigest()


def frequency_settings_fingerprint(settings: DftSettings) -> str:
    """Scientific settings identity, independent of CPU/GPU execution backend."""
    return repr(replace(settings, use_gpu=False))


def frequencies(cluster: Cluster, settings: DftSettings) -> FrequencyResult:
    """Analytic Hessian -> harmonic analysis.

    Free clusters get the standard projected analysis (pyscf thermo).
    Clusters with ``frozen_indices`` get a partial-Hessian vibrational
    analysis (PHVA) over the free-atom block instead: no trans/rot
    projection (the frozen lattice removes those motions) and no
    rotational temperatures — the embedded cluster does not rotate.
    Translational terms downstream cancel in any barrier between states
    of identical composition, which is the only use PHVA results have.
    """
    mf, e, hess = _scf_hessian(cluster, settings)
    hess = np.asarray(hess.get() if hasattr(hess, "get") else hess)
    return _analyze_hessian(cluster, settings, mf.mol, hess, float(e))


def _free_atom_indices(cluster: Cluster) -> list[int]:
    """Sorted list of movable atom indices (complement of ``frozen_indices``)."""
    n = len(cluster.symbols)
    frozen = set(cluster.frozen_indices)
    return [i for i in range(n) if i not in frozen]


def frequencies_finite_difference(
    cluster: Cluster,
    settings: DftSettings,
    *,
    step_bohr: float = 1e-3,
) -> FrequencyResult:
    """Central-difference exact gradients when a backend Hessian is unreliable.

    This is the fail-closed production fallback for composite/meta-GGA routes:
    it differentiates the same full energy gradient used by optimization,
    including D4+gCP, rather than accepting a fast analytic Hessian that yields
    an impossible index for a force-converged minimum.

    For peripherally-frozen clusters (PHVA), only free atoms are displaced
    (frozen rows/columns are discarded by ``_partial_hessian_analysis``), and
    every tiny +/- ``step_bohr`` displacement warm-starts SCF from the
    converged equilibrium density matrix ``dm0`` (with automatic cold retry).
    """
    if not np.isfinite(step_bohr) or step_bohr <= 0.0:
        raise ValueError("finite-difference Hessian step must be positive")
    n = len(cluster.symbols)
    # Finite-differencing gradients over +/- step_bohr (~1e-3 Bohr) amplifies
    # SCF orbital-gradient residuals by ~1/(2*step_bohr), so tighten SCF
    # convergence on warm-started FD steps well below PySCF's 3.16e-5 default.
    fd_conv_tol = 1e-11
    fd_conv_tol_grad = 1e-7
    mf0, e0 = _solve_scf_warm_or_cold(
        cluster, settings, conv_tol=fd_conv_tol, conv_tol_grad=fd_conv_tol_grad
    )
    dm0 = _to_host_dm(mf0.make_rdm1())
    atoms_to_diff = (
        _free_atom_indices(cluster) if cluster.frozen_indices else list(range(n))
    )
    hess = np.zeros((n, n, 3, 3))
    displacement_a = step_bohr * BOHR_TO_ANGSTROM
    for atom in atoms_to_diff:
        for axis in range(3):
            plus_coords = cluster.coords.copy()
            minus_coords = cluster.coords.copy()
            plus_coords[atom, axis] += displacement_a
            minus_coords[atom, axis] -= displacement_a
            plus = _gradient_with_dm0(
                replace(cluster, coords=plus_coords),
                settings,
                dm0=dm0,
                conv_tol=fd_conv_tol,
                conv_tol_grad=fd_conv_tol_grad,
            )
            minus = _gradient_with_dm0(
                replace(cluster, coords=minus_coords),
                settings,
                dm0=dm0,
                conv_tol=fd_conv_tol,
                conv_tol_grad=fd_conv_tol_grad,
            )
            hess[atom, :, axis, :] = (plus - minus) / (2.0 * step_bohr)
    matrix = hess.transpose(0, 2, 1, 3).reshape(3 * n, 3 * n)
    matrix = 0.5 * (matrix + matrix.T)
    hess = matrix.reshape(n, 3, n, 3).transpose(0, 2, 1, 3)
    return _analyze_hessian(
        cluster,
        settings,
        mf0.mol,
        hess,
        e0,
    )


def _analyze_hessian(
    cluster: Cluster,
    settings: DftSettings,
    mol: Any,
    hess: np.ndarray,
    electronic_hartree: float,
) -> FrequencyResult:
    from pyscf.hessian import thermo as pyscf_thermo

    if hess.shape != (len(cluster.symbols), len(cluster.symbols), 3, 3):
        raise ValueError(f"invalid Hessian shape {hess.shape}")
    if not np.all(np.isfinite(hess)):
        raise ValueError("Hessian contains non-finite values")
    if cluster.frozen_indices:
        return _partial_hessian_analysis(
            cluster,
            settings,
            mol,
            hess,
            electronic_hartree,
        )
    freq_info = pyscf_thermo.harmonic_analysis(mol, hess)
    nu = np.asarray(freq_info["freq_wavenumber"])
    modes = np.asarray(freq_info["norm_mode"])  # (nmodes, natm, 3)
    imag_mode = None
    imag_modes = None
    if np.iscomplexobj(nu):
        is_imag = np.abs(np.imag(nu)) > 0
        imag = np.abs(np.imag(nu[is_imag]))
        real = np.real(nu[~is_imag])
        if imag.size:
            order = np.argsort(imag)
            imag = imag[order]
            imag_modes = np.real(modes[is_imag])[order]
            imag_mode = imag_modes[-1]
    else:
        imag = np.zeros(0)
        real = nu
    real = real[real > 0]

    mass_kg = float(np.sum(mol.atom_mass_list())) * 1e-3  # amu/mol -> kg/mol
    rot = _rotational_temperatures(cluster)
    return FrequencyResult(
        frequencies_cm=np.sort(real),
        imaginary_cm=imag,
        electronic_hartree=electronic_hartree,
        molar_mass_kg=mass_kg,
        rotational_temperatures_k=rot[0],
        linear=rot[1],
        imaginary_mode=imag_mode,
        imaginary_modes=imag_modes,
        geometry_fingerprint=frequency_geometry_fingerprint(cluster),
        settings_fingerprint=frequency_settings_fingerprint(settings),
    )


def _partial_hessian_analysis(
    cluster: Cluster,
    settings: DftSettings,
    mol: Any,
    hess: np.ndarray,
    e: float,
) -> FrequencyResult:
    """PHVA: diagonalize the mass-weighted free-atom Hessian block."""
    from pyscf.data import elements, nist

    n = len(cluster.symbols)
    free = sorted(set(range(n)) - set(cluster.frozen_indices))
    masses = np.array(
        [elements.MASSES[elements.charge(cluster.symbols[i])] for i in free]
    )
    sub = hess[np.ix_(free, free)]  # (nf, nf, 3, 3)
    nf = len(free)
    h = sub.transpose(0, 2, 1, 3).reshape(3 * nf, 3 * nf)
    h = 0.5 * (h + h.T)
    inv_sqrt_m = 1.0 / np.sqrt(np.repeat(masses, 3))
    h_mw = h * np.outer(inv_sqrt_m, inv_sqrt_m)  # Hartree/(Bohr^2 amu)
    eigvals, eigvecs = np.linalg.eigh(h_mw)
    # Hartree/(Bohr^2 amu) -> s^-2 -> cm^-1.
    to_si = nist.HARTREE2J / (nist.ATOMIC_MASS * (nist.BOHR_SI**2))
    nu_cm = np.sqrt(np.abs(eigvals) * to_si) / (2.0 * np.pi * nist.LIGHT_SPEED_SI * 100)
    imag_mask = eigvals < 0
    imag = np.asarray(nu_cm[imag_mask])
    real = np.asarray(nu_cm[~imag_mask])
    imag_mode = None
    imag_modes = None
    if imag.size:
        indices = np.flatnonzero(imag_mask)
        order = np.argsort(imag)
        imag = imag[order]
        full_modes = []
        for idx in indices[order]:
            vec = (eigvecs[:, idx] * inv_sqrt_m).reshape(nf, 3)
            full = np.zeros((n, 3))
            full[free] = vec
            full_modes.append(full)
        imag_modes = np.asarray(full_modes)
        imag_mode = imag_modes[-1]

    mass_kg = float(np.sum(mol.atom_mass_list())) * 1e-3
    return FrequencyResult(
        frequencies_cm=np.sort(real[real > 0]),
        imaginary_cm=imag,
        electronic_hartree=e,
        molar_mass_kg=mass_kg,
        rotational_temperatures_k=None,
        linear=False,
        imaginary_mode=imag_mode,
        imaginary_modes=imag_modes,
        geometry_fingerprint=frequency_geometry_fingerprint(cluster),
        settings_fingerprint=frequency_settings_fingerprint(settings),
    )


def _is_gpu_hessian_contiguity_assertion(err: AssertionError) -> bool:
    """True only for the known GPU4PySCF DF-UKS Hessian contiguity defect.

    GPU4PySCF 1.8.1 aborts inside ``gpu4pyscf.hessian.uks`` on
    ``assert wv.flags.c_contiguous`` for open-shell molecules.  We match on the
    assertion's message or its origin (a gpu4pyscf frame) and re-raise anything
    else, so genuine programming errors are never masked by the CPU fallback.
    """
    if "contiguous" in str(err).lower():
        return True
    tb = err.__traceback__
    while tb is not None:
        if "gpu4pyscf" in tb.tb_frame.f_code.co_filename:
            return True
        tb = tb.tb_next
    return False


class _GpuHessianMemoryError(RuntimeError):
    """Raised when GPU free memory cannot hold even a single-atom CPSCF block."""


def _is_gpu_hessian_memory_error(err: BaseException) -> bool:
    if isinstance(err, _GpuHessianMemoryError | MemoryError):
        return True
    cls = type(err)
    return cls.__name__ == "OutOfMemoryError" and "cupy" in cls.__module__.lower()


def _embed_partial_hessian(
    n_atoms: int, free: list[int], sub_hess: np.ndarray
) -> np.ndarray:
    """Place a ``(nf, nf, 3, 3)`` free-atom Hessian block into ``(n, n, 3, 3)``."""
    full = np.zeros((n_atoms, n_atoms, 3, 3), dtype=float)
    full[np.ix_(free, free)] = sub_hess
    return full


def _gpu_free_block_hessian(
    hessobj: Any, free: list[int], settings: DftSettings
) -> np.ndarray:
    """Exact GPU4PySCF PHVA Hessian solving CPSCF strictly over ``free`` atoms.

    GPU4PySCF 1.8.1's ``Hessian.hess_elec`` asserts ``len(atmlst) == mol.natm``
    and solves the iterative Krylov CPSCF equations for every frozen peripheral
    atom even though PHVA discards the frozen block.  For restricted closed-shell
    gas-phase SCF/DFT, the ``(free, free)`` block depends exclusively on
    ``h1mo[free]``, ``mo1[free]``, and ``mo_e1[free]``.  Solving CPSCF on
    ``free`` only cuts the dominant Krylov cost by ``natm / len(free)`` and also
    bypasses GPU4PySCF 1.8.1's dispersion ``atmlst`` indexing bug.
    """
    import cupy as cp
    from gpu4pyscf.hessian.rhf import ALIGNED
    from gpu4pyscf.lib import logger
    from gpu4pyscf.lib.cupy_helper import contract, get_avail_mem, krylov
    from gpu4pyscf.pbc.gto import int1e
    from pyscf import lib

    log = logger.new_logger(hessobj, hessobj.verbose)
    mol = hessobj.mol
    mf = hessobj.base
    mo_energy = cp.asarray(mf.mo_energy)
    mo_occ = cp.asarray(mf.mo_occ)
    mo_coeff = cp.asarray(mf.mo_coeff)
    nao, nmo = mo_coeff.shape
    occidx = mo_occ > 0
    viridx = ~occidx
    mocc = mo_coeff[:, occidx]
    nocc = mocc.shape[1]
    mocc_e = mocc * mo_energy[occidx]
    e_i = mo_energy[occidx]
    e_a = mo_energy[viridx]
    level_shift = float(getattr(hessobj, "level_shift", 0.0) or 0.0)
    e_ai = 1.0 / (e_a[:, None] + level_shift - e_i)
    if cp.any(cp.isinf(e_ai)) or cp.any(cp.isnan(e_ai)):
        raise ValueError("e_ai contains inf or nan (zero HOMO-LUMO gap)")

    de2_full = hessobj.partial_hess_elec(
        mo_energy, mo_coeff, mo_occ, None, hessobj.max_memory, log
    )
    free_idx = cp.asarray(free, dtype=cp.int64)
    de2 = cp.asarray(de2_full)[cp.ix_(free_idx, free_idx)].copy()
    del de2_full

    h1mo_all = hessobj.make_h1(mo_coeff, mo_occ, None, None, log)
    h1mo_free = cp.asarray(h1mo_all[free])
    del h1mo_all

    fx = hessobj.gen_vind(mo_coeff, mo_occ)

    def fvind_vo(mo1: Any) -> Any:
        mo1_mat = mo1.reshape(-1, nmo, nocc)
        v = fx(mo1_mat).reshape(-1, nmo, nocc)
        if level_shift != 0.0:
            v -= mo1_mat * level_shift
        v[:, viridx, :] *= e_ai
        v[:, occidx, :] = 0
        return v.reshape(-1, nmo * nocc)

    ipovlp = -int1e.int1e_ipovlp(mol)
    cp.get_default_memory_pool().free_all_blocks()

    avail_mem = get_avail_mem()
    raw_blksize = int(
        min(
            avail_mem * 0.5 / (8 * 3 * (nao * nocc * 3 + nao * nao)),
            avail_mem * 0.5 / (8 * nao * nao * 3 * 3),
        )
    )
    if raw_blksize < 1:
        raise _GpuHessianMemoryError(
            "GPU memory insufficient for solving CPHF equations"
        )
    nf = len(free)
    if raw_blksize >= ALIGNED**2:
        blksize = (raw_blksize // (ALIGNED**2)) * (ALIGNED**2)
    else:
        blksize = min(nf, raw_blksize)

    mo1s = np.zeros((nf, 3, nmo, nocc))
    e1s = np.zeros((nf, 3, nocc, nocc))
    aoslices = mol.aoslice_by_atom()

    for i0, i1 in lib.prange(0, nf, blksize):
        atm_blk = free[i0:i1]
        h1mo_blk = cp.asarray(h1mo_free[i0:i1])
        s1mo_blk = cp.empty_like(h1mo_blk)
        for k, atm_id in enumerate(atm_blk):
            p0, p1 = aoslices[atm_id, 2:]
            s1ao = cp.zeros((3, nao, nao))
            s1ao[:, p0:p1] += ipovlp[:, p0:p1]
            s1ao[:, :, p0:p1] += ipovlp[:, p0:p1].transpose(0, 2, 1)
            tmp = contract("xij,jo->xio", s1ao, mocc)
            s1mo_blk[k] = contract("xio,ip->xpo", tmp, mo_coeff)

        mo1 = hs = h1mo_blk - s1mo_blk * e_i
        mo_e1 = hs[:, :, occidx]
        mo1[:, :, viridx] *= -e_ai
        mo1[:, :, occidx] = -s1mo_blk[:, :, occidx] * 0.5
        hs = s1mo_blk = h1mo_blk = None

        tol = mf.conv_tol_cpscf * (i1 - i0)
        raw_mo1 = krylov(
            fvind_vo,
            mo1.reshape(-1, nmo * nocc),
            tol=tol,
            max_cycle=hessobj.max_cycle,
            verbose=log,
        )
        raw_mo1 = raw_mo1.reshape(i1 - i0, 3, nmo, nocc)
        raw_mo1[:, :, occidx] = mo1[:, :, occidx]

        v1 = fx(raw_mo1).reshape(i1 - i0, 3, nmo, nocc)
        mo1[:, :, viridx] -= v1[:, :, viridx] * e_ai
        mo_e1 += v1[:, :, occidx]
        mo_e1 += mo1[:, :, occidx] * (e_i[:, None] - e_i)

        mo1s[i0:i1] = mo1.get()
        e1s[i0:i1] = mo_e1.get()
        mo1 = raw_mo1 = mo_e1 = v1 = None

    mo1_cp = cp.asarray(mo1s)
    de2 += contract("kxpi,lypi->klxy", h1mo_free, mo1_cp) * 4
    mo1_ao = contract("kxai,pa->kxpi", mo1_cp, mo_coeff)
    mo_e1_cp = cp.asarray(e1s)

    for k_idx, atm_id in enumerate(free):
        p0, p1 = aoslices[atm_id, 2:]
        s1ao = cp.zeros((3, nao, nao))
        s1ao[:, p0:p1] += ipovlp[:, p0:p1]
        s1ao[:, :, p0:p1] += ipovlp[:, p0:p1].transpose(0, 2, 1)

        tmp = contract("xpq,pi->xiq", s1ao, mocc)
        s1oo = contract("xiq,qj->xij", tmp, mocc)
        de2[k_idx] -= contract("xij,kyij->kxy", s1oo, mo_e1_cp) * 2

        s1mo = contract("xpq,qi->xpi", s1ao, mocc_e)
        de2[k_idx] -= contract("xpi,kypi->kxy", s1mo, mo1_ao) * 4

    de2 = (de2 + de2.transpose(1, 0, 3, 2)) * 0.5
    hess_free = np.asarray(de2.get()) + np.asarray(hessobj.hess_nuc(mol, atmlst=free))
    if mf.do_disp():
        h_disp = hessobj.get_dispersion()
        if hasattr(h_disp, "get"):
            h_disp = h_disp.get()
        hess_free = hess_free + np.asarray(h_disp)[np.ix_(free, free)]
    return _embed_partial_hessian(mol.natm, free, hess_free)


def _compute_hessian(mf: Any, cluster: Cluster, settings: DftSettings) -> Any:
    """Compute full or exact free-atom PHVA Hessian for ``mf``."""
    if not cluster.frozen_indices:
        return _hessian_method(mf, settings).kernel()

    free = _free_atom_indices(cluster)
    n_atoms = len(cluster.symbols)
    if not free:
        return np.zeros((n_atoms, n_atoms, 3, 3), dtype=float)

    hessobj = _hessian_method(mf, settings, atmlst=free)
    if settings.use_gpu:
        # Restricted closed-shell gas-phase GPU4PySCF Hessians: solve CPSCF only
        # over free atoms. Open-shell, solvated, or mock objects fall through cleanly.
        is_gpu_restricted = (
            cluster.spin == 0
            and settings.solvent is None
            and "gpu4pyscf" in type(hessobj).__module__
            and all(
                hasattr(hessobj, attr)
                for attr in ("partial_hess_elec", "make_h1", "gen_vind", "hess_nuc")
            )
        )
        if is_gpu_restricted:
            return _gpu_free_block_hessian(hessobj, free, settings)
        return hessobj.kernel()

    # CPU PySCF supports ``atmlst=free`` natively for non-DF gas-phase SCF/DFT
    # without dispersion (PySCF 2.14's DF-RKS partial_hess_elec has an upstream
    # broadcast bug when len(atmlst) < natm, so DF falls back to full kernel).
    can_cpu_atmlst = (
        not settings.density_fit
        and settings.solvent is None
        and settings.composite is None
        and settings.dispersion is None
        and "pyscf" in type(hessobj).__module__
    )
    if can_cpu_atmlst:
        sub = hessobj.kernel(atmlst=free)
        return _embed_partial_hessian(n_atoms, free, np.asarray(sub))
    return hessobj.kernel()


def _scf_hessian(cluster: Cluster, settings: DftSettings) -> tuple[Any, float, Any]:
    """Run SCF + Hessian, with a bounded CPU fallback for GPU backend defects.

    GPU4PySCF 1.8.1's density-fitted UKS Hessian can raise an internal
    C-contiguity assertion for open-shell molecules.  Geometry and saddle
    work remains GPU-first; only the tiny-molecule analytic Hessian retries on
    CPU when that exact backend assertion occurs.
    """
    mf = _make_scf(build_mol(cluster, settings), settings)
    e = mf.kernel()
    if not mf.converged:
        raise RuntimeError(f"SCF did not converge for {cluster.name}")
    try:
        return mf, float(e), _compute_hessian(mf, cluster, settings)
    except (AssertionError, RuntimeError, MemoryError) as gpu_error:
        recoverable = settings.use_gpu and (
            (
                isinstance(gpu_error, AssertionError)
                and _is_gpu_hessian_contiguity_assertion(gpu_error)
            )
            or _is_gpu_hessian_memory_error(gpu_error)
        )
        if not recoverable:
            raise
        if _is_gpu_hessian_memory_error(gpu_error):
            try:
                import cupy as cp

                cp.get_default_memory_pool().free_all_blocks()
            except Exception:
                pass
        warnings.warn(
            f"GPU4PySCF Hessian fallback ({type(gpu_error).__name__}); "
            "retrying this Hessian on CPU",
            RuntimeWarning,
            stacklevel=2,
        )
        cpu_settings = replace(settings, use_gpu=False)
        cpu_mf = _make_scf(build_mol(cluster, cpu_settings), cpu_settings)
        cpu_e = cpu_mf.kernel()
        if not cpu_mf.converged:
            raise RuntimeError(
                f"CPU fallback SCF did not converge for {cluster.name}"
            ) from gpu_error
        return cpu_mf, float(cpu_e), _compute_hessian(cpu_mf, cluster, cpu_settings)


def _rotational_temperatures(
    cluster: Cluster,
) -> tuple[tuple[float, ...] | None, bool]:
    """(rotational temperatures in K, is_linear) from the geometry."""
    from pyscf.data import elements

    from quarry.rates import KB, H

    masses = np.array(
        [elements.MASSES[elements.charge(s)] for s in cluster.symbols]
    )  # amu
    if len(masses) == 1:
        return None, False
    amu = 1.66053906660e-27
    coords_m = cluster.coords * 1e-10
    com = np.average(coords_m, axis=0, weights=masses)
    r = coords_m - com
    m = masses * amu
    inertia = np.zeros((3, 3))
    for mi, ri in zip(m, r, strict=True):
        inertia += mi * (np.dot(ri, ri) * np.eye(3) - np.outer(ri, ri))
    moments = np.sort(np.linalg.eigvalsh(inertia))  # kg m^2
    hbar = H / (2.0 * np.pi)
    linear = moments[0] / moments[2] < 1e-8
    if linear:
        i_val = moments[2]
        return (float(hbar**2 / (2.0 * i_val * KB)),), True
    thetas = tuple(float(hbar**2 / (2.0 * i_val * KB)) for i_val in moments)
    return thetas, False
