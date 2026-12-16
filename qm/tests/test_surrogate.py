"""Unit, mathematical parity, and CPU saddle-search tests for Delta-Sella."""

from __future__ import annotations

import builtins
import sys
import types
from dataclasses import replace

import numpy as np
import pytest

from quarry.clusters import Cluster, water
from quarry.pipeline import DftSettings, energy
from quarry.surrogate import (
    DeltaGP,
    DeltaGPHyperparams,
    find_ts_delta,
    make_delta_surrogate_calculator,
    make_orbmol_calculator,
    make_zero_baseline_calculator,
)
from quarry.ts import find_ts, make_ase_calculator, verify_ts

CHEAP_HF = DftSettings(xc="hf", basis="sto-3g")
CHEAP_DFT = DftSettings(xc="pbe", basis="sto-3g")


def _hcn_ts_guess() -> Cluster:
    return Cluster(
        name="hcn-ts-guess",
        symbols=["C", "N", "H"],
        coords=np.array([[0.0, 0.0, 0.0], [1.20, 0.0, 0.0], [0.45, 1.15, 0.0]]),
    )


def _counting_calculator(inner):
    from ase.calculators.calculator import Calculator, all_changes

    class CountingCalc(Calculator):
        implemented_properties = ["energy", "forces"]

        def __init__(self) -> None:
            super().__init__()
            self.calls = 0

        def calculate(
            self, atoms=None, properties=("energy",), system_changes=all_changes
        ):
            super().calculate(atoms, properties, system_changes)
            inner.calculate(atoms, properties, system_changes)
            self.calls += 1
            self.results = {
                "energy": float(inner.results["energy"]),
                "forces": np.asarray(inner.results["forces"], dtype=float).copy(),
            }

    return CountingCalc()


class TestDeltaGP:
    def test_gradient_and_hessian_match_finite_differences(self):
        rng = np.random.default_rng(7)
        dim = 6
        gp = DeltaGP(
            dim=dim,
            hyperparams=DeltaGPHyperparams(
                lengthscale=0.9,
                signal_std=0.8,
                energy_noise=1e-5,
                grad_noise=1e-4,
            ),
            tune_lengthscale=False,
        )
        # Smooth analytical test function: quadratic + sinusoidal anharmonicity.
        a_mat = rng.normal(size=(dim, dim))
        a_sym = 0.5 * (a_mat + a_mat.T) * 0.4

        def f_and_g(x: np.ndarray) -> tuple[float, np.ndarray]:
            val = 0.5 * float(x @ a_sym @ x) + 0.3 * float(np.sum(np.sin(1.4 * x)))
            grad = a_sym @ x + 0.3 * 1.4 * np.cos(1.4 * x)
            return val, grad

        for _ in range(4):
            x_i = rng.normal(scale=0.25, size=dim)
            e_i, g_i = f_and_g(x_i)
            gp.add_observation(x_i, e_i, g_i)

        x_q = rng.normal(scale=0.25, size=dim)
        pred = gp.predict(x_q, with_std=True, with_hessian=True)
        g_analytic = pred["gradient"]
        h_analytic = pred["hessian"]

        h_fd = 1e-6
        g_numeric = np.zeros(dim)
        hess_numeric = np.zeros((dim, dim))
        for k in range(dim):
            xp = x_q.copy()
            xm = x_q.copy()
            xp[k] += h_fd
            xm[k] -= h_fd
            pp = gp.predict(xp)
            pm = gp.predict(xm)
            g_numeric[k] = (pp["energy"] - pm["energy"]) / (2.0 * h_fd)
            hess_numeric[:, k] = (pp["gradient"] - pm["gradient"]) / (2.0 * h_fd)

        assert g_analytic == pytest.approx(g_numeric, abs=1e-8)
        assert h_analytic == pytest.approx(hess_numeric, abs=1e-6)
        assert h_analytic == pytest.approx(h_analytic.T, abs=1e-12)
        assert pred["energy_std"] >= 0.0
        assert np.all(pred["force_std"] >= 0.0)

    def test_exact_interpolation_and_uncertainty_growth(self):
        gp = DeltaGP(
            dim=3,
            hyperparams=DeltaGPHyperparams(
                lengthscale=0.8,
                signal_std=1.0,
                energy_noise=1e-6,
                grad_noise=1e-5,
            ),
            tune_lengthscale=False,
        )
        x0 = np.array([0.1, -0.2, 0.3])
        e0 = -42.5
        g0 = np.array([0.4, -0.7, 0.2])
        gp.add_observation(x0, e0, g0)

        at_obs = gp.predict(x0, with_std=True)
        assert at_obs["energy"] == pytest.approx(e0, abs=1e-6)
        assert at_obs["gradient"] == pytest.approx(g0, abs=1e-5)
        assert at_obs["energy_std"] < 1e-4
        assert np.max(at_obs["force_std"]) < 1e-3

        far = gp.predict(x0 + np.array([1.0, 0.0, 0.0]), with_std=True)
        assert far["energy_std"] > at_obs["energy_std"] * 100.0
        assert np.max(far["force_std"]) > np.max(at_obs["force_std"]) * 100.0

    def test_constant_energy_offset_invariance(self):
        rng = np.random.default_rng(13)
        gp_a = DeltaGP(dim=3, tune_lengthscale=True)
        gp_b = DeltaGP(dim=3, tune_lengthscale=True)
        offset = 12345.6789
        for _ in range(4):
            x = rng.normal(scale=0.2, size=3)
            e = float(np.sum(x**2))
            g = 2.0 * x
            gp_a.add_observation(x, e, g)
            gp_b.add_observation(x, e + offset, g)

        q = np.array([0.05, -0.1, 0.08])
        pa = gp_a.predict(q, with_std=True)
        pb = gp_b.predict(q, with_std=True)
        assert pb["energy"] - pa["energy"] == pytest.approx(offset, abs=1e-9)
        assert pb["gradient"] == pytest.approx(pa["gradient"], abs=1e-9)
        assert pb["energy_std"] == pytest.approx(pa["energy_std"], abs=1e-9)

    def test_hyperparams_rejects_invalid_values(self):
        with pytest.raises(ValueError, match="lengthscale"):
            DeltaGPHyperparams(lengthscale=0.0)
        with pytest.raises(ValueError, match="signal_std"):
            DeltaGPHyperparams(signal_std=-1.0)
        with pytest.raises(ValueError, match="energy_noise"):
            DeltaGPHyperparams(energy_noise=-1e-4)
        with pytest.raises(ValueError, match="grad_noise"):
            DeltaGPHyperparams(grad_noise=float("nan"))

    def test_failed_refit_rolls_back_observation_and_windowing_bounds_fit(self):
        gp = DeltaGP(
            dim=3,
            hyperparams=DeltaGPHyperparams(
                lengthscale=0.8,
                signal_std=1.0,
                energy_noise=0.0,
                grad_noise=0.0,
            ),
            tune_lengthscale=False,
        )
        x0 = np.array([0.1, 0.2, 0.3])
        g0 = np.array([0.4, -0.2, 0.1])
        gp.add_observation(x0, -1.0, g0)
        assert gp.n_obs == 1

        # Exact duplicate observation with zero noise makes K singular -> rollback!
        with pytest.raises(RuntimeError, match="Cholesky"):
            gp.add_observation(x0, -1.0, g0)
        assert gp.n_obs == 1
        pred = gp.predict(x0 + np.array([0.05, 0.0, 0.0]), with_std=True)
        assert np.isfinite(pred["energy"])
        assert np.isfinite(pred["energy_std"])
        assert np.all(np.isfinite(pred["force_std"]))

        # Windowed DeltaGP caps fitted matrix observations while remaining accurate
        windowed = DeltaGP(dim=3, max_observations=3, tune_every=3)
        for k in range(6):
            xk = np.array([0.1 * k, -0.05 * k, 0.02 * k])
            windowed.add_observation(xk, float(np.sum(xk**2)), 2.0 * xk)
        assert windowed.n_obs == 6
        assert windowed._X is not None and len(windowed._X) == 3
        pw = windowed.predict(
            np.array([0.45, -0.22, 0.09]), with_std=True, with_hessian=True
        )
        assert pw["hessian"].shape == (3, 3)
        assert pw["force_std"].shape == (3,)


class TestDeltaSurrogateCalculator:
    def test_conservative_forces_and_frozen_masking(self):
        from ase import Atoms

        w = water()
        gp = DeltaGP(dim=6, tune_lengthscale=False)
        x0 = w.coords[[1, 2]].reshape(-1)
        gp.add_observation(
            x0,
            delta_e=-0.25,
            delta_g=np.array([0.3, -0.1, 0.2, -0.2, 0.15, -0.05]),
        )
        surr = make_delta_surrogate_calculator(
            make_zero_baseline_calculator(),
            gp,
            movable_indices=[1, 2],
            frozen_indices=[0],
        )
        atoms = Atoms(symbols=w.symbols, positions=w.coords.copy())
        atoms.positions[1, 0] += 0.05
        atoms.calc = surr
        forces = atoms.get_forces()
        assert np.allclose(forces[0], 0.0)

        h = 1e-5
        for atom_idx in (1, 2):
            for axis in range(3):
                p = Atoms(symbols=w.symbols, positions=atoms.positions.copy())
                m = Atoms(symbols=w.symbols, positions=atoms.positions.copy())
                p.positions[atom_idx, axis] += h
                m.positions[atom_idx, axis] -= h
                p.calc = surr
                m.calc = surr
                f_fd = -(p.get_potential_energy() - m.get_potential_energy()) / (
                    2.0 * h
                )
                assert forces[atom_idx, axis] == pytest.approx(f_fd, abs=1e-7)


class TestFindTsDeltaSynthetic:
    @staticmethod
    def _analytic_saddle_calcs():
        from ase.calculators.calculator import Calculator, all_changes

        # Three non-collinear frozen scaffold atoms (0, 1, 2) fix rigid motion
        # so atom 3 has all 3 Cartesian DOFs free (just like a silicate cluster
        # with a frozen shell). Target saddle at atom 3 = (0.0, 0.0, 0.0):
        # E_target = -2.0 * x^2 + 3.5 * y^2 + 4.0 * z^2 + 0.4 * x^3 - 0.6 * x * y^2
        # Baseline is intentionally biased (shifted saddle + softer curvature + offset).
        class TargetCalc(Calculator):
            implemented_properties = ["energy", "forces"]

            def __init__(self) -> None:
                super().__init__()
                self.calls = 0

            def calculate(
                self, atoms=None, properties=("energy",), system_changes=all_changes
            ):
                super().calculate(atoms, properties, system_changes)
                assert atoms is not None
                self.calls += 1
                x, y, z = atoms.positions[3]
                e = (
                    -2.0 * x * x
                    + 3.5 * y * y
                    + 4.0 * z * z
                    + 0.4 * x**3
                    - 0.6 * x * y * y
                )
                gx = -4.0 * x + 1.2 * x * x - 0.6 * y * y
                gy = 7.0 * y - 1.2 * x * y
                gz = 8.0 * z
                forces = np.zeros_like(atoms.positions, dtype=float)
                forces[3] = [-gx, -gy, -gz]
                self.results = {"energy": float(e), "forces": forces}

        class BiasedBaselineCalc(Calculator):
            implemented_properties = ["energy", "forces"]

            def calculate(
                self, atoms=None, properties=("energy",), system_changes=all_changes
            ):
                super().calculate(atoms, properties, system_changes)
                assert atoms is not None
                x, y, z = atoms.positions[3]
                xs = x - 0.08
                ys = y + 0.05
                e = 10.0 - 1.5 * xs * xs + 3.0 * ys * ys + 3.5 * z * z
                gx = -3.0 * xs
                gy = 6.0 * ys
                gz = 7.0 * z
                forces = np.zeros_like(atoms.positions, dtype=float)
                forces[3] = [-gx, -gy, -gz]
                self.results = {"energy": float(e), "forces": forces}

        return TargetCalc(), BiasedBaselineCalc()

    def test_converges_fast_and_respects_frozen_atom(self):
        target, baseline = self._analytic_saddle_calcs()
        start = Cluster(
            name="toy-saddle",
            symbols=["O", "O", "O", "H"],
            coords=np.array(
                [
                    [-2.0, 0.0, 0.0],
                    [-2.0, 2.0, 0.0],
                    [-2.0, 0.0, 2.0],
                    [0.18, 0.14, -0.09],
                ]
            ),
            frozen_indices=[0, 1, 2],
        )
        mode = np.array([[0.0, 0.0, 0.0]] * 3 + [[1.0, 0.0, 0.0]])

        ts, receipt = find_ts_delta(
            start,
            CHEAP_HF,
            baseline_calculator=baseline,
            baseline_name="biased-toy",
            target_calculator=target,
            initial_mode=mode,
            internal=False,
            fmax_ev_a=1e-3,
            max_dft_calls=15,
        )

        assert np.allclose(ts.coords[:3], start.coords[:3])
        assert np.linalg.norm(ts.coords[3]) < 1e-3
        assert receipt["physical_fmax_ev_a"] < 1e-3
        assert receipt["dft_force_calls"] == target.calls
        assert receipt["dft_force_calls"] <= 8
        assert receipt["baseline"] == "biased-toy"

    def test_fails_closed_when_budget_exhausted(self):
        target, baseline = self._analytic_saddle_calcs()
        start = Cluster(
            name="toy-saddle-tight",
            symbols=["O", "O", "O", "H"],
            coords=np.array(
                [
                    [-2.0, 0.0, 0.0],
                    [-2.0, 2.0, 0.0],
                    [-2.0, 0.0, 2.0],
                    [0.25, -0.20, 0.15],
                ]
            ),
            frozen_indices=[0, 1, 2],
        )
        with pytest.raises(RuntimeError, match="did not converge"):
            find_ts_delta(
                start,
                CHEAP_HF,
                baseline_calculator=baseline,
                target_calculator=target,
                internal=False,
                fmax_ev_a=1e-6,
                max_dft_calls=2,
            )

    def test_rejects_nonfinite_trust_radius_and_frozen_only_initial_mode(self):
        target, baseline = self._analytic_saddle_calcs()
        start = Cluster(
            name="toy-validation",
            symbols=["O", "O", "O", "H"],
            coords=np.array(
                [
                    [-2.0, 0.0, 0.0],
                    [-2.0, 2.0, 0.0],
                    [-2.0, 0.0, 2.0],
                    [0.18, 0.14, -0.09],
                ]
            ),
            frozen_indices=[0, 1, 2],
        )
        with pytest.raises(ValueError, match="finite"):
            find_ts_delta(
                start,
                CHEAP_HF,
                baseline_calculator=baseline,
                target_calculator=target,
                max_trust_radius_a=float("inf"),
            )

        # Mode strictly on frozen atom 0 has zero projection onto the free subspace.
        frozen_mode = np.array([[1.0, 0.0, 0.0]] + [[0.0, 0.0, 0.0]] * 3)
        with pytest.raises(ValueError, match="free coordinate subspace"):
            find_ts_delta(
                start,
                CHEAP_HF,
                baseline_calculator=baseline,
                target_calculator=target,
                initial_mode=frozen_mode,
                internal=False,
                max_dft_calls=3,
            )

    def test_rejects_nonfinite_target_forces_fail_closed(self):
        from ase.calculators.calculator import Calculator, all_changes

        class NanCalc(Calculator):
            implemented_properties = ["energy", "forces"]

            def calculate(
                self, atoms=None, properties=("energy",), system_changes=all_changes
            ):
                super().calculate(atoms, properties, system_changes)
                assert atoms is not None
                self.results = {
                    "energy": float("nan"),
                    "forces": np.full_like(atoms.positions, float("nan")),
                }

        with pytest.raises(RuntimeError, match="non-finite"):
            find_ts_delta(
                water(),
                CHEAP_HF,
                target_calculator=NanCalc(),
                max_dft_calls=3,
            )

    def test_rejects_force_converged_minimum_at_initial_geometry(self):
        from ase.calculators.calculator import Calculator, all_changes

        class BowlMinCalc(Calculator):
            implemented_properties = ["energy", "forces"]

            def calculate(
                self, atoms=None, properties=("energy",), system_changes=all_changes
            ):
                super().calculate(atoms, properties, system_changes)
                assert atoms is not None
                x, y, z = atoms.positions[3]
                e = 2.5 * x * x + 3.0 * y * y + 4.0 * z * z
                forces = np.zeros_like(atoms.positions, dtype=float)
                forces[3] = [-5.0 * x, -6.0 * y, -8.0 * z]
                self.results = {"energy": float(e), "forces": forces}

        minimum = Cluster(
            name="toy-minimum",
            symbols=["O", "O", "O", "H"],
            coords=np.array(
                [
                    [-2.0, 0.0, 0.0],
                    [-2.0, 2.0, 0.0],
                    [-2.0, 0.0, 2.0],
                    [0.0, 0.0, 0.0],
                ]
            ),
            frozen_indices=[0, 1, 2],
        )
        with pytest.raises(RuntimeError, match="not a first-order saddle"):
            find_ts_delta(
                minimum,
                CHEAP_HF,
                target_calculator=BowlMinCalc(),
                internal=False,
                fmax_ev_a=0.02,
                max_dft_calls=10,
            )

    def test_active_indices_preserves_temporary_freezes_on_returned_cluster(self):
        from ase.calculators.calculator import Calculator, all_changes

        # Atom 3 is the active saddle coordinate; atom 4 is an omitted spectator
        # experiencing a large nonzero force that was frozen during the search.
        class ActivePlusSpectatorCalc(Calculator):
            implemented_properties = ["energy", "forces"]

            def calculate(
                self, atoms=None, properties=("energy",), system_changes=all_changes
            ):
                super().calculate(atoms, properties, system_changes)
                assert atoms is not None
                x, y, z = atoms.positions[3]
                sx = atoms.positions[4, 0]
                e = -2.0 * x * x + 3.5 * y * y + 4.0 * z * z + 5.0 * sx
                forces = np.zeros_like(atoms.positions, dtype=float)
                forces[3] = [4.0 * x, -7.0 * y, -8.0 * z]
                forces[4] = [-5.0, 0.0, 0.0]  # large force on spectator atom 4
                self.results = {"energy": float(e), "forces": forces}

        start = Cluster(
            name="active-subspace",
            symbols=["O", "O", "O", "H", "H"],
            coords=np.array(
                [
                    [-2.0, 0.0, 0.0],
                    [-2.0, 2.0, 0.0],
                    [-2.0, 0.0, 2.0],
                    [0.12, -0.08, 0.05],
                    [2.0, 0.0, 0.0],
                ]
            ),
            frozen_indices=[0, 1, 2],
        )
        mode = np.array([[0.0, 0.0, 0.0]] * 3 + [[1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
        ts_sub, receipt = find_ts_delta(
            start,
            CHEAP_HF,
            target_calculator=ActivePlusSpectatorCalc(),
            active_indices=[3],
            initial_mode=mode,
            internal=False,
            fmax_ev_a=1e-3,
            max_dft_calls=12,
        )
        # Returned cluster preserves atom 4 in frozen_indices so no movable atom
        # in ts_sub exceeds fmax_ev_a.
        assert ts_sub.frozen_indices == [0, 1, 2, 4]
        assert receipt["active_subspace_frozen"] is True
        assert receipt["physical_fmax_ev_a"] < 1e-3
        assert receipt["unmasked_movable_fmax_ev_a"] >= 5.0

    def test_dft_never_evaluates_outside_trust_radius_and_propagates_calc_assertions(
        self,
    ):
        from ase.calculators.calculator import Calculator, all_changes

        evaluated_positions: list[np.ndarray] = []
        target, _ = self._analytic_saddle_calcs()

        class RecordingTarget(Calculator):
            implemented_properties = ["energy", "forces"]

            def calculate(
                self, atoms=None, properties=("energy",), system_changes=all_changes
            ):
                super().calculate(atoms, properties, system_changes)
                assert atoms is not None
                evaluated_positions.append(atoms.positions.copy())
                target.calculate(atoms, properties, system_changes)
                self.results = dict(target.results)

        # Far-shifted baseline whose saddle at x = +0.90 sits well outside
        # trust_radius = 0.06, tempting inner Sella to converge outside the ball.
        class FarBaseline(Calculator):
            implemented_properties = ["energy", "forces"]

            def calculate(
                self, atoms=None, properties=("energy",), system_changes=all_changes
            ):
                super().calculate(atoms, properties, system_changes)
                assert atoms is not None
                x, y, z = atoms.positions[3]
                xs = x - 0.90
                e = -2.0 * xs * xs + 3.5 * y * y + 4.0 * z * z
                forces = np.zeros_like(atoms.positions, dtype=float)
                forces[3] = [4.0 * xs, -7.0 * y, -8.0 * z]
                self.results = {"energy": float(e), "forces": forces}

        start = Cluster(
            name="trust-clamp",
            symbols=["O", "O", "O", "H"],
            coords=np.array(
                [
                    [-2.0, 0.0, 0.0],
                    [-2.0, 2.0, 0.0],
                    [-2.0, 0.0, 2.0],
                    [0.22, 0.10, -0.05],
                ]
            ),
            frozen_indices=[0, 1, 2],
        )
        fixed_r = 0.08
        mode = np.array([[0.0, 0.0, 0.0]] * 3 + [[1.0, 0.0, 0.0]])
        _, _ = find_ts_delta(
            start,
            CHEAP_HF,
            baseline_calculator=FarBaseline(),
            target_calculator=RecordingTarget(),
            initial_mode=mode,
            internal=False,
            initial_trust_radius_a=fixed_r,
            min_trust_radius_a=fixed_r,
            max_trust_radius_a=fixed_r,
            fmax_ev_a=1e-3,
            max_dft_calls=15,
        )
        for k in range(1, len(evaluated_positions)):
            min_dist = min(
                float(np.linalg.norm(evaluated_positions[k][3] - prev[3]))
                for prev in evaluated_positions[:k]
            )
            assert min_dist <= fixed_r + 1e-6

        # Unrelated AssertionError from baseline calculator must propagate, NOT
        # be swallowed as surrogate_converged.
        class AssertingBaseline(Calculator):
            implemented_properties = ["energy", "forces"]

            def __init__(self) -> None:
                super().__init__()
                self.calls = 0

            def calculate(
                self, atoms=None, properties=("energy",), system_changes=all_changes
            ):
                super().calculate(atoms, properties, system_changes)
                assert atoms is not None
                self.calls += 1
                if self.calls > 1:
                    raise AssertionError("calculator invariant broken")
                self.results = {
                    "energy": 0.0,
                    "forces": np.zeros_like(atoms.positions, dtype=float),
                }

        with pytest.raises(AssertionError, match="calculator invariant broken"):
            find_ts_delta(
                start,
                CHEAP_HF,
                baseline_calculator=AssertingBaseline(),
                target_calculator=target,
                internal=False,
                max_dft_calls=5,
            )


class TestOrbMolWrapper:
    def test_missing_dependency_raises_actionable_import_error(self, monkeypatch):
        real_import = builtins.__import__

        def fake_import(name, *args, **kwargs):
            if name == "orb_models" or name.startswith("orb_models."):
                raise ImportError("No module named 'orb_models'")
            return real_import(name, *args, **kwargs)

        monkeypatch.setattr(builtins, "__import__", fake_import)
        with pytest.raises(ImportError, match="mlip"):
            make_orbmol_calculator()

    def test_translates_pyscf_spin_to_multiplicity(self, monkeypatch):
        from ase import Atoms

        seen_info: list[dict] = []

        class FakeOrbCalc:
            def __init__(self, model, atoms_adapter=None, device="cpu"):
                self.model = model
                self.atoms_adapter = atoms_adapter
                self.device = device
                self.results = {}

            def calculate(self, atoms, properties, system_changes):
                seen_info.append(dict(atoms.info))
                self.results = {
                    "energy": -1.25,
                    "forces": np.zeros_like(atoms.positions),
                }

        fake_torch = types.ModuleType("torch")
        fake_torch.cuda = types.SimpleNamespace(is_available=lambda: False)

        fake_pretrained = types.ModuleType("orb_models.forcefield.pretrained")
        fake_pretrained.orb_v3_conservative_omol = (
            lambda device="cpu", precision="float64", compile=False: (
                ("fake-model", device, precision, compile),
                "fake-adapter",
            )
        )
        fake_calc_mod = types.ModuleType("orb_models.forcefield.inference.calculator")
        fake_calc_mod.ORBCalculator = FakeOrbCalc
        fake_inf = types.ModuleType("orb_models.forcefield.inference")
        fake_inf.calculator = fake_calc_mod
        fake_ff = types.ModuleType("orb_models.forcefield")
        fake_ff.pretrained = fake_pretrained
        fake_ff.inference = fake_inf
        fake_root = types.ModuleType("orb_models")
        fake_root.forcefield = fake_ff

        monkeypatch.setitem(sys.modules, "torch", fake_torch)
        monkeypatch.setitem(sys.modules, "orb_models", fake_root)
        monkeypatch.setitem(sys.modules, "orb_models.forcefield", fake_ff)
        monkeypatch.setitem(
            sys.modules, "orb_models.forcefield.pretrained", fake_pretrained
        )
        monkeypatch.setitem(sys.modules, "orb_models.forcefield.inference", fake_inf)
        monkeypatch.setitem(
            sys.modules, "orb_models.forcefield.inference.calculator", fake_calc_mod
        )

        # Quarry/PySCF spin=1 (doublet, 2S=1) -> OrbMol multiplicity = 2.
        calc = make_orbmol_calculator(charge=-1, spin=1, device="cpu")
        w = water()
        atoms = Atoms(symbols=w.symbols, positions=w.coords)
        atoms.calc = calc
        assert atoms.get_potential_energy() == pytest.approx(-1.25)
        assert seen_info == [{"charge": -1, "spin": 2}]
        assert calc.eval_calls == 1


@pytest.mark.slow
class TestFindTsDeltaHcnCpu:
    def test_delta_sella_matches_pure_dft_ts_with_fewer_calls(self):
        # Target: PBE/STO-3G; cheap baseline: HF/STO-3G.
        guess = _hcn_ts_guess()

        # Pure-DFT Sella reference (counted)
        ref_calc = _counting_calculator(
            make_ase_calculator(CHEAP_DFT, guess.charge, guess.spin)
        )
        from ase import Atoms
        from sella import Sella

        ref_atoms = Atoms(symbols=guess.symbols, positions=guess.coords.copy())
        ref_atoms.calc = ref_calc
        ref_dyn = Sella(ref_atoms, order=1, internal=True, logfile="/dev/null")
        assert ref_dyn.run(fmax=0.02, steps=120)
        ts_ref = replace(guess, coords=ref_atoms.positions.copy(), name="hcn-ref-ts")
        e_ref = energy(ts_ref, CHEAP_DFT)

        # Delta-Sella: HF/STO-3G baseline + online DeltaGP targeting PBE/STO-3G
        base_calc = make_ase_calculator(CHEAP_HF, guess.charge, guess.spin)
        target_calc = _counting_calculator(
            make_ase_calculator(CHEAP_DFT, guess.charge, guess.spin)
        )
        ts_delta, receipt = find_ts_delta(
            guess,
            CHEAP_DFT,
            baseline_calculator=base_calc,
            baseline_name="hf/sto-3g",
            target_calculator=target_calc,
            fmax_ev_a=0.02,
            max_dft_calls=25,
        )

        freq = verify_ts(ts_delta, CHEAP_DFT)
        assert freq.n_imaginary == 1
        assert 500.0 < freq.imaginary_cm[0] < 3500.0
        assert energy(ts_delta, CHEAP_DFT) == pytest.approx(e_ref, abs=1e-4)
        assert receipt["physical_fmax_ev_a"] < 0.02
        assert receipt["dft_force_calls"] == target_calc.calls
        assert receipt["dft_force_calls"] < ref_calc.calls

    def test_pure_gp_sella_zero_baseline_finds_hcn_ts(self):
        guess = _hcn_ts_guess()
        ts_gp, receipt = find_ts_delta(
            guess,
            CHEAP_HF,
            baseline_calculator=None,
            fmax_ev_a=0.02,
            max_dft_calls=30,
        )
        freq = verify_ts(ts_gp, CHEAP_HF)
        assert freq.n_imaginary == 1
        assert 500.0 < freq.imaginary_cm[0] < 3500.0
        assert receipt["baseline"] == "zero"
        assert receipt["physical_fmax_ev_a"] < 0.02
        # Sanity check against direct find_ts
        ts_ref = find_ts(guess, CHEAP_HF, fmax_ev_a=0.02, max_steps=120)
        assert energy(ts_gp, CHEAP_HF) == pytest.approx(
            energy(ts_ref, CHEAP_HF), abs=1e-4
        )
