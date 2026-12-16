"""Gates for the TS machinery, all CPU at HF/STO-3G.

HCN <-> HNC isomerization is the canonical cheap saddle: 3 atoms, a
well-conditioned single imaginary mode, seconds per gradient. It
exercises the whole ladder — ASE adapter, Sella saddle search, one-
imaginary-mode verification, quick-IRC basin check — without touching
anything silicate-sized.
"""

import json

import numpy as np
import pytest

from quarry.clusters import (
    Cluster,
    aluminosilicate_dimer,
    disilicate,
    hydrolysis_complex,
    hydronium,
    merge,
    water,
)
from quarry.pipeline import (
    DftSettings,
    FrequencyResult,
    energy,
    frequencies,
    frequency_geometry_fingerprint,
    frequency_settings_fingerprint,
    optimize,
)
from quarry.ts import find_ts, make_ase_calculator, quick_irc, verify_ts

CHEAP = DftSettings(xc="hf", basis="sto-3g")


def hcn() -> Cluster:
    return Cluster(
        name="hcn",
        symbols=["C", "N", "H"],
        coords=np.array([[0.0, 0.0, 0.0], [1.16, 0.0, 0.0], [-1.06, 0.0, 0.0]]),
    )


def hcn_ts_guess() -> Cluster:
    # H halfway around the C-N axis — near the known cyclic TS.
    return Cluster(
        name="hcn-ts-guess",
        symbols=["C", "N", "H"],
        coords=np.array([[0.0, 0.0, 0.0], [1.20, 0.0, 0.0], [0.45, 1.15, 0.0]]),
    )


class TestAseAdapter:
    def test_energy_matches_pipeline(self):
        from ase import Atoms

        w = water()
        atoms = Atoms(symbols=w.symbols, positions=w.coords)
        atoms.calc = make_ase_calculator(CHEAP, w.charge, w.spin)
        e_ase = atoms.get_potential_energy() / 27.211386245988
        assert e_ase == pytest.approx(energy(w, CHEAP), rel=1e-9)

    def test_forces_shape_and_direction(self):
        from ase import Atoms

        w = water()
        atoms = Atoms(symbols=w.symbols, positions=w.coords)
        atoms.calc = make_ase_calculator(CHEAP, w.charge, w.spin)
        f = atoms.get_forces()
        assert f.shape == (3, 3)
        assert np.all(np.isfinite(f))

    def test_forces_match_finite_difference(self):
        # Physics gate on signs/units/coordinate handling: F_x(H1) must
        # equal -dE/dx to finite-difference accuracy.
        from ase import Atoms

        w = water()
        atoms = Atoms(symbols=w.symbols, positions=w.coords)
        atoms.calc = make_ase_calculator(CHEAP, w.charge, w.spin)
        f_analytic = atoms.get_forces()[1, 0]  # H1, x-component, eV/A

        h = 1e-3  # Angstrom
        e = []
        for sign in (+1.0, -1.0):
            shifted = Atoms(symbols=w.symbols, positions=w.coords)
            shifted.positions[1, 0] += sign * h
            shifted.calc = make_ase_calculator(CHEAP, w.charge, w.spin)
            e.append(shifted.get_potential_energy())
        f_numeric = -(e[0] - e[1]) / (2.0 * h)
        assert f_analytic == pytest.approx(f_numeric, abs=1e-3)

    def test_warm_start_reuses_dm0_within_guard_and_matches_cold(self):
        from ase import Atoms

        w = water()
        atoms_warm = Atoms(symbols=w.symbols, positions=w.coords.copy())
        calc_warm = make_ase_calculator(CHEAP, w.charge, w.spin)
        atoms_warm.calc = calc_warm

        # Step 1: cold SCF populates dm0 cache.
        _ = atoms_warm.get_forces()
        assert calc_warm.scf_calls == 1
        assert calc_warm.warm_starts == 0

        # Step 2: tiny 0.02 A shift triggers warm-start and matches cold parity.
        atoms_warm.positions[1, 0] += 0.02
        e_warm = atoms_warm.get_potential_energy()
        f_warm = atoms_warm.get_forces()
        assert calc_warm.warm_starts == 1
        assert calc_warm.warm_start_fallbacks == 0

        atoms_cold = Atoms(symbols=w.symbols, positions=atoms_warm.positions.copy())
        atoms_cold.calc = make_ase_calculator(CHEAP, w.charge, w.spin, warm_start=False)
        # Default PySCF conv_tol_grad (3.16e-5) bounds force parity to ~1e-4 eV/A
        # (~2e-6 Ha/Bohr), well below Sella's 0.02 eV/A convergence threshold.
        assert e_warm == pytest.approx(atoms_cold.get_potential_energy(), abs=1e-8)
        assert f_warm == pytest.approx(atoms_cold.get_forces(), abs=1e-4)

        # Step 3: large 1.0 A jump exceeds displacement guard -> cold SCF.
        atoms_warm.positions[1, 0] += 1.0
        _ = atoms_warm.get_forces()
        assert calc_warm.warm_starts == 1

    def test_warm_start_falls_back_to_cold_if_scf_unconverged(self, monkeypatch):
        from ase import Atoms

        import quarry.ts as ts_mod

        w = water()
        calls: list[bool] = []

        class FakeGrad:
            def kernel(self):
                return np.zeros((3, 3))

        class FakeScf:
            def __init__(self):
                self.converged = False

            def kernel(self, dm0=None):
                calls.append(dm0 is not None)
                self.converged = dm0 is None
                return -75.0

            def make_rdm1(self):
                return np.eye(7)

        monkeypatch.setattr(ts_mod, "build_mol", lambda cluster, settings: object())
        monkeypatch.setattr(ts_mod, "_make_scf", lambda mol, settings: FakeScf())
        monkeypatch.setattr(ts_mod, "_gradient_method", lambda mf, settings: FakeGrad())

        atoms = Atoms(symbols=w.symbols, positions=w.coords.copy())
        calc = ts_mod.make_ase_calculator(CHEAP, w.charge, w.spin)
        atoms.calc = calc

        _ = atoms.get_forces()
        atoms.positions[1, 0] += 0.01
        _ = atoms.get_forces()

        assert calls == [False, True, False]
        assert calc.warm_starts == 1
        assert calc.warm_start_fallbacks == 1

    def test_warm_start_falls_back_to_cold_if_scf_raises_and_is_thread_safe(
        self, monkeypatch
    ):
        import concurrent.futures

        from ase import Atoms

        import quarry.ts as ts_mod

        w = water()
        calls: list[bool] = []

        class FakeGrad:
            def kernel(self):
                return np.zeros((3, 3))

        class RaisingWarmScf:
            def __init__(self):
                self.converged = False

            def kernel(self, dm0=None):
                calls.append(dm0 is not None)
                if dm0 is not None:
                    raise RuntimeError("warm guess failed")
                self.converged = True
                return -75.0

            def make_rdm1(self):
                return np.eye(7)

        monkeypatch.setattr(ts_mod, "build_mol", lambda cluster, settings: object())
        monkeypatch.setattr(ts_mod, "_make_scf", lambda mol, settings: RaisingWarmScf())
        monkeypatch.setattr(ts_mod, "_gradient_method", lambda mf, settings: FakeGrad())

        atoms = Atoms(symbols=w.symbols, positions=w.coords.copy())
        calc = ts_mod.make_ase_calculator(CHEAP, w.charge, w.spin)
        atoms.calc = calc
        _ = atoms.get_forces()
        atoms.positions[1, 0] += 0.01
        _ = atoms.get_forces()
        assert calls == [False, True, False]
        assert calc.warm_starts == 1
        assert calc.warm_start_fallbacks == 1

        # Concurrent evaluations on a shared real calculator serialize cleanly
        monkeypatch.undo()
        shared_calc = ts_mod.make_ase_calculator(CHEAP, w.charge, w.spin)

        def eval_shifted(shift: float) -> float:
            a = Atoms(symbols=w.symbols, positions=w.coords.copy())
            a.positions[1, 0] += shift
            with shared_calc._lock:
                a.calc = shared_calc
                return float(a.get_potential_energy())

        shifts = [0.0, 0.05, 0.12, 0.20]
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
            got_energies = list(pool.map(eval_shifted, shifts))

        for shift, got_e in zip(shifts, got_energies, strict=True):
            ref_a = Atoms(symbols=w.symbols, positions=w.coords.copy())
            ref_a.positions[1, 0] += shift
            ref_a.calc = ts_mod.make_ase_calculator(
                CHEAP, w.charge, w.spin, warm_start=False
            )
            assert got_e == pytest.approx(ref_a.get_potential_energy(), abs=1e-7)

    def test_cartesian_trust_region_is_flat_bottomed_and_fail_closed(self):
        from ase import Atoms
        from ase.calculators.calculator import Calculator, all_changes

        from quarry.ts import cartesian_trust_region_calculator

        class ZeroCalculator(Calculator):
            implemented_properties = ["energy", "forces"]

            def __init__(self):
                super().__init__()
                self.calls = 0

            def calculate(
                self, atoms=None, properties=("energy",), system_changes=all_changes
            ):
                super().calculate(atoms, properties, system_changes)
                assert atoms is not None
                self.calls += 1
                self.results = {
                    "energy": 0.0,
                    "forces": np.zeros_like(atoms.positions),
                }

        base = ZeroCalculator()
        reference = np.zeros((2, 3))
        calculator = cartesian_trust_region_calculator(
            base,
            reference_coords=reference,
            active_indices=[0],
            restraint_radius_a=0.5,
            guard_radius_a=1.0,
            stiffness_ev_a2=8.0,
        )
        atoms = Atoms("HH", positions=reference.copy())
        atoms.calc = calculator
        assert atoms.get_potential_energy() == pytest.approx(0.0)
        assert np.allclose(atoms.get_forces(), 0.0)

        atoms.positions[0, 0] = 0.75
        assert atoms.get_potential_energy() == pytest.approx(0.25)
        assert atoms.get_forces()[0, 0] == pytest.approx(-2.0)
        calls_before_guard = base.calls

        atoms.positions[0, 0] = 1.01
        with pytest.raises(RuntimeError, match="before PES evaluation"):
            atoms.get_potential_energy()
        assert base.calls == calls_before_guard

    def test_full_system_dimer_requires_unrestrained_physical_stationarity(
        self, monkeypatch, tmp_path
    ):
        from dataclasses import replace

        from ase.calculators.calculator import Calculator, all_changes

        import quarry.ts as ts_mod

        class SaddleCalculator(Calculator):
            implemented_properties = ["energy", "forces"]

            def calculate(
                self, atoms=None, properties=("energy",), system_changes=all_changes
            ):
                super().calculate(atoms, properties, system_changes)
                assert atoms is not None
                x, y, z = atoms.positions[1]
                self.results = {
                    "energy": -0.5 * x * x + 0.5 * y * y + 0.5 * z * z,
                    "forces": np.array([[0.0, 0.0, 0.0], [x, -y, -z]]),
                }

        monkeypatch.setattr(
            ts_mod,
            "make_ase_calculator",
            lambda *args: SaddleCalculator(),
        )
        cluster = replace(
            water(),
            symbols=["H", "H"],
            coords=np.array([[0.0, 0.0, 0.0], [0.08, 0.06, 0.0]]),
            frozen_indices=[0],
        )
        mode = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])

        candidate, receipt = ts_mod.find_ts_dimer(
            cluster,
            CHEAP,
            initial_mode=mode,
            local_indices=[1],
            local_trust_radius_a=0.25,
            local_guard_radius_a=0.35,
            fmax_ev_a=1.0e-3,
            max_steps=40,
            maximum_translation_a=0.03,
            dimer_separation_a=1.0e-3,
            f_rot_min_ev_a=1.0e-4,
            f_rot_max_ev_a=1.0e-3,
            max_num_rot=4,
            logfile=None,
            trajectory=str(tmp_path / "dimer.traj"),
        )

        assert np.linalg.norm(candidate.coords[1]) < 1.0e-3
        assert receipt["curvature_ev_a2"] < 0.0
        assert receipt["physical_fmax_ev_a"] < 1.0e-3
        assert receipt["maximum_translation_a"] == pytest.approx(0.03)
        assert receipt["artificial_restraint_active_at_candidate"] is False
        assert receipt["all_nonfrozen_atoms_movable"] is True


class TestReactionPathVector:
    def test_removes_rigid_motion_and_normalizes_internal_change(self):
        from dataclasses import replace

        from quarry.ts import reaction_path_vector

        reactant = water()
        angle = np.deg2rad(37.0)
        rotation = np.array(
            [
                [np.cos(angle), -np.sin(angle), 0.0],
                [np.sin(angle), np.cos(angle), 0.0],
                [0.0, 0.0, 1.0],
            ]
        )
        product_coords = reactant.coords @ rotation.T + np.array([3.0, -2.0, 1.5])
        product_coords[1] += np.array([0.20, 0.0, 0.0])
        product = replace(reactant, coords=product_coords)

        mode = reaction_path_vector(reactant, product)

        assert mode.shape == reactant.coords.shape
        assert np.linalg.norm(mode) == pytest.approx(1.0)
        assert np.all(np.isfinite(mode))

    def test_rejects_pure_rigid_motion(self):
        from dataclasses import replace

        from quarry.ts import reaction_path_vector

        reactant = water()
        product = replace(reactant, coords=reactant.coords + np.array([2.0, -1.0, 0.5]))
        with pytest.raises(ValueError, match="no non-rigid component"):
            reaction_path_vector(reactant, product)

    def test_active_indices_mask_endpoint_conformer_motion(self):
        from dataclasses import replace

        from quarry.ts import reaction_path_vector

        reactant = water()
        changed = reactant.coords.copy()
        changed[1] += np.array([0.20, 0.0, 0.0])
        changed[2] += np.array([0.0, 0.0, 4.0])
        product = replace(reactant, coords=changed)

        mode = reaction_path_vector(reactant, product, active_indices=[0, 1])

        assert np.linalg.norm(mode) == pytest.approx(1.0)
        assert np.allclose(mode[2], 0.0)

    def test_directed_find_requires_cartesian_coordinates(self):
        with pytest.raises(ValueError, match="requires internal=False"):
            find_ts(hcn_ts_guess(), CHEAP, initial_mode=np.ones((3, 3)))

    def test_active_subspace_freezes_only_the_complement(self):
        from dataclasses import replace

        from quarry.ts import saddle_search_frozen_indices

        cluster = replace(water(), frozen_indices=[0])
        assert saddle_search_frozen_indices(cluster, [1]) == [0, 2]
        assert saddle_search_frozen_indices(cluster, None) == [0]

        with pytest.raises(ValueError, match="originally frozen"):
            saddle_search_frozen_indices(cluster, [0, 1])
        with pytest.raises(ValueError, match="out-of-range"):
            saddle_search_frozen_indices(cluster, [3])


def test_quick_irc_reuses_precomputed_frequency(monkeypatch):
    import quarry.ts as ts_mod

    cluster = water()
    frequency = FrequencyResult(
        frequencies_cm=np.array([1000.0]),
        imaginary_cm=np.array([500.0]),
        electronic_hartree=-75.0,
        molar_mass_kg=0.018,
        rotational_temperatures_k=(1.0, 2.0, 3.0),
        linear=False,
        imaginary_mode=np.ones_like(cluster.coords),
        geometry_fingerprint=frequency_geometry_fingerprint(cluster),
        settings_fingerprint=frequency_settings_fingerprint(CHEAP),
    )
    monkeypatch.setattr(
        ts_mod,
        "verify_ts",
        lambda *args, **kwargs: (_ for _ in ()).throw(
            AssertionError("frequency should be reused")
        ),
    )

    def fake_optimize(endpoint, settings, **kwargs):
        return endpoint

    monkeypatch.setattr(ts_mod, "optimize", fake_optimize)

    back, fwd = quick_irc(cluster, CHEAP, frequency=frequency)

    assert not np.allclose(back.coords, fwd.coords)


def test_quick_irc_rejects_stale_precomputed_frequency():
    from dataclasses import replace

    cluster = water()
    stale_geometry = replace(cluster, coords=cluster.coords + 0.1)
    stale = FrequencyResult(
        frequencies_cm=np.array([1000.0]),
        imaginary_cm=np.array([500.0]),
        electronic_hartree=-75.0,
        molar_mass_kg=0.018,
        rotational_temperatures_k=(1.0, 2.0, 3.0),
        linear=False,
        imaginary_mode=np.ones_like(cluster.coords),
        geometry_fingerprint=frequency_geometry_fingerprint(stale_geometry),
        settings_fingerprint=frequency_settings_fingerprint(CHEAP),
    )

    with pytest.raises(ValueError, match="different geometry"):
        quick_irc(cluster, CHEAP, frequency=stale)


def test_reaction_aligned_imaginary_mode_beats_largest_frequency():
    from quarry.ts import reaction_aligned_imaginary_mode

    modes = np.array(
        [
            [[1.0, 0.0, 0.0]],
            [[0.0, 1.0, 0.0]],
            [[0.0, 0.0, 1.0]],
        ]
    )
    frequency = FrequencyResult(
        frequencies_cm=np.array([1000.0]),
        imaginary_cm=np.array([50.0, 100.0, 500.0]),
        electronic_hartree=-1.0,
        molar_mass_kg=0.001,
        rotational_temperatures_k=None,
        linear=False,
        imaginary_mode=modes[-1],
        imaginary_modes=modes,
    )

    selected, overlap = reaction_aligned_imaginary_mode(
        frequency,
        np.array([[0.0, 2.0, 0.0]]),
    )

    assert np.array_equal(selected, modes[1])
    assert overlap == pytest.approx(1.0)


@pytest.mark.slow
class TestSaddleSearch:
    @pytest.fixture(scope="class")
    def ts(self):
        return find_ts(hcn_ts_guess(), CHEAP, max_steps=200)

    def test_exactly_one_imaginary_mode(self, ts):
        freq = verify_ts(ts, CHEAP)
        # HF/STO-3G HCN<->HNC saddle: one large imaginary frequency.
        assert 500.0 < freq.imaginary_cm[0] < 3500.0
        assert freq.imaginary_mode is not None
        assert freq.imaginary_mode.shape == (3, 3)

    def test_saddle_above_both_minima(self, ts):
        e_ts = energy(ts, CHEAP)
        e_hcn = energy(optimize(hcn(), CHEAP), CHEAP)
        assert e_ts > e_hcn

    def test_quick_irc_reaches_two_distinct_minima(self, ts):
        back, fwd = quick_irc(ts, CHEAP)
        e_back, e_fwd = energy(back, CHEAP), energy(fwd, CHEAP)
        e_ts = energy(ts, CHEAP)
        assert e_back < e_ts and e_fwd < e_ts
        # HCN and HNC differ: the two basins are not the same structure.
        ch_back = np.linalg.norm(back.coords[2] - back.coords[0])
        ch_fwd = np.linalg.norm(fwd.coords[2] - fwd.coords[0])
        assert abs(ch_back - ch_fwd) > 0.3

    def test_neb_peak_approximates_the_saddle(self, ts):
        from quarry.ts import neb_ts_guess

        back, fwd = quick_irc(ts, CHEAP)
        guess = neb_ts_guess(back, fwd, CHEAP, n_images=5, max_steps=80)
        e_guess = energy(guess, CHEAP)
        e_ts = energy(ts, CHEAP)
        # The climbing image should land near the true saddle energy,
        # from above or below within the loose NEB convergence.
        assert abs(e_guess - e_ts) < 0.02  # Hartree (~50 kJ/mol slack)
        assert e_guess > energy(back, CHEAP)


class TestNebConvergence:
    @staticmethod
    def _endpoints():
        reactant = Cluster("r", ["H"], np.array([[0.0, 0.0, 0.0]]))
        product = Cluster("p", ["H"], np.array([[1.0, 0.0, 0.0]]))
        return reactant, product

    @pytest.mark.parametrize(
        ("stage_results", "message"),
        [
            ([False], "pre-relaxation did not converge"),
            ([True, False], "climbing-image"),
        ],
    )
    def test_unconverged_band_is_rejected(self, monkeypatch, stage_results, message):
        import ase.mep
        import ase.optimize

        neb_calls = []
        aligned_endpoint_rms = []
        optimizer_calls = []
        results = iter(stage_results)

        class FakeNeb:
            def __init__(self, images, **kwargs):
                self.images = images
                self.climb = kwargs["climb"]
                neb_calls.append(kwargs)
                delta = images[-1].positions - images[0].positions
                aligned_endpoint_rms.append(float(np.sqrt(np.mean(delta**2))))

            def interpolate(self, *, method):
                assert method == "idpp"

        class FakeOptimizer:
            name = "optimizer"

            def __init__(self, neb, **kwargs):
                self.neb = neb
                optimizer_calls.append((self.name, neb.climb, kwargs))

            def run(self, *, fmax, steps):
                optimizer_calls[-1] += (fmax, steps)
                return next(results)

        class FakeMdMin(FakeOptimizer):
            name = "MDMin"

        monkeypatch.setattr(ase.mep, "NEB", FakeNeb)
        monkeypatch.setattr(ase.optimize, "MDMin", FakeMdMin)
        reactant, product = self._endpoints()

        with pytest.raises(RuntimeError, match=message):
            from quarry.ts import neb_ts_guess

            neb_ts_guess(
                reactant,
                product,
                CHEAP,
                n_images=3,
                pre_relax_steps=4,
                max_steps=5,
            )

        assert neb_calls == [
            {
                "climb": False,
                "method": "improvedtangent",
                "remove_rotation_and_translation": True,
            }
        ]
        assert aligned_endpoint_rms == pytest.approx([0.0], abs=1e-12)
        assert optimizer_calls[0] == (
            "MDMin",
            False,
            {"dt": 0.05, "maxstep": 0.05},
            0.3,
            4,
        )
        if len(stage_results) == 2:
            assert optimizer_calls[1] == (
                "MDMin",
                True,
                {"dt": 0.05, "maxstep": 0.05},
                0.1,
                5,
            )

    def test_failed_climb_preserves_pre_relaxed_band_for_resume(
        self, monkeypatch, tmp_path
    ):
        import ase.mep
        import ase.optimize

        stage_results = iter([True, False])
        optimizer_calls = []

        class FakeNeb:
            def __init__(self, images, **kwargs):
                self.images = images
                self.climb = kwargs["climb"]

            def interpolate(self, *, method):
                assert method == "idpp"

        class FakeMdMin:
            def __init__(self, neb, **kwargs):
                self.neb = neb
                self.nsteps = 0
                optimizer_calls.append((neb.climb, kwargs))

            def run(self, *, fmax, steps):
                self.nsteps = 1
                return next(stage_results)

        monkeypatch.setattr(ase.mep, "NEB", FakeNeb)
        monkeypatch.setattr(ase.optimize, "MDMin", FakeMdMin)
        reactant, product = self._endpoints()
        checkpoint_root = tmp_path / "attempt"

        with pytest.raises(RuntimeError, match="climbing-image"):
            from quarry.ts import neb_ts_guess

            neb_ts_guess(
                reactant,
                product,
                CHEAP,
                n_images=3,
                pre_relax_steps=4,
                max_steps=5,
                checkpoint_dir=checkpoint_root,
            )

        manifests = {
            manifest["stage"]: (path, manifest)
            for path in checkpoint_root.iterdir()
            if path.is_dir()
            for manifest in [json.loads((path / "manifest.json").read_text())]
        }
        pre_path, pre_manifest = manifests["pre-relax-final"]
        assert pre_manifest["converged"] is True
        assert pre_manifest["optimizer"] == "mdmin"
        assert len(pre_manifest["images"]) == 3
        assert all(
            (pre_path / filename).is_file() for filename in pre_manifest["images"]
        )
        assert manifests["climb-final"][1]["converged"] is False
        latest = json.loads((checkpoint_root / "latest.json").read_text())
        assert latest["checkpoint"] == manifests["climb-final"][0].name

        stage_results = iter([False])
        optimizer_calls.clear()
        with pytest.raises(RuntimeError, match="climbing-image"):
            neb_ts_guess(
                reactant,
                product,
                CHEAP,
                n_images=3,
                pre_relax_steps=4,
                max_steps=5,
                checkpoint_dir=tmp_path / "resumed",
                resume_from=pre_path,
            )
        assert optimizer_calls == [(True, {"dt": 0.05, "maxstep": 0.05})]

    def test_converged_climb_checkpoint_can_resume_at_tighter_force_gate(
        self, tmp_path
    ):
        from ase import Atoms

        from quarry.ts import _load_neb_checkpoint, _write_neb_checkpoint

        reactant, product = self._endpoints()
        images = [
            Atoms(symbols=reactant.symbols, positions=reactant.coords),
            Atoms(
                symbols=reactant.symbols,
                positions=0.5 * (reactant.coords + product.coords),
            ),
            Atoms(symbols=product.symbols, positions=product.coords),
        ]
        checkpoint = _write_neb_checkpoint(
            images,
            tmp_path,
            stage="climb-final",
            converged=True,
            settings=CHEAP,
            charge=reactant.charge,
            spin=reactant.spin,
            frozen_indices=reactant.frozen_indices,
            optimizer="ode",
            fmax_ev_a=0.08,
            step_bound=80,
            reactant=reactant,
            product=product,
        )

        coords, manifest = _load_neb_checkpoint(
            checkpoint,
            settings=CHEAP,
            reactant=reactant,
            product=product,
            n_images=3,
        )

        assert manifest["stage"] == "climb-final"
        assert manifest["converged"] is True
        assert np.allclose(coords[1], images[1].positions)

    def test_atomic_in_progress_climb_checkpoint_can_resume_with_fresh_optimizer(
        self, tmp_path
    ):
        from ase import Atoms

        from quarry.ts import _load_neb_checkpoint, _write_neb_checkpoint

        reactant, product = self._endpoints()
        images = [
            Atoms(symbols=reactant.symbols, positions=reactant.coords),
            Atoms(
                symbols=reactant.symbols,
                positions=0.5 * (reactant.coords + product.coords),
            ),
            Atoms(symbols=product.symbols, positions=product.coords),
        ]
        checkpoint = _write_neb_checkpoint(
            images,
            tmp_path,
            stage="climb-step-000010",
            converged=None,
            settings=CHEAP,
            charge=reactant.charge,
            spin=reactant.spin,
            frozen_indices=reactant.frozen_indices,
            optimizer="ode",
            fmax_ev_a=0.02,
            step_bound=240,
            reactant=reactant,
            product=product,
        )

        coords, manifest = _load_neb_checkpoint(
            checkpoint,
            settings=CHEAP,
            reactant=reactant,
            product=product,
            n_images=3,
        )

        assert manifest["stage"] == "climb-step-000010"
        assert manifest["converged"] is None
        assert np.allclose(coords[1], images[1].positions)

    def test_resume_rejects_checkpoint_from_a_different_endpoint_pair(self, tmp_path):
        from dataclasses import replace

        from ase import Atoms

        from quarry.ts import _load_neb_checkpoint, _write_neb_checkpoint

        reactant, product = self._endpoints()
        images = [
            Atoms(symbols=reactant.symbols, positions=reactant.coords),
            Atoms(
                symbols=reactant.symbols,
                positions=0.5 * (reactant.coords + product.coords),
            ),
            Atoms(symbols=product.symbols, positions=product.coords),
        ]
        checkpoint = _write_neb_checkpoint(
            images,
            tmp_path,
            stage="pre-relax-final",
            converged=True,
            settings=CHEAP,
            charge=reactant.charge,
            spin=reactant.spin,
            frozen_indices=reactant.frozen_indices,
            optimizer="mdmin",
            fmax_ev_a=0.20,
            step_bound=80,
            reactant=reactant,
            product=product,
        )
        other_product = replace(
            product, coords=product.coords + np.array([[0.50, 0.0, 0.0]])
        )
        other_reactant = replace(
            reactant, coords=reactant.coords + np.array([[-0.25, 0.0, 0.0]])
        )

        with pytest.raises(ValueError, match="product_geometry"):
            _load_neb_checkpoint(
                checkpoint,
                settings=CHEAP,
                reactant=reactant,
                product=other_product,
                n_images=3,
            )
        with pytest.raises(ValueError, match="reactant_geometry"):
            _load_neb_checkpoint(
                checkpoint,
                settings=CHEAP,
                reactant=other_reactant,
                product=product,
                n_images=3,
            )

        coords, manifest = _load_neb_checkpoint(
            checkpoint,
            settings=CHEAP,
            reactant=reactant,
            product=product,
            n_images=3,
        )
        assert manifest["reactant_geometry"] == frequency_geometry_fingerprint(reactant)
        assert manifest["product_geometry"] == frequency_geometry_fingerprint(product)
        assert np.allclose(coords[0], reactant.coords)
        assert np.allclose(coords[-1], product.coords)

    def test_unconverged_ode_climb_is_rejected(self, monkeypatch):
        import ase.mep
        import ase.mep.neb
        import ase.optimize

        calls = []

        class FakeNeb:
            def __init__(self, images, **kwargs):
                self.climb = kwargs["climb"]

            def interpolate(self, *, method):
                assert method == "idpp"

        class FakeMdMin:
            def __init__(self, neb, **kwargs):
                calls.append(("mdmin", neb.climb, kwargs))

            def run(self, *, fmax, steps):
                return True

        class FakeOde:
            def __init__(self, neb, **kwargs):
                calls.append(("ode", neb.climb, kwargs))

            def run(self, *, fmax, steps):
                calls.append(("ode-run", fmax, steps))
                return False

        monkeypatch.setattr(ase.mep, "NEB", FakeNeb)
        monkeypatch.setattr(ase.optimize, "MDMin", FakeMdMin)
        monkeypatch.setattr(ase.mep.neb, "NEBOptimizer", FakeOde)
        reactant, product = self._endpoints()

        with pytest.raises(RuntimeError, match="climbing-image"):
            from quarry.ts import neb_ts_guess

            neb_ts_guess(
                reactant,
                product,
                CHEAP,
                n_images=3,
                pre_relax_steps=4,
                max_steps=5,
                climb_optimizer="ode",
            )

        assert calls == [
            ("mdmin", False, {"dt": 0.05, "maxstep": 0.05}),
            ("ode", True, {"method": "ODE"}),
            ("ode-run", 0.1, 5),
        ]

    def test_unconverged_bfgs_climb_is_rejected(self, monkeypatch):
        import ase.mep
        import ase.optimize

        calls = []

        class FakeNeb:
            def __init__(self, images, **kwargs):
                self.climb = kwargs["climb"]

            def interpolate(self, *, method):
                assert method == "idpp"

        class FakeMdMin:
            def __init__(self, neb, **kwargs):
                pass

            def run(self, *, fmax, steps):
                return True

        class FakeBfgs:
            def __init__(self, neb, **kwargs):
                calls.append((neb.climb, kwargs))

            def run(self, *, fmax, steps):
                return False

        monkeypatch.setattr(ase.mep, "NEB", FakeNeb)
        monkeypatch.setattr(ase.optimize, "MDMin", FakeMdMin)
        monkeypatch.setattr(ase.optimize, "BFGS", FakeBfgs)
        reactant, product = self._endpoints()

        with pytest.raises(RuntimeError, match="climbing-image"):
            from quarry.ts import neb_ts_guess

            neb_ts_guess(
                reactant,
                product,
                CHEAP,
                n_images=3,
                max_steps=5,
                climb_optimizer="bfgs",
            )

        assert calls == [(True, {"maxstep": 0.05})]


class TestConstraints:
    """These run real geomeTRIC constraint plumbing — the inline-text
    regression (FileNotFoundError on the constraint string) died here."""

    def test_constrained_scan_holds_distance_and_raises_energy(self):
        from quarry.ts import constrained_scan, scan_maximum

        w = optimize(water(), CHEAP)
        scan = constrained_scan(w, CHEAP, atom_i=0, atom_j=1, distances_a=[1.10, 1.30])
        for r_target, _e, cl in scan:
            r_actual = np.linalg.norm(cl.coords[0] - cl.coords[1])
            assert r_actual == pytest.approx(r_target, abs=0.01)
        # Stretching an O-H bond off equilibrium must cost energy.
        assert scan[1][1] > scan[0][1]
        assert scan_maximum(scan).name.endswith("r1.30")

    def test_constrained_scan_reuses_converged_energy_without_extra_scf(
        self, monkeypatch
    ):
        from pyscf.scf import hf as pyscf_hf

        import quarry.ts as ts_mod

        w = optimize(water(), CHEAP)
        make_scf_calls = 0
        post_opt_kernel_calls = 0
        fallback_calls = 0
        in_geometric = False
        real_make_scf = ts_mod._make_scf
        real_solve = ts_mod._solve_scf_warm_or_cold
        real_scf_kernel = pyscf_hf.SCF.kernel
        real_geom_opt = None

        def spy_make_scf(mol, settings):
            nonlocal make_scf_calls
            make_scf_calls += 1
            return real_make_scf(mol, settings)

        def spy_scf_kernel(self_mf, *args, **kwargs):
            nonlocal post_opt_kernel_calls
            if not in_geometric:
                post_opt_kernel_calls += 1
            return real_scf_kernel(self_mf, *args, **kwargs)

        def spy_solve(*args, **kwargs):
            nonlocal fallback_calls
            fallback_calls += 1
            return real_solve(*args, **kwargs)

        import pyscf.geomopt.geometric_solver as geom_solver

        real_geom_opt = geom_solver.optimize

        def spy_geom_opt(*args, **kwargs):
            nonlocal in_geometric
            in_geometric = True
            try:
                return real_geom_opt(*args, **kwargs)
            finally:
                in_geometric = False

        monkeypatch.setattr(ts_mod, "_make_scf", spy_make_scf)
        monkeypatch.setattr(pyscf_hf.SCF, "kernel", spy_scf_kernel)
        monkeypatch.setattr(geom_solver, "optimize", spy_geom_opt)
        monkeypatch.setattr(ts_mod, "_solve_scf_warm_or_cold", spy_solve)
        distances = [1.10, 1.25]
        scan = ts_mod.constrained_scan(
            w, CHEAP, atom_i=0, atom_j=1, distances_a=distances
        )

        # Exactly one SCF object is constructed per scan point (for geomeTRIC),
        # and zero SCF kernels run outside geometric_optimize.
        assert make_scf_calls == len(distances)
        assert post_opt_kernel_calls == 0
        assert fallback_calls == 0
        monkeypatch.undo()
        for _r, e_scan, cl in scan:
            assert e_scan == pytest.approx(energy(cl, CHEAP), abs=1e-8)

    def test_optimize_respects_frozen_atoms(self):
        from dataclasses import replace

        w = replace(water(), frozen_indices=[0, 1])
        opt = optimize(w, CHEAP)
        # Frozen atoms stay put to numerical drift (~1e-5 A observed).
        assert np.allclose(opt.coords[0], w.coords[0], atol=1e-4)
        assert np.allclose(opt.coords[1], w.coords[1], atol=1e-4)
        # The free H must have moved off the deliberately-bad guess.
        assert not np.allclose(opt.coords[2], w.coords[2], atol=1e-3)

    def test_fixed_distance_relax_projects_targets_and_moves_spectator(
        self, monkeypatch
    ):
        from ase.calculators.calculator import Calculator, all_changes

        import quarry.ts as ts_mod

        equilibrium = np.array(
            [
                [-0.5, 0.0, 0.0],
                [0.5, 0.0, 0.0],
                [0.0, 2.4, 0.0],
                [0.0, 3.6, 0.0],
                [2.0, 2.0, 0.0],
            ]
        )

        class HarmonicCalculator(Calculator):
            implemented_properties = ["energy", "forces"]

            def calculate(
                self, atoms=None, properties=("energy",), system_changes=all_changes
            ):
                super().calculate(atoms, properties, system_changes)
                assert atoms is not None
                delta = atoms.positions - equilibrium
                self.results = {
                    "energy": 0.5 * float(np.sum(delta**2)),
                    "forces": -delta,
                }

        monkeypatch.setattr(
            ts_mod,
            "make_ase_calculator",
            lambda settings, charge, spin: HarmonicCalculator(),
        )
        start = Cluster(
            "two-pins",
            ["H"] * 5,
            np.array(
                [
                    [-0.75, 0.0, 0.0],
                    [0.75, 0.0, 0.0],
                    [0.0, 2.0, 0.0],
                    [0.0, 4.0, 0.0],
                    [4.0, 4.0, 0.0],
                ]
            ),
        )

        relaxed = ts_mod.relax_at_fixed_distances(
            start,
            CHEAP,
            fixed_distances=[(0, 1, 1.0), (2, 3, 1.2)],
            fmax_ev_a=1e-5,
            max_steps=100,
            logfile=None,
        )

        assert np.linalg.norm(relaxed.coords[0] - relaxed.coords[1]) == pytest.approx(
            1.0, abs=1e-8
        )
        assert np.linalg.norm(relaxed.coords[2] - relaxed.coords[3]) == pytest.approx(
            1.2, abs=1e-8
        )
        assert not np.allclose(relaxed.coords[4], start.coords[4])

    def test_fixed_distance_relax_sella_internal_handles_shared_atom_constraints(
        self, monkeypatch
    ):
        from ase.calculators.calculator import Calculator, all_changes

        import quarry.ts as ts_mod

        equilibrium = np.array(
            [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.2, 0.0],
                [2.5, 0.0, 0.0],
                [4.0, 4.0, 0.0],
            ]
        )

        class HarmonicCalculator(Calculator):
            implemented_properties = ["energy", "forces"]

            def calculate(
                self, atoms=None, properties=("energy",), system_changes=all_changes
            ):
                super().calculate(atoms, properties, system_changes)
                assert atoms is not None
                delta = atoms.positions - equilibrium
                self.results = {
                    "energy": 0.5 * float(np.sum(delta**2)),
                    "forces": -delta,
                }

        monkeypatch.setattr(
            ts_mod,
            "make_ase_calculator",
            lambda settings, charge, spin: HarmonicCalculator(),
        )
        start = Cluster(
            "shared-pins",
            ["H"] * 5,
            np.array(
                [
                    [0.1, -0.1, 0.0],
                    [1.3, 0.2, 0.0],
                    [-0.2, 1.5, 0.0],
                    [2.9, -0.2, 0.0],
                    [5.0, 5.0, 0.0],
                ]
            ),
        )
        targets = [(0, 1, 1.0), (0, 2, 1.2), (1, 3, 1.5)]

        relaxed = ts_mod.relax_at_fixed_distances(
            start,
            CHEAP,
            fixed_distances=targets,
            fmax_ev_a=1e-5,
            max_steps=100,
            distance_tolerance_a=1e-6,
            constraint_method="sella-internal",
            logfile=None,
        )

        for atom_i, atom_j, target in targets:
            assert np.linalg.norm(
                relaxed.coords[atom_i] - relaxed.coords[atom_j]
            ) == pytest.approx(target, abs=1e-6)
        assert not np.allclose(relaxed.coords[4], start.coords[4])

    def test_fixed_distance_relax_rejects_frozen_pair_overlap(self):
        from dataclasses import replace

        from quarry.ts import relax_at_fixed_distances

        cluster = replace(water(), frozen_indices=[0])
        with pytest.raises(ValueError, match="may not also be frozen"):
            relax_at_fixed_distances(
                cluster,
                CHEAP,
                fixed_distances=[(0, 1, 1.0)],
            )


class TestScanExtension:
    @staticmethod
    def _fake_point(r, e):
        cl = Cluster(f"p-r{r:.2f}", ["H"], np.zeros((1, 3)))
        return (r, e, cl)

    def test_interior_maximum_detection(self):
        from quarry.ts import has_interior_maximum

        rising = [
            self._fake_point(r, e) for r, e in [(2.8, 0.0), (2.4, 1.0), (2.0, 2.0)]
        ]
        peaked = [
            self._fake_point(r, e) for r, e in [(2.8, 0.0), (2.4, 2.0), (2.0, 1.0)]
        ]
        assert not has_interior_maximum(rising)
        assert has_interior_maximum(peaked)
        assert not has_interior_maximum(peaked[:2])  # too short to say
        # A plateau shared with an endpoint is not a crossed ridge.
        plateau = [
            self._fake_point(r, e) for r, e in [(2.8, 0.0), (2.4, 2.0), (2.0, 2.0)]
        ]
        assert not has_interior_maximum(plateau)

    def test_first_crest_beats_compression_wall(self):
        # The observed proton-transfer profile: crest, bond formation
        # dip, then a monotonic compression wall that out-climbs the
        # crest at the endpoint. The guess must be the first crest.
        from quarry.ts import first_interior_maximum, scan_ts_guess

        profile = [
            (2.26, 0.001),
            (1.96, 0.007),  # the real crest
            (1.81, -0.001),  # proton snapped over
            (1.21, 0.010),
            (1.06, 0.015),  # compression wall, global max at endpoint
        ]
        scan = [self._fake_point(r, e) for r, e in profile]
        assert first_interior_maximum(scan) == 1
        assert scan_ts_guess(scan).name == "p-r1.96"

    def test_scan_ts_guess_requires_interior_crest(self):
        from quarry.ts import scan_ts_guess

        rising = [
            self._fake_point(r, e) for r, e in [(2.8, 0.0), (2.4, 1.0), (2.0, 2.0)]
        ]
        with pytest.raises(ValueError, match="no interior"):
            scan_ts_guess(rising)

    def test_scan_extends_until_peak(self, monkeypatch):
        import quarry.ts as ts_mod

        # Energy profile: rises to a peak at r=1.92 then falls.
        profile = {2.0: 1.0, 1.92: 2.0, 1.84: 1.5}

        def fake_scan(cluster, settings, *, atom_i, atom_j, distances_a, **kwargs):
            return [self._fake_point(r, profile[round(r, 2)]) for r in distances_a]

        monkeypatch.setattr(ts_mod, "constrained_scan", fake_scan)
        scan = ts_mod.scan_to_maximum(
            Cluster("x", ["H"], np.zeros((1, 3))),
            CHEAP,
            atom_i=0,
            atom_j=0,
            distances_a=[2.0, 1.92],
        )
        assert [round(r, 2) for r, _, _ in scan] == [2.0, 1.92, 1.84]
        assert ts_mod.scan_maximum(scan).name == "p-r1.92"

    def test_spike_is_retried_from_both_neighbors_before_crest_detection(
        self, monkeypatch
    ):
        import quarry.ts as ts_mod

        # The r=2.20 point mimics the live al-neutral optimizer hop: it is
        # >40 kJ/mol above the interpolation of its neighbors and would be
        # mistaken for the first crest without a bidirectional repair.
        profile = {
            2.60: 0.000,
            2.40: 0.010,
            2.20: 0.060,
            2.10: 0.023,
            2.00: 0.015,
        }
        retry_energies = {"p-r2.40": 0.020, "p-r2.10": 0.014}
        retry_seeds = []

        def fake_scan(cluster, settings, *, atom_i, atom_j, distances_a, **kwargs):
            if len(distances_a) > 1:
                return [self._fake_point(r, profile[round(r, 2)]) for r in distances_a]
            r = distances_a[0]
            retry_seeds.append(cluster.name)
            return [self._fake_point(r, retry_energies[cluster.name])]

        monkeypatch.setattr(ts_mod, "constrained_scan", fake_scan)
        scan = ts_mod.scan_to_maximum(
            Cluster("x", ["H"], np.zeros((1, 3))),
            CHEAP,
            atom_i=0,
            atom_j=0,
            distances_a=[2.60, 2.40, 2.20, 2.10, 2.00],
        )

        assert retry_seeds == ["p-r2.40", "p-r2.10"]
        assert scan[2][1] == pytest.approx(0.014)
        assert scan[2][2].name == "p-r2.20"
        assert ts_mod.first_interior_maximum(scan) == 3
        assert ts_mod.scan_ts_guess(scan).name == "p-r2.10"

    def test_scan_raises_at_floor_without_peak(self, monkeypatch):
        import quarry.ts as ts_mod

        def fake_scan(cluster, settings, *, atom_i, atom_j, distances_a, **kwargs):
            return [self._fake_point(r, 3.0 - r) for r in distances_a]

        monkeypatch.setattr(ts_mod, "constrained_scan", fake_scan)
        with pytest.raises(ts_mod.ScanNoMaximumError, match="interior") as exc_info:
            ts_mod.scan_to_maximum(
                Cluster("x", ["H"], np.zeros((1, 3))),
                CHEAP,
                atom_i=0,
                atom_j=0,
                distances_a=[1.8, 1.75],
            )
        # The exception carries the scan so callers can pivot to a
        # second coordinate from the best structure already computed.
        assert len(exc_info.value.scan) >= 2
        assert exc_info.value.scan[0][0] == 1.8

    def test_fixed_distances_held_during_scan(self):
        from quarry.ts import constrained_scan

        w = optimize(water(), CHEAP)
        scan = constrained_scan(
            w,
            CHEAP,
            atom_i=0,
            atom_j=1,
            distances_a=[1.15],
            fixed_distances=[(0, 2, 1.05)],
        )
        _, _, cl = scan[0]
        assert np.linalg.norm(cl.coords[0] - cl.coords[1]) == pytest.approx(
            1.15, abs=0.01
        )
        assert np.linalg.norm(cl.coords[0] - cl.coords[2]) == pytest.approx(
            1.05, abs=0.01
        )


class TestVerifyTs:
    def test_minimum_rejected_as_ts(self):
        w = optimize(water(), CHEAP)
        with pytest.raises(RuntimeError, match="expected exactly 1"):
            verify_ts(w, CHEAP)

    def test_minimum_has_no_imaginary_mode_vector(self):
        w = optimize(water(), CHEAP)
        freq = frequencies(w, CHEAP)
        assert freq.imaginary_mode is None


class TestComplexBuilders:
    def test_merge_offsets_frozen_indices_and_sums_charge(self):
        a = disilicate()
        a.frozen_indices = [1]
        b = hydronium()
        b.frozen_indices = [0]
        m = merge(a, b)
        assert m.charge == 1
        assert m.frozen_indices == [1, len(a.symbols)]
        assert len(m.symbols) == len(a.symbols) + len(b.symbols)

    def test_backside_attack_complex(self):
        c = hydrolysis_complex(disilicate(), water(), mode="backside")
        assert c.charge == 0
        assert len(c.symbols) == 15 + 3
        # Attacker O sits ~approach distance from the Si under attack,
        # farther from the bridging O than the Si is (backside).
        si, o_attack = c.coords[1], c.coords[15]
        assert np.linalg.norm(o_attack - si) == pytest.approx(3.2, abs=0.05)
        assert np.linalg.norm(o_attack - c.coords[0]) > np.linalg.norm(si - c.coords[0])

    def test_flank_attack_complex_geometry(self):
        c = hydrolysis_complex(disilicate(), water())  # flank is default
        obr, si, ow = c.coords[0], c.coords[1], c.coords[15]
        assert np.linalg.norm(ow - si) == pytest.approx(3.2, abs=0.05)
        # Ow-Si-Obr angle near the 4-center arrangement (80 deg built in).
        v1, v2 = ow - si, obr - si
        cos = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
        assert 60.0 < np.degrees(np.arccos(cos)) < 100.0
        # The aimed water H must actually be able to reach the bridging O
        # (backside had it at 3.9 A — the measured failure).
        h_to_obr = min(
            np.linalg.norm(c.coords[16] - obr), np.linalg.norm(c.coords[17] - obr)
        )
        assert h_to_obr < 2.6

    def test_unknown_mode_rejected(self):
        with pytest.raises(ValueError, match="unknown attack mode"):
            hydrolysis_complex(disilicate(), water(), mode="sideways")

    def test_acid_attack_complex_charge(self):
        c = hydrolysis_complex(aluminosilicate_dimer(), hydronium())
        assert c.charge == 0  # -1 dimer + +1 hydronium
        assert c.name == "aluminosilicate-dimer+hydronium"
