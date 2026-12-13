"""Tests for Extended-XYZ roles, two-speed tier runners, chemical diffs, and CLI."""

from __future__ import annotations

import builtins
import io
import json
import sys
import types
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from quarry import cli
from quarry.clusters import (
    Cluster,
    SiteFamily,
    aluminosilicate_dimer,
    disilicate,
    dump_xyz_frames,
    hydrolysis_complex,
    load_xyz_frames,
    merge,
    water,
)
from quarry.crystal import attack_complex, from_deck_cell
from quarry.inspect import (
    analyze_imaginary_modes,
    decompose_mode,
    detect_covalent_bonds,
    detect_hbonds,
    diff_clusters,
    format_cluster_diff,
    format_frequency_report,
    mode_oscillation_frames,
    proton_owners,
)
from quarry.pipeline import DftSettings, energy, frequencies, optimize
from quarry.tiers import (
    TierSpec,
    make_orbmol_ase_calculator,
    make_tier_calculator,
    parse_distance_constraint,
    resolve_distance_constraints,
    resolve_tier,
    tier_find_ts,
    tier_frequencies,
    tier_optimize,
    tier_scan,
    tier_single_point,
)
from quarry.ts import make_ase_calculator

CHEAP = DftSettings(xc="hf", basis="sto-3g")
KAOLINITE_DECK = (
    Path(__file__).resolve().parent.parent.parent / "petra/examples/kaolinite.toml"
)


@pytest.fixture(scope="module")
def opt_water_cheap() -> Cluster:
    w = water().with_roles({0: "Ow", 1: "Hw1", 2: "Hw2"})
    return optimize(w, CHEAP)


def _toy_saddle_tier(name: str = "toy-pes", shift_x: float = 0.0) -> TierSpec:
    """Fast analytical 4-atom PES (atoms 0..2 scaffold, atom 3 movable saddle)."""
    from ase.calculators.calculator import Calculator, all_changes

    class ToySaddleCalc(Calculator):
        implemented_properties = ["energy", "forces"]

        def calculate(
            self, atoms=None, properties=("energy",), system_changes=all_changes
        ) -> None:
            super().calculate(atoms, properties, system_changes)
            assert atoms is not None
            x, y, z = atoms.positions[3]
            xs = x - shift_x
            # First-order saddle at (shift_x, 0, 0): negative along x, positive y, z
            e = -2.0 * xs * xs + 3.5 * y * y + 4.0 * z * z + 0.25 * xs**4
            gx = -4.0 * xs + 1.0 * xs**3
            gy = 7.0 * y
            gz = 8.0 * z
            forces = np.zeros_like(atoms.positions, dtype=float)
            forces[3] = [-gx, -gy, -gz]
            self.results = {"energy": float(e), "forces": forces}

    return TierSpec.from_ase(name, lambda charge, spin, use_gpu: ToySaddleCalc())


def _toy_minimum_tier(name: str = "toy-min") -> TierSpec:
    """Fast analytical harmonic minimum around r(0, 1) = 1.0 A."""
    from ase.calculators.calculator import Calculator, all_changes

    class HarmonicDiatomicCalc(Calculator):
        implemented_properties = ["energy", "forces"]

        def calculate(
            self, atoms=None, properties=("energy",), system_changes=all_changes
        ) -> None:
            super().calculate(atoms, properties, system_changes)
            assert atoms is not None
            vec = atoms.positions[1] - atoms.positions[0]
            r = float(np.linalg.norm(vec))
            k = 12.0
            r0 = 1.00
            e = 0.5 * k * (r - r0) ** 2
            f_vec = k * (r - r0) * (vec / r)
            forces = np.zeros_like(atoms.positions, dtype=float)
            forces[0] = f_vec
            forces[1] = -f_vec
            self.results = {"energy": float(e), "forces": forces}

    return TierSpec.from_ase(name, lambda charge, spin, use_gpu: HarmonicDiatomicCalc())


class TestClusterRolesAndExtXyz:
    def test_role_validation_and_selectors(self):
        c = water().with_roles({0: "Ow", 1: "Hw1"})
        assert c.atom_index(0) == 0
        assert c.atom_index("1") == 1
        assert c.atom_index("Ow") == 0
        assert c.atom_indices(["Ow", 2]) == [0, 2]
        assert c.atom_label("Ow") == "O0(Ow)"
        assert c.atom_label(2) == "H2"

        with pytest.raises(TypeError, match="bool"):
            c.atom_index(True)
        with pytest.raises(IndexError):
            c.atom_index(-1)
        with pytest.raises(IndexError):
            c.atom_index("9")
        with pytest.raises(KeyError, match="available roles"):
            c.atom_index("Si_atk")
        with pytest.raises(ValueError, match="duplicate"):
            c.atom_indices(["Ow", 0])
        assert c.atom_indices(["Ow", 0], unique=False) == [0, 0]

        with pytest.raises(TypeError, match="integer"):
            Cluster("bad", ["O"], np.zeros((1, 3)), roles={True: "Ow"})  # type: ignore[dict-item]
        with pytest.raises(ValueError, match="out of range"):
            Cluster("bad", ["O"], np.zeros((1, 3)), roles={2: "Ow"})
        with pytest.raises(ValueError, match="invalid atom role"):
            Cluster("bad", ["O"], np.zeros((1, 3)), roles={0: "123"})
        with pytest.raises(ValueError, match="invalid atom role"):
            Cluster("bad", ["O"], np.zeros((1, 3)), roles={0: "-"})
        with pytest.raises(ValueError, match="duplicate atom role"):
            Cluster(
                "bad",
                ["O", "H"],
                np.zeros((2, 3)),
                roles={0: "dup", 1: "dup"},
            )

    def test_extxyz_roundtrip_and_ase_compatibility(self, tmp_path):
        from ase.io import read as ase_read

        c = Cluster(
            name='complex "alpha" \\ path',
            symbols=["Si", "O", "H"],
            coords=np.array([[0.0, 0.0, 0.0], [1.63, 0.0, 0.0], [2.10, 0.85, -0.10]]),
            charge=-1,
            spin=1,
            frozen_indices=[0],
            site_family=SiteFamily.SI_O_SI,
            note="line1\nline2",
            roles={0: "Si_atk", 1: "Obr"},
        )
        out = tmp_path / "sample.xyz"
        c.save(out, info={"energy_hartree": -365.125, "converged": True})

        loaded, extra = Cluster.from_extxyz_with_info(out.read_text(encoding="utf-8"))
        assert loaded.name == c.name
        assert loaded.symbols == c.symbols
        assert np.allclose(loaded.coords, c.coords, atol=1e-12)
        assert loaded.charge == -1
        assert loaded.spin == 1
        assert loaded.frozen_indices == [0]
        assert loaded.site_family is SiteFamily.SI_O_SI
        assert loaded.note == "line1\nline2"
        assert loaded.roles == {0: "Si_atk", 1: "Obr"}
        assert float(extra["energy_hartree"]) == pytest.approx(-365.125)
        assert extra["converged"] == "T"
        assert loaded.structural_hash() == c.structural_hash()

        # Verify direct Cluster.load and standard ASE extxyz reader compatibility
        reloaded = Cluster.load(out)
        assert reloaded.roles == c.roles
        ase_atoms = ase_read(
            io.StringIO(out.read_text(encoding="utf-8")), format="extxyz"
        )
        assert ase_atoms.get_chemical_symbols() == ["Si", "O", "H"]
        assert ase_atoms.arrays["frozen"].tolist() == [1, 0, 0]
        assert ase_atoms.arrays["role"].tolist() == ["Si_atk", "Obr", "-"]

    def test_plain_xyz_and_multiframe_handling(self, tmp_path):
        plain = "3\n\nO 0.0 0.0 0.0\nH 0.96 0.0 0.0\nH -0.24 0.93 0.0\n"
        plain_path = tmp_path / "water_plain.xyz"
        plain_path.write_text(plain, encoding="utf-8")
        loaded = Cluster.load(plain_path)
        assert loaded.name == "water_plain"
        assert loaded.charge == 0
        assert loaded.roles == {}

        multi_path = tmp_path / "traj.xyz"
        f0 = water().with_roles({0: "Ow"})
        f1 = replace(f0, coords=f0.coords + 0.05, name="water-shifted")
        dump_xyz_frames([(f0, {"step": 0}), (f1, {"step": 1})], multi_path)

        frames = load_xyz_frames(multi_path)
        assert len(frames) == 2
        assert frames[0][1]["step"] == "0"
        assert frames[1][0].name == "water-shifted"
        assert frames[1][0].roles == {0: "Ow"}

        with pytest.raises(ValueError, match="load_xyz_frames"):
            Cluster.load(multi_path)

    def test_structural_hash_invariance(self):
        a = water().with_roles({0: "Ow"})
        b = replace(a, name="renamed", note="extra note", roles={1: "H_tag"})
        neg_zero = replace(a, coords=np.where(a.coords == 0.0, -0.0, a.coords))
        assert a.structural_hash() == b.structural_hash()
        assert a.structural_hash() == neg_zero.structural_hash()

        charged = replace(a, charge=-1)
        frozen = replace(a, frozen_indices=[0])
        assert a.structural_hash() != charged.structural_hash()
        assert a.structural_hash() != frozen.structural_hash()

    def test_builders_and_crystal_assign_default_roles(self):
        hc = hydrolysis_complex(disilicate(), water())
        assert hc.atom_index("Obr") == 0
        assert hc.atom_index("Si_atk") == 1
        assert hc.atom_index("Si_2") == 2
        assert hc.atom_index("Ow") == len(disilicate().symbols)
        assert hc.atom_index("Hw1") == len(disilicate().symbols) + 1

        al_hc = hydrolysis_complex(aluminosilicate_dimer(), water())
        assert al_hc.atom_index("Al_2") == 2

        # Duplicate role collision during merge is disambiguated automatically
        doubled = merge(disilicate(), disilicate())
        assert doubled.atom_index("Obr") == 0
        assert doubled.atom_index("Obr_2") == len(disilicate().symbols)

        cc = from_deck_cell(KAOLINITE_DECK, "Oss", metal_shells=1)
        attacked_cl, ow_idx = attack_complex(cc, water())
        assert attacked_cl.atom_index("Obr") == cc.bridge_index
        assert attacked_cl.atom_index("Si_atk") == cc.attacked_index
        assert attacked_cl.atom_index("Ow") == ow_idx


class TestTiersAndRunners:
    def test_resolve_tier_presets_and_custom_strings(self):
        orb = resolve_tier("orbmol")
        assert orb.kind == "orbmol"
        assert orb.orbmol_model == "orb_v3_conservative_omol"

        surv = resolve_tier("survey", use_gpu=True)
        assert surv.kind == "dft"
        assert surv.dft is not None
        assert surv.dft.xc == "b3lyp"
        assert surv.dft.density_fit is True
        assert surv.dft.use_gpu is True

        custom = resolve_tier("pbe0/def2-svp/df/smd/d4", use_gpu=False)
        assert custom.dft is not None
        assert custom.dft.xc == "pbe0"
        assert custom.dft.basis == "def2-svp"
        assert custom.dft.density_fit is True
        assert custom.dft.solvent == "smd"
        assert custom.dft.dispersion == "d4"

        with pytest.raises(ValueError, match="unknown tier"):
            resolve_tier("nonexistent-tier")
        with pytest.raises(ValueError, match="unknown modifier"):
            resolve_tier("pbe/sto-3g/bogus")

    def test_orbmol_wrapper_lazy_import_and_spin_multiplicity(self, monkeypatch):
        with pytest.raises(ValueError, match="non-negative"):
            make_orbmol_ase_calculator(spin=-1)

        real_import = builtins.__import__

        def block_orb(name, *args, **kwargs):
            if name in {"orb_models", "quarry.surrogate"} or name.startswith(
                "orb_models."
            ):
                raise ImportError(f"blocked {name}")
            return real_import(name, *args, **kwargs)

        monkeypatch.setattr(builtins, "__import__", block_orb)
        with pytest.raises(ImportError, match="orb-models"):
            make_orbmol_ase_calculator()
        monkeypatch.setattr(builtins, "__import__", real_import)

        seen_info: list[dict[str, int]] = []

        class FakeOrbCalc:
            def __init__(self, model, atoms_adapter=None, device="cpu"):
                self.results = {}

            def calculate(self, atoms, properties, system_changes):
                seen_info.append(dict(atoms.info))
                self.results = {
                    "energy": -12.5,
                    "forces": np.zeros_like(atoms.positions),
                }

        fake_torch = types.ModuleType("torch")
        fake_torch.cuda = types.SimpleNamespace(is_available=lambda: False)
        fake_pre = types.ModuleType("orb_models.forcefield.pretrained")
        fake_pre.orb_v3_conservative_omol = (
            lambda device="cpu", precision="float64", compile=False: (
                "m",
                "adapter",
            )
        )
        fake_calc_mod = types.ModuleType("orb_models.forcefield.inference.calculator")
        fake_calc_mod.ORBCalculator = FakeOrbCalc
        fake_inf = types.ModuleType("orb_models.forcefield.inference")
        fake_inf.calculator = fake_calc_mod
        fake_ff = types.ModuleType("orb_models.forcefield")
        fake_ff.pretrained = fake_pre
        fake_ff.inference = fake_inf
        fake_root = types.ModuleType("orb_models")
        fake_root.forcefield = fake_ff

        monkeypatch.setitem(sys.modules, "torch", fake_torch)
        monkeypatch.setitem(sys.modules, "orb_models", fake_root)
        monkeypatch.setitem(sys.modules, "orb_models.forcefield", fake_ff)
        monkeypatch.setitem(sys.modules, "orb_models.forcefield.pretrained", fake_pre)
        monkeypatch.setitem(sys.modules, "orb_models.forcefield.inference", fake_inf)
        monkeypatch.setitem(
            sys.modules, "orb_models.forcefield.inference.calculator", fake_calc_mod
        )

        with pytest.raises(RuntimeError, match="cuda.is_available"):
            make_orbmol_ase_calculator(device="cuda")

        calc = make_tier_calculator("orbmol", charge=-1, spin=1, use_gpu=False)
        from ase import Atoms

        w = water()
        atoms = Atoms(symbols=w.symbols, positions=w.coords)
        atoms.calc = calc
        assert atoms.get_potential_energy() == pytest.approx(-12.5)
        assert seen_info == [{"charge": -1, "spin": 2}]

    def test_tier_single_point_masks_frozen_atom_forces(self):
        # Strained H2 where atom 0 is frozen and atom 1 is movable
        strained = Cluster(
            name="strained-h2",
            symbols=["H", "H"],
            coords=np.array([[0.0, 0.0, 0.0], [1.30, 0.0, 0.0]]),
            frozen_indices=[0],
        )
        sp_one_frozen = tier_single_point(strained, _toy_minimum_tier())
        assert sp_one_frozen.raw_fmax_ev_a > 1.0
        assert sp_one_frozen.movable_fmax_ev_a == pytest.approx(
            sp_one_frozen.raw_fmax_ev_a
        )
        all_frozen = replace(strained, frozen_indices=[0, 1])
        sp_all_frozen = tier_single_point(all_frozen, _toy_minimum_tier())
        assert sp_all_frozen.movable_fmax_ev_a == 0.0
        assert sp_all_frozen.raw_fmax_ev_a > 1.0

    def test_distance_constraints_and_ase_optimize_scan(self):
        diatomic = Cluster(
            name="h2-toy",
            symbols=["H", "H"],
            coords=np.array([[0.0, 0.0, 0.0], [1.35, 0.0, 0.0]]),
            roles={0: "Ha", 1: "Hb"},
        )
        assert parse_distance_constraint(diatomic, "Ha:Hb=1.10") == (0, 1, 1.1)
        with pytest.raises(ValueError, match="duplicate"):
            resolve_distance_constraints(diatomic, ["Ha:Hb=1.10", "0:1=1.20"])

        min_tier = _toy_minimum_tier()
        opt = tier_optimize(diatomic, min_tier, fmax_ev_a=1e-3)
        assert np.linalg.norm(opt.coords[1] - opt.coords[0]) == pytest.approx(
            1.00, abs=1e-3
        )

        pinned = tier_optimize(
            diatomic,
            min_tier,
            fixed_distances=["Ha:Hb=1.22"],
            fmax_ev_a=1e-3,
        )
        assert np.linalg.norm(pinned.coords[1] - pinned.coords[0]) == pytest.approx(
            1.22, abs=1e-3
        )

        scan = tier_scan(
            diatomic,
            min_tier,
            atom_i="Ha",
            atom_j="Hb",
            distances_a=[0.85, 1.00, 1.15],
            fmax_ev_a=1e-3,
        )
        assert len(scan.points) == 3
        assert scan.has_interior_crest is False
        assert scan.points[1][1] < scan.points[0][1]
        assert scan.points[1][1] < scan.points[2][1]

    def test_tier_find_ts_ase_seed_delta_and_minimum_rejection(self, monkeypatch):
        scaffold = np.array([[-2.0, 0.0, 0.0], [-2.0, 2.0, 0.0], [-2.0, 0.0, 2.0]])
        guess = Cluster(
            name="toy-guess",
            symbols=["O", "O", "O", "H"],
            coords=np.vstack([scaffold, [[0.18, 0.12, -0.08]]]),
            frozen_indices=[0, 1, 2],
            roles={3: "H_move"},
        )
        reactant = replace(guess, coords=np.vstack([scaffold, [[-0.6, 0.0, 0.0]]]))
        product = replace(guess, coords=np.vstack([scaffold, [[0.6, 0.0, 0.0]]]))

        seed_tier = _toy_saddle_tier("toy-seed", shift_x=0.06)
        target_tier = _toy_saddle_tier("toy-target", shift_x=0.0)

        ts, receipt = tier_find_ts(
            guess,
            target_tier,
            seed_tier=seed_tier,
            mode_endpoints=(reactant, product),
            fmax_ev_a=1e-3,
            max_steps=80,
        )
        assert np.allclose(ts.coords[:3], scaffold)
        assert np.linalg.norm(ts.coords[3]) < 1e-3
        assert receipt["physical_fmax_ev_a"] < 1e-3
        assert "seed_receipt" in receipt

        # Reject an already force-converged minimum on both ASE and DFT tiers
        diatomic_min = Cluster(
            name="min-h2",
            symbols=["H", "H"],
            coords=np.array([[0.0, 0.0, 0.0], [1.00, 0.0, 0.0]]),
        )
        with pytest.raises(RuntimeError, match="non-saddle"):
            tier_find_ts(diatomic_min, _toy_minimum_tier(), fmax_ev_a=0.05)

        # Verify delta_from delegation when quarry.surrogate is present
        fake_surrogate = types.ModuleType("quarry.surrogate")

        def fake_find_ts_delta(cl, dft_settings, **kwargs):
            return replace(cl, name="delta-converged"), {
                "method": "delta-sella-v1",
                "baseline": kwargs["baseline_name"],
                "physical_fmax_ev_a": 0.001,
                "final_energy_ev": -2040.0,
            }

        fake_surrogate.find_ts_delta = fake_find_ts_delta
        monkeypatch.setitem(sys.modules, "quarry.surrogate", fake_surrogate)
        ts_d, rec_d = tier_find_ts(
            water(), "cheap", delta_from=seed_tier, fmax_ev_a=0.02, max_steps=10
        )
        assert ts_d.name == "delta-converged"
        assert rec_d["baseline"] == "toy-seed"
        assert "final_energy_hartree" in rec_d

    def test_ase_finite_difference_frequencies_match_pyscf_analytic(
        self, opt_water_cheap
    ):
        cheap_ase = TierSpec.from_ase(
            "cheap-ase",
            lambda charge, spin, use_gpu: make_ase_calculator(CHEAP, charge, spin),
        )
        # Free molecule harmonic parity
        ref_free = frequencies(opt_water_cheap, CHEAP)
        fd_free = tier_frequencies(opt_water_cheap, cheap_ase, step_bohr=1e-3)
        assert fd_free.n_imaginary == ref_free.n_imaginary == 0
        assert fd_free.frequencies_cm == pytest.approx(ref_free.frequencies_cm, abs=0.5)

        # Frozen-shell PHVA parity
        frozen_w = replace(opt_water_cheap, frozen_indices=[0])
        ref_phva = frequencies(frozen_w, CHEAP)
        fd_phva = tier_frequencies(frozen_w, cheap_ase, step_bohr=1e-3)
        assert fd_phva.frequencies_cm[3:] == pytest.approx(
            ref_phva.frequencies_cm[3:], abs=0.5
        )


class TestChemicalDiffAndModeAnalysis:
    def test_diff_detects_bond_changes_proton_transfer_and_frozen_drift(self):
        # Two oxygens at x=0 and x=2.6, with a proton transferring from O0 to O1
        start = Cluster(
            name="donor-state",
            symbols=["O", "O", "H", "Si"],
            coords=np.array(
                [
                    [0.0, 0.0, 0.0],
                    [2.60, 0.0, 0.0],
                    [0.97, 0.0, 0.0],
                    [-1.63, 0.0, 0.0],
                ]
            ),
            frozen_indices=[3],
            roles={0: "Ow", 1: "Obr", 2: "H_rel", 3: "Si_shell"},
        )
        end = Cluster(
            name="acceptor-state",
            symbols=["O", "O", "H", "Si"],
            coords=np.array(
                [
                    [0.0, 0.0, 0.0],
                    [2.55, 0.0, 0.0],
                    [1.58, 0.0, 0.0],
                    [-1.63, 0.0, 0.0],
                ]
            ),
            frozen_indices=[3],
            roles=start.roles,
        )

        assert len(detect_covalent_bonds(start)) == 2
        assert len(detect_hbonds(start)) == 1
        owners_start = proton_owners(start)
        assert owners_start[2].owner_index == 0

        diff = diff_clusters(start, end)
        assert diff.frozen_sets_match is True
        assert diff.max_frozen_drift_a == pytest.approx(0.0)
        assert len(diff.proton_transfers) == 1
        pt = diff.proton_transfers[0]
        assert pt.old_owner == 0
        assert pt.new_owner == 1
        assert len(diff.formed_bonds) == 1
        assert len(diff.broken_bonds) == 1

        report = format_cluster_diff(diff)
        assert "Proton-owner changes:" in report
        assert "H2(H_rel): O0(Ow)" in report
        assert json.loads(json.dumps(diff.to_dict(), allow_nan=False))["n_atoms"] == 4

        with pytest.raises(ValueError, match="atom count mismatch"):
            diff_clusters(start, water())

    def test_mode_decomposition_and_oscillation_frames_respect_freezes(self):
        c = Cluster(
            name="ts-sample",
            symbols=["Si", "O", "O", "H"],
            coords=np.array(
                [
                    [0.0, 0.0, 0.0],
                    [-1.85, 0.0, 0.0],
                    [1.80, 0.0, 0.0],
                    [0.10, 1.10, 0.0],
                ]
            ),
            frozen_indices=[3],
            roles={0: "Si_atk", 1: "Obr", 2: "Ow"},
        )
        # Asymmetric concerted stretch: Ow approaches Si while Obr leaves Si
        mode = np.array(
            [
                [0.20, 0.0, 0.0],
                [-0.50, 0.0, 0.0],
                [-0.65, 0.0, 0.0],
                [0.40, 0.0, 0.0],  # on frozen atom 3
            ]
        )
        bd = decompose_mode(
            c,
            np.array(
                [
                    [0.20, 0.0, 0.0],
                    [-0.50, 0.0, 0.0],
                    [-0.65, 0.0, 0.0],
                    [0.0, 0.0, 0.0],
                ]
            ),
            wavenumber_cm=412.5,
            imaginary=True,
        )
        assert bd.imaginary is True
        assert bd.role_weight_fraction == pytest.approx(1.0)
        assert bd.top_atoms[0][1] == "O2(Ow)"
        pair_labels = {(s.label_i, s.label_j) for s in bd.top_stretches}
        assert ("Si0(Si_atk)", "O2(Ow)") in pair_labels
        assert ("Si0(Si_atk)", "O1(Obr)") in pair_labels

        frames = mode_oscillation_frames(
            c, mode, amplitude_a=0.30, n_frames=12, wavenumber_cm=412.5
        )
        assert len(frames) == 12
        # Frozen atom 3 never moves across any animation frame
        for frame_cluster, _ in frames:
            assert np.allclose(frame_cluster.coords[3], c.coords[3])
        max_disp = max(
            float(np.max(np.linalg.norm(fc.coords - c.coords, axis=1)))
            for fc, _ in frames
        )
        assert max_disp == pytest.approx(0.30, abs=1e-6)


class TestQuarryCliEndToEnd:
    def test_cli_build_tag_inspect_diff_sp_opt_scan_and_modes(
        self, tmp_path, monkeypatch, capsys
    ):
        lease_file = tmp_path / "lease.json"
        monkeypatch.setenv("GPU_LEASE_PATH", str(lease_file))

        # tiers --json
        assert cli.main(["tiers", "--json"]) == 0
        tiers_payload = json.loads(capsys.readouterr().out)
        assert "orbmol" in tiers_payload["tiers"]
        assert "survey" in tiers_payload["tiers"]

        # build crystallographic cluster from kaolinite deck via CLI
        crystal_path = tmp_path / "oss_crystal.xyz"
        assert (
            cli.main(
                [
                    "build",
                    "--deck",
                    str(KAOLINITE_DECK),
                    "--site",
                    "Oss",
                    "--shells",
                    "1",
                    "--attack",
                    "water",
                    "-o",
                    str(crystal_path),
                    "--json",
                ]
            )
            == 0
        )
        crystal_out = json.loads(capsys.readouterr().out)
        assert "Obr" in crystal_out["roles"].values()
        assert "Si_atk" in crystal_out["roles"].values()
        assert "Ow" in crystal_out["roles"].values()

        # build water -> tag roles -> opt -> scan -> diff -> modes
        w_path = tmp_path / "water.xyz"
        assert cli.main(["build", "water", "-o", str(w_path), "--json"]) == 0
        build_out = json.loads(capsys.readouterr().out)
        assert build_out["formula"] == "H2O"

        assert (
            cli.main(
                [
                    "tag",
                    str(w_path),
                    "0=Ow",
                    "1=Hw1",
                    "2=Hw2",
                    "--note",
                    "tagged water",
                    "--json",
                ]
            )
            == 0
        )
        tag_out = json.loads(capsys.readouterr().out)
        assert tag_out["roles"]["0"] == "Ow"

        assert cli.main(["inspect", str(w_path), "--json"]) == 0
        insp_out = json.loads(capsys.readouterr().out)
        assert insp_out["roles"]["Ow"]["index"] == 0

        # Single-point with --log teeing must keep stdout valid JSON
        log_file = tmp_path / "sp.log"
        assert (
            cli.main(
                [
                    "sp",
                    str(w_path),
                    "--tier",
                    "cheap",
                    "--log",
                    str(log_file),
                    "--json",
                ]
            )
            == 0
        )
        sp_out = json.loads(capsys.readouterr().out)
        assert sp_out["energy_hartree"] == pytest.approx(
            energy(water(), CHEAP), abs=1e-7
        )
        assert log_file.is_file()

        opt_path = tmp_path / "water_opt.xyz"
        assert (
            cli.main(
                [
                    "opt",
                    str(w_path),
                    "-o",
                    str(opt_path),
                    "--tier",
                    "cheap",
                    "--json",
                ]
            )
            == 0
        )
        opt_out = json.loads(capsys.readouterr().out)
        assert opt_out["movable_fmax_ev_a"] < 0.05

        scan_path = tmp_path / "scan.xyz"
        crest_path = tmp_path / "crest.xyz"
        assert (
            cli.main(
                [
                    "scan",
                    str(opt_path),
                    "Ow",
                    "Hw1",
                    "--distances",
                    "1.00,1.15",
                    "-o",
                    str(scan_path),
                    "--crest-out",
                    str(crest_path),
                    "--tier",
                    "cheap",
                    "--json",
                ]
            )
            == 0
        )
        scan_out = json.loads(capsys.readouterr().out)
        assert scan_out["label_i"] == "O0(Ow)"
        assert scan_out["label_j"] == "H1(Hw1)"
        assert len(load_xyz_frames(scan_path)) == 2
        assert crest_path.is_file()

        assert cli.main(["diff", str(opt_path), str(crest_path), "--json"]) == 0
        diff_out = json.loads(capsys.readouterr().out)
        assert diff_out["top_distance_changes"][0]["delta_a"] > 0.05

        assert cli.main(["modes", str(opt_path), "--tier", "cheap", "--json"]) == 0
        modes_out = json.loads(capsys.readouterr().out)
        assert modes_out["n_imaginary"] == 0
        assert len(modes_out["real_cm"]) == 3

    def test_cli_ts_verify_and_mode_animation_on_hcn(self, tmp_path, capsys):
        hcn_guess = Cluster(
            name="hcn-guess",
            symbols=["C", "N", "H"],
            coords=np.array([[0.0, 0.0, 0.0], [1.20, 0.0, 0.0], [0.45, 1.15, 0.0]]),
            roles={0: "C_c", 1: "N_c", 2: "H_mig"},
        )
        guess_path = tmp_path / "hcn_guess.xyz"
        ts_path = tmp_path / "hcn_ts.xyz"
        anim_path = tmp_path / "hcn_mode0.xyz"
        hcn_guess.save(guess_path)

        assert (
            cli.main(
                [
                    "ts",
                    str(guess_path),
                    "-o",
                    str(ts_path),
                    "--tier",
                    "cheap",
                    "--verify",
                    "--json",
                ]
            )
            == 0
        )
        ts_out = json.loads(capsys.readouterr().out)
        assert ts_out["verified"] is True
        assert len(ts_out["imaginary_modes"]) == 1
        assert ts_out["imaginary_modes"][0]["wavenumber_cm"] > 500.0

        assert (
            cli.main(
                [
                    "modes",
                    str(ts_path),
                    "--tier",
                    "cheap",
                    "--anim-out",
                    str(anim_path),
                    "--frames",
                    "9",
                ]
            )
            == 0
        )
        text_report = capsys.readouterr().out
        assert "1 imaginary" in text_report
        assert anim_path.is_file()
        assert len(load_xyz_frames(anim_path)) == 9

        # Also exercise analyze_imaginary_modes / format_frequency_report directly
        ts_loaded = Cluster.load(ts_path)
        freq = frequencies(ts_loaded, CHEAP)
        assert len(analyze_imaginary_modes(ts_loaded, freq)) == 1
        assert "Imaginary modes:" in format_frequency_report(ts_loaded, freq)
