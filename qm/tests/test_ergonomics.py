"""Tests for Extended-XYZ roles, two-speed tier runners, chemical diffs, and CLI."""

from __future__ import annotations

import builtins
import importlib.util
import io
import json
import os
import sys
import types
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from quarry import cli
from quarry.clusters import (
    Cluster,
    SiteFamily,
    aluminosilicate_dimer,
    bridge_side_hydronium_endpoints,
    concerted_acid_relay_endpoints,
    disilicate,
    dump_xyz_frames,
    hydrolysis_complex,
    load_xyz_frames,
    merge,
    protonated_bridge_complex,
    sanitize_terminal_text,
    separated_acid_relay_endpoints,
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

        # Acid / microsolvated / relay builders preserve source dimer roles
        tagged_dimer = disilicate().with_roles({3: "O_term"})
        pb = protonated_bridge_complex(tagged_dimer, n_water=3)
        assert pb.atom_index("Obr") == 0
        assert pb.atom_index("Si_atk") == 1
        assert pb.atom_index("O_term") == 3
        assert pb.atom_index("Ow") == len(tagged_dimer.symbols)

        c_rel = concerted_acid_relay_endpoints(
            tagged_dimer, n_water=3, family="bridge-donor-chain"
        )
        for ep in (c_rel.reactant, c_rel.product):
            assert ep.atom_index("Obr") == 0
            assert ep.atom_index("Si_atk") == 1
            assert ep.atom_index("O_term") == 3
            assert ep.atom_index("Ow") == c_rel.ow_index

        s_rel = separated_acid_relay_endpoints(tagged_dimer)
        for ep in (s_rel.reactant, s_rel.product):
            assert ep.atom_index("Obr") == 0
            assert ep.atom_index("Si_atk") == 1
            assert ep.atom_index("O_term") == 3
            assert ep.atom_index("Ow") == s_rel.ow_index

        b_rel = bridge_side_hydronium_endpoints(tagged_dimer)
        for ep in (b_rel.reactant, b_rel.product):
            assert ep.atom_index("Obr") == 0
            assert ep.atom_index("Si_atk") == 1
            assert ep.atom_index("O_term") == 3
            assert ep.atom_index("Ow") == b_rel.ow_index

    def test_atomic_save_rejects_symlinks_and_handles_concurrency(self, tmp_path):
        canary = tmp_path / "canary.txt"
        canary.write_text("UNTOUCHED", encoding="utf-8")

        target = tmp_path / "out.xyz"
        # Plant predictable PID-style and destination symlinks pointing to canary
        planted_pid_tmp = tmp_path / f".out.xyz.{os.getpid()}.tmp"
        planted_pid_tmp.symlink_to(canary)
        target.symlink_to(canary)

        w = water().with_roles({0: "Ow"})
        w.save(target)
        assert canary.read_text(encoding="utf-8") == "UNTOUCHED"
        assert not target.is_symlink()
        assert Cluster.load(target).roles == {0: "Ow"}

        frames_target = tmp_path / "frames.xyz"
        frames_target.symlink_to(canary)
        dump_xyz_frames([w, replace(w, name="w2")], frames_target)
        assert canary.read_text(encoding="utf-8") == "UNTOUCHED"
        assert not frames_target.is_symlink()
        assert len(load_xyz_frames(frames_target)) == 2

        # Concurrent writers to the same destination never collide or corrupt
        shared_dest = tmp_path / "concurrent.xyz"

        def _writer(idx: int) -> str:
            cl = replace(water(), name=f"worker-{idx}").with_roles({0: f"O_{idx}"})
            cl.save(shared_dest)
            return f"worker-{idx}"

        with ThreadPoolExecutor(max_workers=8) as pool:
            names = set(pool.map(_writer, range(16)))
        final_cluster = Cluster.load(shared_dest)
        assert final_cluster.name in names
        assert not list(tmp_path.glob(".concurrent.xyz.*.tmp"))

    def test_terminal_control_character_rejection_and_sanitization(
        self, tmp_path, capsys
    ):
        malicious_plain = (
            "3\nspoof\x1b[31mRED\nO 0.0 0.0 0.0\nH 0.96 0.0 0.0\nH -0.24 0.93 0.0\n"
        )
        with pytest.raises(ValueError, match="control characters"):
            Cluster.from_extxyz(malicious_plain)

        malicious_ext = (
            '3\nProperties=species:S:1:pos:R:3 name="bad\\nname"\n'
            "O 0.0 0.0 0.0\nH 0.96 0.0 0.0\nH -0.24 0.93 0.0\n"
        )
        with pytest.raises(ValueError, match="control characters"):
            Cluster.from_extxyz(malicious_ext)

        assert sanitize_terminal_text("ok\x1b[2J\r\n") == "ok\\x1b[2J\\x0d\\x0a"
        in_mem_a = replace(water(), name="a\x1b[31m")
        in_mem_b = replace(water(), name="b\x07bell")
        diff_txt = format_cluster_diff(diff_clusters(in_mem_a, in_mem_b))
        assert "\x1b" not in diff_txt
        assert "\x07" not in diff_txt
        assert "\\x1b[31m" in diff_txt
        assert "\\x07bell" in diff_txt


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
        from ase.calculators.calculator import Calculator, all_changes

        class AsymmetricForceCalc(Calculator):
            implemented_properties = ["energy", "forces"]

            def calculate(
                self, atoms=None, properties=("energy",), system_changes=all_changes
            ) -> None:
                super().calculate(atoms, properties, system_changes)
                forces = np.array(
                    [
                        [10.0, 0.0, 0.0],  # frozen atom 0 has much larger force
                        [0.0, 1.5, 0.0],  # movable atom 1
                        [0.0, 0.0, 0.5],  # movable atom 2
                    ],
                    dtype=float,
                )
                self.results = {"energy": -3.25, "forces": forces}

        asym_tier = TierSpec.from_ase(
            "asym-forces", lambda charge, spin, use_gpu: AsymmetricForceCalc()
        )
        triatomic = Cluster(
            name="asym-tri",
            symbols=["O", "H", "H"],
            coords=np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
            frozen_indices=[0],
        )
        sp_mixed = tier_single_point(triatomic, asym_tier)
        assert sp_mixed.raw_fmax_ev_a == pytest.approx(10.0)
        assert sp_mixed.movable_fmax_ev_a == pytest.approx(1.5)
        assert sp_mixed.movable_frms_ev_a == pytest.approx(np.sqrt(1.25))

        all_frozen = replace(triatomic, frozen_indices=[0, 1, 2])
        sp_all_frozen = tier_single_point(all_frozen, asym_tier)
        assert sp_all_frozen.movable_fmax_ev_a == 0.0
        assert sp_all_frozen.raw_fmax_ev_a == pytest.approx(10.0)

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

    def test_tier_find_ts_ase_seed_delta_and_minimum_rejection(
        self, monkeypatch, opt_water_cheap
    ):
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

        # Reject an already force-converged minimum AND a non-stationary guess
        # that relaxes onto a minimum (on both ASE and DFT tiers)
        diatomic_min = Cluster(
            name="min-h2",
            symbols=["H", "H"],
            coords=np.array([[0.0, 0.0, 0.0], [1.00, 0.0, 0.0]]),
        )
        with pytest.raises(RuntimeError, match="non-saddle"):
            tier_find_ts(diatomic_min, _toy_minimum_tier(), fmax_ev_a=0.05)

        # When a non-stationary DFT starting guess converges to a force-converged
        # minimum, tier_find_ts must probe final projected curvature and reject it.
        from quarry import tiers as tiers_mod

        orig_find_ts = tiers_mod.find_ts
        monkeypatch.setattr(
            tiers_mod, "find_ts", lambda cl, settings, **kw: opt_water_cheap
        )
        assert tier_single_point(water(), "cheap").movable_fmax_ev_a > 0.20
        with pytest.raises(RuntimeError, match="non-saddle"):
            tier_find_ts(water(), "cheap", fmax_ev_a=0.05, max_steps=20)
        monkeypatch.setattr(tiers_mod, "find_ts", orig_find_ts)

        # Reject active-subspace TS searches when omitted movable spectators stay > fmax
        from ase.calculators.calculator import Calculator, all_changes

        class SpectatorSaddleCalc(Calculator):
            implemented_properties = ["energy", "forces"]

            def calculate(
                self, atoms=None, properties=("energy",), system_changes=all_changes
            ) -> None:
                super().calculate(atoms, properties, system_changes)
                assert atoms is not None
                x, y, z = atoms.positions[3]
                e = -2.0 * x * x + 3.5 * y * y + 4.0 * z * z
                forces = np.zeros_like(atoms.positions, dtype=float)
                forces[2] = [0.45, 0.0, 0.0]  # unrelaxed movable spectator atom 2
                forces[3] = [4.0 * x, -7.0 * y, -8.0 * z]
                self.results = {"energy": float(e), "forces": forces}

        spec_tier = TierSpec.from_ase(
            "spectator-pes", lambda charge, spin, use_gpu: SpectatorSaddleCalc()
        )
        unrelaxed_guess = Cluster(
            name="spectator-guess",
            symbols=["O", "O", "H", "H"],
            coords=np.vstack([scaffold[:2], [[0.0, 1.0, 0.0]], [[0.10, 0.05, 0.0]]]),
            frozen_indices=[0, 1],
            roles={2: "H_spec", 3: "H_act"},
        )
        with pytest.raises(RuntimeError, match="spectator forces"):
            tier_find_ts(
                unrelaxed_guess,
                spec_tier,
                active=["H_act"],
                internal=False,
                fmax_ev_a=0.02,
                max_steps=40,
            )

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
            lambda charge, spin, use_gpu: make_ase_calculator(
                CHEAP, charge, spin, warm_start=False
            ),
        )
        # Free molecule harmonic parity
        ref_free = frequencies(opt_water_cheap, CHEAP)
        fd_free = tier_frequencies(opt_water_cheap, cheap_ase, step_bohr=1e-3)
        assert fd_free.n_imaginary == ref_free.n_imaginary == 0
        assert fd_free.frequencies_cm == pytest.approx(ref_free.frequencies_cm, abs=0.5)

        # Frozen-shell PHVA parity (compare full non-empty arrays, not an empty slice)
        frozen_w = replace(opt_water_cheap, frozen_indices=[1, 2])
        ref_phva = frequencies(frozen_w, CHEAP)
        fd_phva = tier_frequencies(frozen_w, cheap_ase, step_bohr=1e-3)
        assert ref_phva.frequencies_cm.size == 3
        assert fd_phva.frequencies_cm.size == 3
        assert fd_phva.n_imaginary == ref_phva.n_imaginary
        assert fd_phva.frequencies_cm == pytest.approx(ref_phva.frequencies_cm, abs=0.5)

    def test_dft_tier_optimize_and_scan_forward_fmax_and_check_dispersion(
        self, monkeypatch
    ):
        from pyscf.geomopt import geometric_solver

        from quarry import tiers as tiers_mod

        seen_gmax: list[float] = []
        orig_kernel = geometric_solver.kernel

        def spy_kernel(method, *args, **kwargs):
            if "convergence_gmax" in kwargs:
                seen_gmax.append(float(kwargs["convergence_gmax"]))
            return orig_kernel(method, *args, **kwargs)

        monkeypatch.setattr(geometric_solver, "kernel", spy_kernel)

        h2_stretched = Cluster(
            name="h2-dft",
            symbols=["H", "H"],
            coords=np.array([[0.0, 0.0, 0.0], [0.90, 0.0, 0.0]]),
            roles={0: "Ha", 1: "Hb"},
        )
        tight_fmax = 1e-3
        opt_h2 = tier_optimize(h2_stretched, "cheap", fmax_ev_a=tight_fmax)
        sp_opt = tier_single_point(opt_h2, "cheap")
        assert sp_opt.movable_fmax_ev_a < tight_fmax
        assert len(seen_gmax) >= 1
        assert seen_gmax[0] == pytest.approx(
            tight_fmax * (0.529177210903 / 27.211386245988)
        )

        seen_gmax.clear()
        scan_res = tier_scan(
            water().with_roles({0: "Ow", 1: "Hw1", 2: "Hw2"}),
            "cheap",
            atom_i="Ow",
            atom_j="Hw1",
            distances_a=[0.98, 1.05],
            fmax_ev_a=5e-3,
        )
        assert len(scan_res.points) == 2
        assert len(seen_gmax) == 2
        assert seen_gmax[0] == pytest.approx(5e-3 * (0.529177210903 / 27.211386245988))

        # Dispersion dependency is present on Linux and fails clearly if missing
        if sys.platform == "linux":
            assert importlib.util.find_spec("pyscf.dispersion") is not None
        orig_find_spec = importlib.util.find_spec
        monkeypatch.setattr(
            importlib.util,
            "find_spec",
            lambda name, *a, **kw: (
                None if name == "pyscf.dispersion" else orig_find_spec(name, *a, **kw)
            ),
        )
        with pytest.raises(ImportError, match="pyscf-dispersion"):
            tiers_mod._ensure_dft_dependencies(resolve_tier("fast-dft").dft)  # type: ignore[arg-type]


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
        diff_payload = json.loads(json.dumps(diff.to_dict(), allow_nan=False))
        assert diff_payload["n_atoms"] == 4
        assert "formed_hbonds" in diff_payload
        assert "broken_hbonds" in diff_payload

        # Breaking O0-H2...O1 by pulling O1 away populates broken_hbonds in JSON
        far_acceptor = replace(
            start,
            coords=np.array(
                [
                    [0.0, 0.0, 0.0],
                    [4.50, 0.0, 0.0],
                    [0.97, 0.0, 0.0],
                    [-1.63, 0.0, 0.0],
                ]
            ),
            name="far-acceptor",
        )
        hb_diff = diff_clusters(start, far_acceptor).to_dict()
        assert len(hb_diff["broken_hbonds"]) == 1
        assert hb_diff["broken_hbonds"][0]["donor_index"] == 0
        assert hb_diff["broken_hbonds"][0]["acceptor_index"] == 1
        hb_formed_diff = diff_clusters(far_acceptor, start).to_dict()
        assert len(hb_formed_diff["formed_hbonds"]) == 1

        # Nonzero frozen-shell drift is accurately measured
        drifted_coords = end.coords.copy()
        drifted_coords[3, 0] -= 0.125
        drifted_end = replace(end, coords=drifted_coords)
        drifted_diff = diff_clusters(start, drifted_end)
        assert drifted_diff.max_frozen_drift_a == pytest.approx(0.125)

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
        # Frame 0 is at phase=0 (undisplaced); frames 3 (+1) and 9 (-1) move oppositely
        assert np.allclose(frames[0][0].coords, c.coords, atol=1e-12)
        pos_delta = frames[3][0].coords - c.coords
        neg_delta = frames[9][0].coords - c.coords
        assert np.allclose(pos_delta, -neg_delta, atol=1e-12)
        assert float(np.linalg.norm(pos_delta)) > 0.25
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

        # build water --json without -o emits valid JSON carrying extxyz
        assert cli.main(["build", "water", "--json"]) == 0
        stdout_build = json.loads(capsys.readouterr().out)
        assert stdout_build["path"] is None
        assert stdout_build["formula"] == "H2O"
        assert Cluster.from_extxyz(stdout_build["extxyz"]).formula == "H2O"

        # build water -> tag roles -> opt -> scan -> diff -> modes
        w_path = tmp_path / "water.xyz"
        assert cli.main(["build", "water", "-o", str(w_path), "--json"]) == 0
        build_out = json.loads(capsys.readouterr().out)
        assert build_out["formula"] == "H2O"

        # Seed extra Extended-XYZ metadata and verify concurrent quarry tag preserves
        # both independent updates AND the pre-existing header metadata
        Cluster.load(w_path).save(
            w_path, info={"tier": "survey", "energy_hartree": -76.42, "converged": True}
        )

        def _tag_first() -> int:
            return cli.main(
                ["tag", str(w_path), "0=Ow", "--note", "tagged water", "--json"]
            )

        def _tag_second() -> int:
            return cli.main(["tag", str(w_path), "1=Hw1", "2=Hw2", "--json"])

        with ThreadPoolExecutor(max_workers=2) as pool:
            f1 = pool.submit(_tag_first)
            f2 = pool.submit(_tag_second)
            assert f1.result() == 0
            assert f2.result() == 0
        capsys.readouterr()  # drain concurrent JSON outputs
        tagged_cluster, preserved = Cluster.load_with_info(w_path)
        assert tagged_cluster.roles == {0: "Ow", 1: "Hw1", 2: "Hw2"}
        assert tagged_cluster.note == "tagged water"
        assert preserved["tier"] == "survey"
        assert float(preserved["energy_hartree"]) == pytest.approx(-76.42)
        assert preserved["converged"] is True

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
        log_contents = log_file.read_text(encoding="utf-8")
        assert '"energy_hartree"' in log_contents
        assert '"tier": "cheap"' in log_contents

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
        anim_frames = load_xyz_frames(anim_path)
        assert len(anim_frames) == 9

        # Also exercise analyze_imaginary_modes / format_frequency_report directly
        ts_loaded = Cluster.load(ts_path)
        assert np.allclose(anim_frames[0][0].coords, ts_loaded.coords, atol=1e-10)
        anim_disps = [
            float(np.max(np.linalg.norm(fc.coords - ts_loaded.coords, axis=1)))
            for fc, _ in anim_frames
        ]
        expected_peak = 0.35 * float(np.sin(2.0 * np.pi * 2 / 9))
        assert max(anim_disps) == pytest.approx(expected_peak, abs=1e-5)
        assert len({round(d, 6) for d in anim_disps}) >= 4
        freq = frequencies(ts_loaded, CHEAP)
        assert len(analyze_imaginary_modes(ts_loaded, freq)) == 1
        assert "Imaginary modes:" in format_frequency_report(ts_loaded, freq)

    def test_cli_scan_rejects_identical_outputs_and_rolls_back_partial_writes(
        self, tmp_path, monkeypatch
    ):
        w_path = tmp_path / "w.xyz"
        water().with_roles({0: "Ow", 1: "Hw1", 2: "Hw2"}).save(w_path)
        same_out = tmp_path / "same.xyz"
        alias_link = tmp_path / "alias_dir"
        alias_link.symlink_to(tmp_path)

        with pytest.raises(ValueError, match="same file path"):
            cli.main(
                [
                    "scan",
                    str(w_path),
                    "Ow",
                    "Hw1",
                    "--distances",
                    "0.96,1.05",
                    "-o",
                    str(same_out),
                    "--crest-out",
                    str(alias_link / "same.xyz"),
                    "--tier",
                    "cheap",
                ]
            )

        # Simulate mid-commit failure on the second file (--crest-out) and verify
        # that a pre-existing --output file is rolled back cleanly.
        scan_out = tmp_path / "scan_series.xyz"
        crest_out = tmp_path / "crest_only.xyz"
        scan_out.write_text("PRIOR_SCAN_CONTENT", encoding="utf-8")

        real_replace = os.replace
        replace_calls = 0

        def flaky_replace(src, dst):
            nonlocal replace_calls
            if Path(dst) == crest_out and not str(src).endswith(".bak.tmp"):
                raise OSError("simulated disk failure on crest commit")
            replace_calls += 1
            return real_replace(src, dst)

        monkeypatch.setattr(os, "replace", flaky_replace)
        with pytest.raises(OSError, match="simulated disk failure"):
            cli.main(
                [
                    "scan",
                    str(w_path),
                    "Ow",
                    "Hw1",
                    "--distances",
                    "0.96,1.05",
                    "-o",
                    str(scan_out),
                    "--crest-out",
                    str(crest_out),
                    "--tier",
                    "cheap",
                ]
            )
        assert replace_calls >= 1
        assert scan_out.read_text(encoding="utf-8") == "PRIOR_SCAN_CONTENT"
        assert not crest_out.exists()

    def test_cli_gpu_runtime_cutensor_preload_torch_cap_and_lease_cleanup(
        self, tmp_path, monkeypatch, capsys
    ):
        # 1. preload_cutensor required vs optional failure and success
        def fail_cdll(path, mode=0):
            raise OSError("missing libcutensor.so.2")

        monkeypatch.setattr(cli.ctypes, "CDLL", fail_cdll)
        assert cli.preload_cutensor(required=False) is False
        with pytest.raises(RuntimeError, match="cuTENSOR"):
            cli.preload_cutensor(required=True)

        loaded_libs: list[str] = []
        monkeypatch.setattr(
            cli.ctypes,
            "CDLL",
            lambda path, mode=0: loaded_libs.append(str(path)) or object(),
        )
        assert cli.preload_cutensor(required=True) is True
        assert any("libcutensor.so.2" in p for p in loaded_libs)

        # 2. Lease release when DFT cuTENSOR/CuPy setup fails
        events: list[str] = []

        class FakeLease:
            def release(self) -> None:
                events.append("released")

        monkeypatch.setattr(
            cli,
            "acquire_gpu",
            lambda owner, mem_gb, ttl: (
                events.append(f"acquired:{owner}:{mem_gb}") or FakeLease()
            ),
        )
        monkeypatch.setattr(cli.ctypes, "CDLL", fail_cdll)
        with (
            pytest.raises(RuntimeError, match="cuTENSOR"),
            cli._gpu_runtime_context(
                enabled=True,
                owner="test-dft",
                gpu_mem_gb=8.0,
                backend_kinds={"dft"},
            ),
        ):
            events.append("body")
        assert events == ["acquired:test-dft:8.0", "released"]

        # 3. Successful DFT GPU context applies cuTENSOR + CuPy limit and releases lease
        events.clear()
        monkeypatch.setattr(cli.ctypes, "CDLL", lambda path, mode=0: object())
        monkeypatch.setattr(
            cli,
            "apply_cupy_memory_limit",
            lambda gb: events.append(f"cupy_limit:{gb}"),
        )
        with cli._gpu_runtime_context(
            enabled=True,
            owner="test-dft-ok",
            gpu_mem_gb=6.0,
            backend_kinds={"dft"},
        ):
            events.append("dft_body")
        assert events == [
            "acquired:test-dft-ok:6.0",
            "cupy_limit:6.0",
            "dft_body",
            "released",
        ]

        # 4. Torch-only OrbMol --gpu run WITHOUT CuPy or cuTENSOR enforces Torch cap
        events.clear()
        monkeypatch.setattr(cli.ctypes, "CDLL", fail_cdll)
        orig_find_spec = importlib.util.find_spec
        monkeypatch.setattr(
            importlib.util,
            "find_spec",
            lambda name, *a, **kw: (
                None if name == "cupy" else orig_find_spec(name, *a, **kw)
            ),
        )

        def fail_if_cupy_called(gb):
            raise RuntimeError("CuPy is not installed")

        monkeypatch.setattr(cli, "apply_cupy_memory_limit", fail_if_cupy_called)

        torch_fractions: list[tuple[float, int]] = []
        fake_torch = types.ModuleType("torch")
        fake_torch.cuda = types.SimpleNamespace(
            is_available=lambda: True,
            current_device=lambda: 0,
            get_device_properties=lambda idx: types.SimpleNamespace(
                total_memory=16 * (1024**3)
            ),
            set_per_process_memory_fraction=lambda frac, device=0: (
                torch_fractions.append((frac, device))
            ),
        )
        monkeypatch.setitem(sys.modules, "torch", fake_torch)

        from quarry import tiers as tiers_mod

        monkeypatch.setattr(
            tiers_mod,
            "make_orbmol_ase_calculator",
            lambda **kw: make_tier_calculator(_toy_minimum_tier()),
        )
        h2_path = tmp_path / "h2_gpu.xyz"
        Cluster(
            "h2-gpu",
            ["H", "H"],
            np.array([[0.0, 0.0, 0.0], [1.05, 0.0, 0.0]]),
        ).save(h2_path)

        assert (
            cli.main(
                [
                    "sp",
                    str(h2_path),
                    "--tier",
                    "orbmol",
                    "--gpu",
                    "--gpu-mem-gb",
                    "4.0",
                    "--json",
                ]
            )
            == 0
        )
        gpu_sp_out = json.loads(capsys.readouterr().out)
        assert gpu_sp_out["tier"] == "orbmol"
        assert torch_fractions == [(pytest.approx(0.25), 0)]
        assert events == ["acquired:quarry-sp:4.0", "released"]
