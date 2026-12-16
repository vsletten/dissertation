"""Named electronic-structure / MLIP tier presets and uniform stage runners.

Enables a two-speed workflow for ad-hoc mechanism exploration:
prototype scans, constrained relaxations, saddle searches, and harmonic mode
checks in seconds on a fast conservative potential (e.g. ``orbmol`` or
``cheap``), then promote the exact same call or CLI command to ``fast-dft``,
``survey`` (B3LYP/def2-SVP/DF), or ``prod`` (wB97M-V/def2-TZVPD/SMD/DF) — with
optional ``seed_tier`` pre-convergence or fail-closed ``Delta-Sella``
acceleration when ``quarry.surrogate`` is installed.
"""

from __future__ import annotations

import importlib.util
import math
from collections.abc import Callable, Iterable
from dataclasses import dataclass, replace
from pathlib import Path
from types import MethodType
from typing import Any

import numpy as np

from quarry.clusters import Cluster
from quarry.pipeline import (
    BOHR_TO_ANGSTROM,
    HARTREE_TO_KJ,
    DftSettings,
    FrequencyResult,
    _analyze_hessian,
    _make_scf,
    build_mol,
    constraints_file,
    energy,
    frequencies,
    frequencies_finite_difference,
)
from quarry.ts import (
    HARTREE_TO_EV,
    find_ts,
    has_interior_maximum,
    make_ase_calculator,
    reaction_path_vector,
    relax_at_fixed_distances,
    saddle_search_frozen_indices,
)

AseCalculatorFactory = Callable[[int, int, bool], Any]


@dataclass(frozen=True)
class TierSpec:
    """Resolved execution tier: either PySCF ``DftSettings`` or an ASE potential."""

    name: str
    kind: str  # "dft" | "orbmol" | "ase"
    description: str = ""
    dft: DftSettings | None = None
    orbmol_model: str | None = None
    ase_factory: AseCalculatorFactory | None = None

    def __post_init__(self) -> None:
        if self.kind == "dft" and self.dft is None:
            raise ValueError("DFT TierSpec requires DftSettings")
        if self.kind == "orbmol" and not self.orbmol_model:
            raise ValueError("OrbMol TierSpec requires orbmol_model")
        if self.kind == "ase" and self.ase_factory is None:
            raise ValueError("ASE TierSpec requires ase_factory")
        if self.kind not in {"dft", "orbmol", "ase"}:
            raise ValueError(f"unsupported TierSpec kind '{self.kind}'")

    @classmethod
    def from_ase(
        cls,
        name: str,
        factory: AseCalculatorFactory,
        *,
        description: str = "Custom ASE calculator tier",
    ) -> TierSpec:
        """Wrap an arbitrary ``(charge, spin, use_gpu) -> Calculator`` callable."""
        return cls(
            name=name,
            kind="ase",
            description=description,
            ase_factory=factory,
        )


BUILTIN_TIERS: dict[str, TierSpec] = {
    "orbmol": TierSpec(
        name="orbmol",
        kind="orbmol",
        orbmol_model="orb_v3_conservative_omol",
        description="OrbMol v3 conservative OMol25 MLIP (Apache-2.0)",
    ),
    "orbmol-v2": TierSpec(
        name="orbmol-v2",
        kind="orbmol",
        orbmol_model="orbmol_v2",
        description="OrbMol v2 conservative long-range electrostatic MLIP",
    ),
    "cheap": TierSpec(
        name="cheap",
        kind="dft",
        dft=DftSettings(xc="hf", basis="sto-3g", density_fit=False),
        description="HF/STO-3G rapid CPU smoke and unit-test tier",
    ),
    "fast-dft": TierSpec(
        name="fast-dft",
        kind="dft",
        dft=DftSettings(
            xc="r2scan",
            basis="def2-mtzvpp",
            composite="r2scan-3c",
            density_fit=True,
        ),
        description="r2SCAN-3c composite DFT (D4 + gCP + RI)",
    ),
    "survey": TierSpec(
        name="survey",
        kind="dft",
        dft=DftSettings(xc="b3lyp", basis="def2-svp", density_fit=True),
        description="B3LYP/def2-SVP/DF validated Phase-1/2 survey tier",
    ),
    "prod": TierSpec(
        name="prod",
        kind="dft",
        dft=DftSettings(
            xc="wb97m-v",
            basis="def2-tzvpd",
            solvent="smd",
            density_fit=True,
        ),
        description="wB97M-V/def2-TZVPD/SMD/DF production energetics tier",
    ),
}


def resolve_tier(
    tier: str | TierSpec | DftSettings, *, use_gpu: bool = False
) -> TierSpec:
    """Resolve a preset name, ``xc/basis[/df][/smd|/pcm]`` spec, or ``DftSettings``."""
    if isinstance(tier, TierSpec):
        if tier.kind == "dft" and tier.dft is not None:
            return replace(tier, dft=replace(tier.dft, use_gpu=bool(use_gpu)))
        return tier
    if isinstance(tier, DftSettings):
        settings = replace(tier, use_gpu=bool(use_gpu))
        label = settings.composite or f"{settings.xc}/{settings.basis}"
        return TierSpec(
            name=label,
            kind="dft",
            dft=settings,
            description=f"Custom DftSettings ({label})",
        )
    if not isinstance(tier, str) or not tier.strip():
        raise ValueError("tier must be a non-empty preset name or 'xc/basis' string")

    key = tier.strip().lower()
    if key in BUILTIN_TIERS:
        preset = BUILTIN_TIERS[key]
        if preset.kind == "dft" and preset.dft is not None:
            return replace(preset, dft=replace(preset.dft, use_gpu=bool(use_gpu)))
        return preset

    if "/" in tier:
        tokens = [part.strip() for part in tier.split("/") if part.strip()]
        if len(tokens) < 2:
            raise ValueError(
                f"custom DFT tier '{tier}' must specify at least 'xc/basis'"
            )
        xc, basis = tokens[0], tokens[1]
        density_fit = False
        solvent: str | None = None
        dispersion: str | None = None
        for mod in tokens[2:]:
            low = mod.lower()
            if low == "df":
                density_fit = True
            elif low in {"smd", "pcm"}:
                solvent = low
            elif low in {"d3bj", "d4"}:
                dispersion = low
            else:
                raise ValueError(
                    f"unknown modifier '{mod}' in tier '{tier}' "
                    "(expected df, smd, pcm, d3bj, or d4)"
                )
        return TierSpec(
            name=tier.strip(),
            kind="dft",
            dft=DftSettings(
                xc=xc,
                basis=basis,
                density_fit=density_fit,
                solvent=solvent,
                dispersion=dispersion,
                use_gpu=bool(use_gpu),
            ),
            description=f"Custom DFT ({tier.strip()})",
        )

    known = ", ".join(sorted(BUILTIN_TIERS))
    raise ValueError(
        f"unknown tier '{tier}' (built-in presets: {known}; "
        "or pass 'xc/basis[/df][/smd]')"
    )


def make_orbmol_ase_calculator(
    *,
    charge: int = 0,
    spin: int = 0,
    model: str = "orb_v3_conservative_omol",
    device: str | None = None,
    precision: str = "float64",
    compile: bool = False,
) -> Any:
    """Construct an ASE calculator for conservative OMol25 OrbMol models.

    Delegates to ``quarry.surrogate.make_orbmol_calculator`` when present, and
    otherwise lazy-imports ``orb_models`` directly so ``--tier orbmol`` works
    standalone while staying Torch-free in base/CI environments.
    """
    if spin < 0:
        raise ValueError(f"spin (2S) must be non-negative, got {spin}")

    try:
        from quarry.surrogate import make_orbmol_calculator as _surrogate_orbmol
    except ImportError:
        _surrogate_orbmol = None

    if _surrogate_orbmol is not None:
        if device == "cuda":
            try:
                import torch
            except ImportError as exc:
                raise ImportError(
                    "OrbMol requires the optional 'orb-models' + 'torch' packages. "
                    "Install with: uv pip install 'orb-models>=0.5'"
                ) from exc
            if not torch.cuda.is_available():
                raise RuntimeError(
                    "GPU requested for OrbMol, but torch.cuda.is_available() is False"
                )
        return _surrogate_orbmol(
            charge=charge,
            spin=spin,
            model=model,
            device=device,
            precision=precision,
            compile=compile,
        )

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
            "OrbMol requires the optional 'orb-models' + 'torch' packages. "
            "Install with: uv pip install 'orb-models>=0.5'"
        ) from exc

    if device == "cuda" and not torch.cuda.is_available():
        raise RuntimeError(
            "GPU requested for OrbMol, but torch.cuda.is_available() is False"
        )
    resolved_device = device or ("cuda" if torch.cuda.is_available() else "cpu")
    loader = getattr(pretrained, model, None)
    if loader is None:
        raise ValueError(f"unknown orb_models pretrained model '{model}'")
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
    multiplicity = int(spin) + 1

    class QuarryOrbMolCalculator(Calculator):
        implemented_properties = ["energy", "forces"]

        def __init__(self) -> None:
            super().__init__()
            self.eval_calls = 0
            self.model_name = model
            self.device = resolved_device

        def calculate(
            self, atoms=None, properties=("energy",), system_changes=all_changes
        ) -> None:
            super().calculate(atoms, properties, system_changes)
            if atoms is None:
                raise ValueError("OrbMol calculator requires an ASE Atoms object")
            work = atoms.copy()
            work.info["charge"] = int(charge)
            work.info["spin"] = multiplicity
            work.pbc = False
            inner.calculate(work, ("energy", "forces"), all_changes)
            e_val = float(np.asarray(inner.results["energy"]).reshape(-1)[0])
            f_val = np.asarray(inner.results["forces"], dtype=float).copy()
            if not (np.isfinite(e_val) and np.all(np.isfinite(f_val))):
                raise RuntimeError("OrbMol returned non-finite energy or forces")
            self.eval_calls += 1
            self.results = {"energy": e_val, "forces": f_val}

    return QuarryOrbMolCalculator()


def _ensure_dft_dependencies(settings: DftSettings) -> None:
    """Verify optional dispersion runtime packages required by CPU DFT presets."""
    if (
        not settings.use_gpu
        and (settings.composite == "r2scan-3c" or settings.dispersion is not None)
        and importlib.util.find_spec("pyscf.dispersion") is None
    ):
        raise ImportError(
            "CPU dispersion / r2SCAN-3c ('fast-dft') requires 'pyscf-dispersion'. "
            "Install with: uv pip install 'pyscf-dispersion>=1.2'"
        )


def make_tier_calculator(
    tier: str | TierSpec | DftSettings,
    *,
    charge: int = 0,
    spin: int = 0,
    use_gpu: bool = False,
) -> Any:
    """Build an ASE ``Calculator`` for any resolved tier."""
    spec = resolve_tier(tier, use_gpu=use_gpu)
    if spec.kind == "dft":
        if spec.dft is None:
            raise RuntimeError("DFT TierSpec is missing DftSettings")
        _ensure_dft_dependencies(spec.dft)
        return make_ase_calculator(spec.dft, charge, spin)
    if spec.kind == "orbmol":
        if not spec.orbmol_model:
            raise RuntimeError("OrbMol TierSpec is missing orbmol_model")
        device = "cuda" if use_gpu else "cpu"
        return make_orbmol_ase_calculator(
            charge=charge,
            spin=spin,
            model=spec.orbmol_model,
            device=device,
        )
    if spec.ase_factory is None:
        raise RuntimeError("ASE TierSpec is missing ase_factory")
    return spec.ase_factory(charge, spin, use_gpu)


def parse_distance_constraint(
    cluster: Cluster,
    spec: str | tuple[int | str, int | str, float],
) -> tuple[int, int, float]:
    """Resolve ``'Si_atk:Ow=1.70'`` or ``(sel_i, sel_j, target_a)`` to indices."""
    if isinstance(spec, str):
        if "=" not in spec:
            raise ValueError(
                f"invalid distance constraint '{spec}': expected 'ATOM_I:ATOM_J=DIST_A'"
            )
        pair_part, dist_part = spec.split("=", 1)
        sep = ":" if ":" in pair_part else ("," if "," in pair_part else None)
        if sep is None:
            raise ValueError(
                f"invalid atom pair '{pair_part}' in '{spec}': "
                "use 'ATOM_I:ATOM_J=DIST_A'"
            )
        raw_i, raw_j = pair_part.split(sep, 1)
        sel_i: int | str = raw_i.strip()
        sel_j: int | str = raw_j.strip()
        target_a = float(dist_part.strip())
    else:
        sel_i, sel_j, raw_target = spec
        target_a = float(raw_target)

    idx_i = cluster.atom_index(sel_i)
    idx_j = cluster.atom_index(sel_j)
    if idx_i == idx_j:
        raise ValueError("distance constraint requires two distinct atoms")
    if not np.isfinite(target_a) or target_a <= 0.0:
        raise ValueError(f"distance target must be finite and positive, got {target_a}")
    return idx_i, idx_j, target_a


def resolve_distance_constraints(
    cluster: Cluster,
    constraints: Iterable[str | tuple[int | str, int | str, float]],
) -> list[tuple[int, int, float]]:
    """Resolve and deduplicate a sequence of fixed-distance specs."""
    resolved: list[tuple[int, int, float]] = []
    seen_pairs: set[tuple[int, int]] = set()
    frozen = set(cluster.frozen_indices)
    for item in constraints:
        i, j, target = parse_distance_constraint(cluster, item)
        key = (i, j) if i < j else (j, i)
        if key in seen_pairs:
            raise ValueError(
                f"duplicate distance constraint on pair ({cluster.atom_label(i)}, "
                f"{cluster.atom_label(j)})"
            )
        if i in frozen or j in frozen:
            raise ValueError(
                f"a fixed-distance atom may not also be frozen "
                f"({cluster.atom_label(i)}, {cluster.atom_label(j)})"
            )
        seen_pairs.add(key)
        resolved.append((i, j, target))
    return resolved


def _movable_force_stats(
    forces_ev_a: np.ndarray, frozen_indices: list[int]
) -> tuple[float, float, float]:
    """Return ``(movable_fmax, movable_frms, raw_fmax)`` in eV/A."""
    arr = np.asarray(forces_ev_a, dtype=float)
    raw_norms = np.linalg.norm(arr, axis=1)
    raw_fmax = float(np.max(raw_norms)) if raw_norms.size else 0.0
    frozen = set(frozen_indices)
    movable = [i for i in range(len(arr)) if i not in frozen]
    if not movable:
        return 0.0, 0.0, raw_fmax
    mov_norms = raw_norms[np.asarray(movable, dtype=int)]
    mov_fmax = float(np.max(mov_norms))
    mov_frms = float(np.sqrt(np.mean(mov_norms**2)))
    return mov_fmax, mov_frms, raw_fmax


@dataclass(frozen=True)
class SinglePointSummary:
    """Energy and force diagnostics for one cluster evaluation."""

    tier_name: str
    energy_hartree: float
    energy_ev: float
    forces_ev_a: np.ndarray
    movable_fmax_ev_a: float
    movable_frms_ev_a: float
    raw_fmax_ev_a: float


def tier_single_point(
    cluster: Cluster,
    tier: str | TierSpec | DftSettings,
    *,
    use_gpu: bool = False,
) -> SinglePointSummary:
    """Evaluate single-point energy and forces on any tier."""
    from ase import Atoms
    from ase.calculators.calculator import all_changes

    spec = resolve_tier(tier, use_gpu=use_gpu)
    calc = make_tier_calculator(
        spec, charge=cluster.charge, spin=cluster.spin, use_gpu=use_gpu
    )
    atoms = Atoms(symbols=cluster.symbols, positions=cluster.coords.copy())
    calc.calculate(atoms, ("energy", "forces"), all_changes)
    e_ev = float(calc.results["energy"])
    forces = np.asarray(calc.results["forces"], dtype=float).copy()
    if not (np.isfinite(e_ev) and np.all(np.isfinite(forces))):
        raise RuntimeError(f"tier '{spec.name}' returned non-finite energy or forces")
    mov_fmax, mov_frms, raw_fmax = _movable_force_stats(forces, cluster.frozen_indices)
    return SinglePointSummary(
        tier_name=spec.name,
        energy_hartree=e_ev / HARTREE_TO_EV,
        energy_ev=e_ev,
        forces_ev_a=forces,
        movable_fmax_ev_a=mov_fmax,
        movable_frms_ev_a=mov_frms,
        raw_fmax_ev_a=raw_fmax,
    )


def _ase_sella_minimize(
    cluster: Cluster,
    calc: Any,
    *,
    fixed_distances: list[tuple[int, int, float]],
    fmax_ev_a: float,
    max_steps: int,
    distance_tolerance_a: float,
    suffix: str,
) -> tuple[Cluster, float]:
    """Fail-closed ``Sella(order=0)`` minimization over an ASE calculator."""
    from ase import Atoms
    from ase.constraints import FixAtoms
    from sella import Sella
    from sella.internal import Constraints

    atoms = Atoms(symbols=cluster.symbols, positions=cluster.coords.copy())
    atoms.calc = calc

    if fixed_distances:
        if cluster.frozen_indices:
            atoms.set_constraint(FixAtoms(indices=cluster.frozen_indices))
        sella_constraints = Constraints(atoms)
        for i, j, target in fixed_distances:
            sella_constraints.fix_bond((i, j), target=target)
        dyn = Sella(
            atoms,
            order=0,
            internal=False,
            constraints=sella_constraints,
            constraints_tol=distance_tolerance_a,
            logfile="/dev/null",
        )
        if hasattr(dyn, "gradient_converged") and hasattr(dyn, "converged"):

            def gradient_converged(method: Any, gradient: np.ndarray) -> bool:
                return bool(method.converged())

            dyn.gradient_converged = MethodType(gradient_converged, dyn)
    else:
        if cluster.frozen_indices:
            atoms.set_constraint(FixAtoms(indices=cluster.frozen_indices))
        use_internal = not bool(cluster.frozen_indices)
        sella_kwargs: dict[str, Any] = {
            "order": 0,
            "internal": use_internal,
            "logfile": "/dev/null",
        }
        if not use_internal and cluster.frozen_indices:
            sella_kwargs["proj_rot"] = False
            sella_kwargs["proj_trans"] = False
        dyn = Sella(atoms, **sella_kwargs)

    converged = dyn.run(fmax=fmax_ev_a, steps=max_steps)
    if not converged:
        raise RuntimeError(
            f"optimization on {cluster.name} did not converge within {max_steps} steps"
        )

    if fixed_distances:
        projected = np.asarray(dyn.pes.get_projected_forces(), dtype=float)
        proj_fmax = float(np.linalg.norm(projected, axis=1).max())
        actual = np.asarray([atoms.get_distance(i, j) for i, j, _ in fixed_distances])
        targets = np.asarray([t for _, _, t in fixed_distances])
        residual = float(np.max(np.abs(actual - targets)))
        if residual > distance_tolerance_a:
            raise RuntimeError(
                f"constrained optimization violated target distance by "
                f"{residual:.3e} A (limit {distance_tolerance_a:.3e} A)"
            )
        if proj_fmax >= fmax_ev_a:
            raise RuntimeError(
                f"constrained optimization reported convergence with projected "
                f"fmax {proj_fmax:.6f} eV/A >= {fmax_ev_a:.6f} eV/A"
            )
    else:
        forces = np.asarray(atoms.get_forces(apply_constraint=False), dtype=float)
        mov_fmax, _, _ = _movable_force_stats(forces, cluster.frozen_indices)
        if mov_fmax >= fmax_ev_a:
            raise RuntimeError(
                f"optimization reported convergence with movable fmax "
                f"{mov_fmax:.6f} eV/A >= {fmax_ev_a:.6f} eV/A"
            )

    e_hartree = float(atoms.get_potential_energy()) / HARTREE_TO_EV
    return (
        replace(
            cluster, coords=atoms.positions.copy(), name=f"{cluster.name}-{suffix}"
        ),
        e_hartree,
    )


def _dft_geometric_conv_kwargs(fmax_ev_a: float) -> dict[str, float]:
    """Map an ``eV/A`` max-atom-force threshold onto geomeTRIC ``Eh/Bohr`` criteria."""
    gmax_eh_bohr = float(fmax_ev_a) * (BOHR_TO_ANGSTROM / HARTREE_TO_EV)
    scale = gmax_eh_bohr / 4.5e-4
    conv: dict[str, float] = {
        "convergence_gmax": gmax_eh_bohr,
        "convergence_grms": gmax_eh_bohr,
    }
    if scale > 1.0:
        conv["convergence_dmax"] = 1.8e-3 * scale
        conv["convergence_drms"] = 1.2e-3 * scale
        conv["convergence_energy"] = 1.0e-6 * (scale**2)
    return conv


def _dft_optimize(
    cluster: Cluster,
    settings: DftSettings,
    *,
    fmax_ev_a: float,
    max_steps: int,
) -> Cluster:
    """Unconstrained or frozen-shell PySCF optimization honoring ``fmax_ev_a``."""
    from pyscf.geomopt.geometric_solver import kernel as geometric_kernel

    _ensure_dft_dependencies(settings)
    mf = _make_scf(build_mol(cluster, settings), settings)
    evaluated_steps: list[tuple[np.ndarray, np.ndarray]] = []

    def _record_step(envs: dict[str, Any]) -> None:
        scanner = envs.get("g_scanner")
        if scanner is not None and not getattr(scanner, "converged", True):
            return
        step_coords = envs.get("coords")
        step_grad = envs.get("gradients")
        if step_coords is not None and step_grad is not None:
            evaluated_steps.append(
                (
                    np.asarray(step_coords, dtype=float).copy(),
                    np.asarray(step_grad, dtype=float).copy(),
                )
            )

    conv_kwargs = _dft_geometric_conv_kwargs(fmax_ev_a)
    if cluster.frozen_indices:
        atoms = ",".join(str(i + 1) for i in sorted(cluster.frozen_indices))
        constraint = f"$freeze\nxyz {atoms}\n"
        with constraints_file(constraint) as path:
            converged, mol_opt = geometric_kernel(
                mf,
                assert_convergence=True,
                maxsteps=max_steps,
                constraints=path,
                callback=_record_step,
                **conv_kwargs,
            )
    else:
        converged, mol_opt = geometric_kernel(
            mf,
            assert_convergence=True,
            maxsteps=max_steps,
            callback=_record_step,
            **conv_kwargs,
        )

    if not converged:
        raise RuntimeError(
            f"geometry optimization did not converge within {max_steps} steps"
        )

    final_bohr = np.asarray(mol_opt.atom_coords(), dtype=float)
    optimized = replace(
        cluster,
        symbols=[mol_opt.atom_symbol(i) for i in range(mol_opt.natm)],
        coords=final_bohr * BOHR_TO_ANGSTROM,
    )

    matched_grad: np.ndarray | None = None
    for step_bohr, step_grad in reversed(evaluated_steps):
        if step_bohr.shape == final_bohr.shape and np.allclose(
            step_bohr, final_bohr, atol=1e-12, rtol=0.0
        ):
            matched_grad = step_grad
            break

    if matched_grad is not None:
        forces_ev_a = -matched_grad * (HARTREE_TO_EV / BOHR_TO_ANGSTROM)
        mov_fmax, _, _ = _movable_force_stats(forces_ev_a, optimized.frozen_indices)
    else:
        mov_fmax = tier_single_point(optimized, settings).movable_fmax_ev_a

    if mov_fmax >= fmax_ev_a:
        remaining = max(1, max_steps - len(evaluated_steps))
        calc = make_ase_calculator(settings, optimized.charge, optimized.spin)
        polished, _ = _ase_sella_minimize(
            optimized,
            calc,
            fixed_distances=[],
            fmax_ev_a=fmax_ev_a,
            max_steps=remaining,
            distance_tolerance_a=1e-3,
            suffix="opt",
        )
        return replace(polished, name=optimized.name)

    return optimized


def _dft_constrained_scan(
    cluster: Cluster,
    settings: DftSettings,
    *,
    atom_i: int,
    atom_j: int,
    distances_a: list[float],
    fixed_distances: list[tuple[int, int, float]],
    fmax_ev_a: float,
    max_steps: int,
) -> list[tuple[float, float, Cluster]]:
    """Relaxed 1D distance scan on a PySCF DFT tier honoring ``fmax_ev_a``."""
    from pyscf.geomopt.geometric_solver import kernel as geometric_kernel

    _ensure_dft_dependencies(settings)
    conv_kwargs = _dft_geometric_conv_kwargs(fmax_ev_a)
    results: list[tuple[float, float, Cluster]] = []
    current = cluster

    for r in distances_a:
        constraint = f"$set\ndistance {atom_i + 1} {atom_j + 1} {r:.8f}\n"
        for fi, fj, fr in fixed_distances:
            constraint += f"distance {fi + 1} {fj + 1} {fr:.8f}\n"
        if current.frozen_indices:
            frozen = ",".join(str(k + 1) for k in sorted(current.frozen_indices))
            constraint += f"$freeze\nxyz {frozen}\n"

        mf = _make_scf(build_mol(current, settings), settings)
        evaluated_steps: list[tuple[np.ndarray, float]] = []

        def _record_step(
            envs: dict[str, Any],
            steps: list[tuple[np.ndarray, float]] = evaluated_steps,
        ) -> None:
            scanner = envs.get("g_scanner")
            if scanner is not None and not getattr(scanner, "converged", True):
                return
            step_coords = envs.get("coords")
            step_energy = envs.get("energy")
            if step_coords is not None and step_energy is not None:
                steps.append(
                    (np.asarray(step_coords, dtype=float).copy(), float(step_energy))
                )

        with constraints_file(constraint) as path:
            converged, mol_opt = geometric_kernel(
                mf,
                assert_convergence=True,
                maxsteps=max_steps,
                constraints=path,
                callback=_record_step,
                **conv_kwargs,
            )
        if not converged:
            raise RuntimeError(
                f"constrained scan at r={r:.4f} A did not converge within "
                f"{max_steps} steps"
            )

        final_bohr = np.asarray(mol_opt.atom_coords(), dtype=float)
        coords = final_bohr * BOHR_TO_ANGSTROM
        current = replace(current, coords=coords, name=f"{cluster.name}-r{r:.2f}")

        reused_energy: float | None = None
        for step_bohr, step_e in reversed(evaluated_steps):
            if step_bohr.shape == final_bohr.shape and np.allclose(
                step_bohr, final_bohr, atol=1e-12, rtol=0.0
            ):
                reused_energy = step_e
                break
        e_val = (
            reused_energy if reused_energy is not None else energy(current, settings)
        )
        results.append((r, float(e_val), current))

    return results


def tier_optimize(
    cluster: Cluster,
    tier: str | TierSpec | DftSettings,
    *,
    use_gpu: bool = False,
    fixed_distances: Iterable[str | tuple[int | str, int | str, float]] = (),
    fmax_ev_a: float = 0.05,
    max_steps: int = 150,
    distance_tolerance_a: float = 1e-3,
) -> Cluster:
    """Relax geometry to a minimum (with optional role/index distance constraints)."""
    if not np.isfinite(fmax_ev_a) or fmax_ev_a <= 0.0:
        raise ValueError("fmax_ev_a must be finite and positive")
    if max_steps <= 0:
        raise ValueError("max_steps must be positive")

    spec = resolve_tier(tier, use_gpu=use_gpu)
    resolved_fixed = resolve_distance_constraints(cluster, fixed_distances)

    if spec.kind == "dft":
        if spec.dft is None:
            raise RuntimeError("DFT TierSpec is missing DftSettings")
        _ensure_dft_dependencies(spec.dft)
        if not resolved_fixed:
            return _dft_optimize(
                cluster,
                spec.dft,
                fmax_ev_a=fmax_ev_a,
                max_steps=max_steps,
            )
        return relax_at_fixed_distances(
            cluster,
            spec.dft,
            fixed_distances=resolved_fixed,
            fmax_ev_a=fmax_ev_a,
            max_steps=max_steps,
            distance_tolerance_a=distance_tolerance_a,
            constraint_method="sella-internal",
            logfile=None,
        )

    calc = make_tier_calculator(
        spec, charge=cluster.charge, spin=cluster.spin, use_gpu=use_gpu
    )
    relaxed, _ = _ase_sella_minimize(
        cluster,
        calc,
        fixed_distances=resolved_fixed,
        fmax_ev_a=fmax_ev_a,
        max_steps=max_steps,
        distance_tolerance_a=distance_tolerance_a,
        suffix="opt",
    )
    return relaxed


@dataclass(frozen=True)
class ScanSummary:
    """Completed 1D relaxed distance scan and crest diagnostics."""

    tier_name: str
    atom_i: int
    atom_j: int
    label_i: str
    label_j: str
    points: list[tuple[float, float, Cluster]]
    relative_kj_mol: list[float]
    peak_index: int
    has_interior_crest: bool

    @property
    def crest(self) -> Cluster:
        return self.points[self.peak_index][2]

    @property
    def crest_distance_a(self) -> float:
        return self.points[self.peak_index][0]

    @property
    def crest_barrier_kj_mol(self) -> float:
        return self.relative_kj_mol[self.peak_index]


def tier_scan(
    cluster: Cluster,
    tier: str | TierSpec | DftSettings,
    *,
    atom_i: int | str,
    atom_j: int | str,
    distances_a: Iterable[float],
    fixed_distances: Iterable[str | tuple[int | str, int | str, float]] = (),
    use_gpu: bool = False,
    fmax_ev_a: float = 0.05,
    max_steps: int = 150,
    distance_tolerance_a: float = 1e-3,
) -> ScanSummary:
    """Run a relaxed 1D distance scan on any tier using atom indices or role names."""
    idx_i = cluster.atom_index(atom_i)
    idx_j = cluster.atom_index(atom_j)
    if idx_i == idx_j:
        raise ValueError("scan requires two distinct atoms")
    frozen = set(cluster.frozen_indices)
    if (idx_i in frozen or idx_j in frozen) and resolve_tier(
        tier, use_gpu=use_gpu
    ).kind != "dft":
        raise ValueError("a scanned atom on an ASE/MLIP tier may not also be frozen")
    if idx_i in frozen and idx_j in frozen:
        raise ValueError("cannot scan distance between two frozen atoms")

    grid = [float(r) for r in distances_a]
    if not grid:
        raise ValueError("distances_a must contain at least one scan distance")
    if any(not np.isfinite(r) or r <= 0.0 for r in grid):
        raise ValueError("all scan distances must be finite and positive")

    resolved_fixed = resolve_distance_constraints(cluster, fixed_distances)
    driven_key = (idx_i, idx_j) if idx_i < idx_j else (idx_j, idx_i)
    for fi, fj, _ in resolved_fixed:
        fkey = (fi, fj) if fi < fj else (fj, fi)
        if fkey == driven_key:
            raise ValueError("driven scan pair must not also appear in fixed_distances")

    if not np.isfinite(fmax_ev_a) or fmax_ev_a <= 0.0:
        raise ValueError("fmax_ev_a must be finite and positive")
    if max_steps <= 0:
        raise ValueError("max_steps must be positive")

    spec = resolve_tier(tier, use_gpu=use_gpu)
    if spec.kind == "dft":
        if spec.dft is None:
            raise RuntimeError("DFT TierSpec is missing DftSettings")
        points = _dft_constrained_scan(
            cluster,
            spec.dft,
            atom_i=idx_i,
            atom_j=idx_j,
            distances_a=grid,
            fixed_distances=resolved_fixed,
            fmax_ev_a=fmax_ev_a,
            max_steps=max_steps,
        )
    else:
        calc = make_tier_calculator(
            spec, charge=cluster.charge, spin=cluster.spin, use_gpu=use_gpu
        )
        points = []
        current = cluster
        for r in grid:
            step_constraints = [(idx_i, idx_j, r), *resolved_fixed]
            relaxed, e_ha = _ase_sella_minimize(
                current,
                calc,
                fixed_distances=step_constraints,
                fmax_ev_a=fmax_ev_a,
                max_steps=max_steps,
                distance_tolerance_a=distance_tolerance_a,
                suffix=f"r{r:.2f}",
            )
            current = replace(relaxed, name=f"{cluster.name}-r{r:.2f}")
            points.append((r, e_ha, current))

    e0 = points[0][1]
    rel_kj = [(e - e0) * HARTREE_TO_KJ for _, e, _ in points]
    peak_idx = int(np.argmax([e for _, e, _ in points]))
    return ScanSummary(
        tier_name=spec.name,
        atom_i=idx_i,
        atom_j=idx_j,
        label_i=cluster.atom_label(idx_i),
        label_j=cluster.atom_label(idx_j),
        points=points,
        relative_kj_mol=rel_kj,
        peak_index=peak_idx,
        has_interior_crest=has_interior_maximum(points),
    )


def _seed_lanczos_v0_if_stationary(dyn: Any) -> None:
    """Seed ``dyn.pes.v0`` in ``Ufree`` coordinates when ``||g_free|| ~ 0``.

    Sella initializes Lanczos with ``g / ||g||`` whenever ``v0 is None``; at an
    exact stationary point ``0 / 0`` produces ``NaN`` and ``MGS failed``.
    """
    if dyn.pes.v0 is not None:
        return
    free_basis = dyn.pes.get_Ufree()
    if free_basis is None:
        return
    fb = np.asarray(free_basis, dtype=float)
    n_free = int(fb.shape[1])
    if n_free <= 0:
        return
    g_free = np.asarray(dyn.pes.get_g(), dtype=float) @ fb
    if float(np.linalg.norm(g_free)) < 1e-10:
        seed = np.arange(1, n_free + 1, dtype=float)
        dyn.pes.v0 = seed / float(np.linalg.norm(seed))


def _lowest_projected_curvature(
    cluster: Cluster,
    calc: Any,
    *,
    frozen_indices: list[int],
    internal: bool,
) -> float:
    """Probe lowest projected Sella Hessian eigenvalue at ``cluster``."""
    from ase import Atoms
    from ase.constraints import FixAtoms
    from sella import Sella

    probe_atoms = Atoms(symbols=cluster.symbols, positions=cluster.coords.copy())
    probe_atoms.calc = calc
    if frozen_indices:
        probe_atoms.set_constraint(FixAtoms(indices=frozen_indices))
    probe_kwargs: dict[str, Any] = {
        "order": 1,
        "internal": internal,
        "logfile": "/dev/null",
    }
    if not internal and frozen_indices:
        probe_kwargs["proj_rot"] = False
        probe_kwargs["proj_trans"] = False
    probe_dyn = Sella(probe_atoms, **probe_kwargs)
    probe_atoms.get_forces()
    _seed_lanczos_v0_if_stationary(probe_dyn)
    probe_dyn.pes.diag(**probe_dyn.diagkwargs)
    proj_evals = np.asarray(
        probe_dyn.pes.get_HL_projected(probe_dyn.pes.get_Unred()).evals,
        dtype=float,
    )
    if proj_evals.size == 0:
        return float("nan")
    return float(proj_evals[0])


def _ase_sella_find_ts(
    cluster: Cluster,
    calc: Any,
    *,
    tier_name: str,
    initial_mode: np.ndarray | None,
    internal: bool,
    active_indices: list[int] | None,
    fmax_ev_a: float,
    max_steps: int,
    trajectory: str | None,
) -> tuple[Cluster, dict[str, Any]]:
    """Run first-order Sella saddle search directly on an ASE calculator."""
    from ase import Atoms
    from ase.constraints import FixAtoms
    from sella import Sella

    search_frozen = saddle_search_frozen_indices(cluster, active_indices)
    atoms = Atoms(symbols=cluster.symbols, positions=cluster.coords.copy())
    atoms.calc = calc
    if search_frozen:
        atoms.set_constraint(FixAtoms(indices=search_frozen))

    sella_kwargs: dict[str, Any] = {
        "order": 1,
        "internal": internal,
        "trajectory": trajectory,
        "logfile": "/dev/null",
    }
    if not internal and search_frozen:
        sella_kwargs["proj_rot"] = False
        sella_kwargs["proj_trans"] = False
    dyn = Sella(atoms, **sella_kwargs)

    if initial_mode is not None:
        free_basis = dyn.pes.get_Ufree()
        if free_basis is None:
            raise RuntimeError("Sella did not expose a free-coordinate basis")
        projected = initial_mode.reshape(-1) @ np.asarray(free_basis)
        pnorm = float(np.linalg.norm(projected))
        if pnorm < 1e-12:
            raise ValueError("initial_mode has no component in the free coordinates")
        dyn.pes.v0 = projected / pnorm

    converged = dyn.run(fmax=fmax_ev_a, steps=max_steps)
    if not converged:
        raise RuntimeError(
            f"Sella on tier '{tier_name}' did not converge a saddle for "
            f"{cluster.name} within {max_steps} steps"
        )

    if dyn.pes.H.evals is None:
        atoms.get_forces()
        _seed_lanczos_v0_if_stationary(dyn)
        dyn.pes.diag(**dyn.diagkwargs)
    proj_evals = np.asarray(
        dyn.pes.get_HL_projected(dyn.pes.get_Unred()).evals, dtype=float
    )
    lowest = float(proj_evals[0]) if proj_evals.size else float("nan")
    if not np.isfinite(lowest) or lowest >= -1e-6:
        raise RuntimeError(
            f"Sella on tier '{tier_name}' stopped at a non-saddle stationary "
            f"point (lowest projected curvature {lowest:.6f} >= -1e-6)"
        )

    raw_forces = np.asarray(atoms.get_forces(apply_constraint=False), dtype=float)
    search_fmax, _, _ = _movable_force_stats(raw_forces, search_frozen)
    if search_fmax >= fmax_ev_a:
        raise RuntimeError(
            f"Sella reported convergence on tier '{tier_name}' with search fmax "
            f"{search_fmax:.6f} eV/A >= {fmax_ev_a:.6f} eV/A"
        )
    full_movable_fmax, full_movable_frms, _ = _movable_force_stats(
        raw_forces, cluster.frozen_indices
    )
    if full_movable_fmax >= fmax_ev_a:
        raise RuntimeError(
            f"Sella active-subspace search on tier '{tier_name}' left unrelaxed "
            f"spectator forces (physical fmax {full_movable_fmax:.6f} eV/A >= "
            f"{fmax_ev_a:.6f} eV/A)"
        )
    e_ev = float(atoms.get_potential_energy())
    ts_cluster = replace(
        cluster, coords=atoms.positions.copy(), name=f"{cluster.name}-ts"
    )
    receipt: dict[str, Any] = {
        "method": "sella-ase",
        "tier": tier_name,
        "steps": int(getattr(dyn, "nsteps", 0)),
        "search_fmax_ev_a": search_fmax,
        "physical_fmax_ev_a": full_movable_fmax,
        "physical_frms_ev_a": full_movable_frms,
        "active_subspace_seed": active_indices is not None,
        "final_energy_ev": e_ev,
        "final_energy_hartree": e_ev / HARTREE_TO_EV,
    }
    return ts_cluster, receipt


def tier_find_ts(
    cluster: Cluster,
    tier: str | TierSpec | DftSettings,
    *,
    use_gpu: bool = False,
    delta_from: str | TierSpec | DftSettings | None = None,
    seed_tier: str | TierSpec | DftSettings | None = None,
    mode_endpoints: tuple[Cluster, Cluster] | None = None,
    initial_mode: np.ndarray | None = None,
    active: Iterable[int | str] | None = None,
    internal: bool | None = None,
    fmax_ev_a: float = 0.02,
    max_steps: int = 200,
    trajectory: str | Path | None = None,
) -> tuple[Cluster, dict[str, Any]]:
    """Find a first-order saddle on any tier, with optional two-speed acceleration.

    - ``tier="orbmol"`` (or custom ASE tier): rapid MLIP saddle search in seconds.
    - ``seed_tier="orbmol"``: pre-converges the saddle on ``seed_tier``, then
      refines fail-closed on ``tier``.
    - ``delta_from="orbmol"``: delegates to ``quarry.surrogate.find_ts_delta``
      when available for online GP-corrected Delta-Sella DFT search.
    """
    if not np.isfinite(fmax_ev_a) or fmax_ev_a <= 0.0:
        raise ValueError("fmax_ev_a must be finite and positive")
    if max_steps <= 0:
        raise ValueError("max_steps must be positive")
    if delta_from is not None and seed_tier is not None:
        raise ValueError("delta_from and seed_tier are mutually exclusive")
    if mode_endpoints is not None and initial_mode is not None:
        raise ValueError("mode_endpoints and initial_mode are mutually exclusive")

    active_indices = cluster.atom_indices(active) if active is not None else None
    mode = initial_mode
    if mode_endpoints is not None:
        if internal is True:
            raise ValueError("directed mode_endpoints search requires internal=False")
        mode = reaction_path_vector(
            mode_endpoints[0],
            mode_endpoints[1],
            active_indices=active_indices,
        )
        resolved_internal = False
    elif mode is not None:
        if internal is True:
            raise ValueError("a Cartesian initial_mode requires internal=False")
        mode_arr = np.asarray(mode, dtype=float)
        if mode_arr.shape != cluster.coords.shape:
            raise ValueError(
                f"initial_mode shape {mode_arr.shape} != {cluster.coords.shape}"
            )
        if not np.all(np.isfinite(mode_arr)):
            raise ValueError("initial_mode contains non-finite values")
        norm = float(np.linalg.norm(mode_arr))
        if norm < 1e-12:
            raise ValueError("initial_mode has zero norm")
        mode = mode_arr / norm
        resolved_internal = False
    else:
        resolved_internal = True if internal is None else bool(internal)

    working_guess = cluster
    seed_receipt: dict[str, Any] | None = None
    if seed_tier is not None:
        working_guess, seed_receipt = tier_find_ts(
            cluster,
            seed_tier,
            use_gpu=use_gpu,
            initial_mode=mode,
            active=active_indices,
            internal=resolved_internal,
            fmax_ev_a=max(fmax_ev_a, 0.03),
            max_steps=max_steps,
        )

    spec = resolve_tier(tier, use_gpu=use_gpu)
    traj_str = str(trajectory) if trajectory is not None else None

    if delta_from is not None:
        if spec.kind != "dft" or spec.dft is None:
            raise ValueError("delta_from requires a target DFT tier")
        _ensure_dft_dependencies(spec.dft)
        try:
            from quarry.surrogate import find_ts_delta
        except ImportError as exc:
            raise RuntimeError(
                "Delta-Sella (--delta) requires quarry.surrogate; "
                "use --seed-tier for two-stage pre-convergence instead"
            ) from exc
        base_spec = resolve_tier(delta_from, use_gpu=use_gpu)
        base_calc = make_tier_calculator(
            base_spec,
            charge=working_guess.charge,
            spin=working_guess.spin,
            use_gpu=use_gpu,
        )
        ts_cluster, receipt = find_ts_delta(
            working_guess,
            spec.dft,
            baseline_calculator=base_calc,
            baseline_name=base_spec.name,
            fmax_ev_a=fmax_ev_a,
            max_dft_calls=max_steps,
            initial_mode=mode,
            internal=resolved_internal,
            active_indices=active_indices,
        )
        receipt = dict(receipt)
        receipt["tier"] = spec.name
        receipt["active_subspace_seed"] = active_indices is not None
        if active_indices is not None or set(ts_cluster.frozen_indices) != set(
            cluster.frozen_indices
        ):
            ts_cluster = replace(
                ts_cluster, frozen_indices=list(cluster.frozen_indices)
            )
            sp_delta = tier_single_point(ts_cluster, spec, use_gpu=use_gpu)
            receipt["physical_fmax_ev_a"] = sp_delta.movable_fmax_ev_a
            receipt["physical_frms_ev_a"] = sp_delta.movable_frms_ev_a
        phys_fmax = float(receipt.get("physical_fmax_ev_a", math.inf))
        if not math.isfinite(phys_fmax) or phys_fmax >= fmax_ev_a:
            raise RuntimeError(
                f"Delta-Sella on tier '{spec.name}' left movable forces above "
                f"threshold (physical fmax {phys_fmax:.6f} eV/A >= "
                f"{fmax_ev_a:.6f} eV/A)"
            )
        if "final_energy_ev" in receipt and "final_energy_hartree" not in receipt:
            receipt["final_energy_hartree"] = (
                float(receipt["final_energy_ev"]) / HARTREE_TO_EV
            )
        if seed_receipt is not None:
            receipt["seed_receipt"] = seed_receipt
        return ts_cluster, receipt

    if spec.kind == "dft":
        if spec.dft is None:
            raise RuntimeError("DFT TierSpec is missing DftSettings")
        _ensure_dft_dependencies(spec.dft)
        # Guard against ASE 3.29 returning step-0 convergence on an input minimum
        # before Sella ever evaluates curvature.
        init_sp = tier_single_point(working_guess, spec, use_gpu=use_gpu)
        init_search_frozen = saddle_search_frozen_indices(working_guess, active_indices)
        init_fmax, _, _ = _movable_force_stats(init_sp.forces_ev_a, init_search_frozen)
        if init_fmax < fmax_ev_a:
            init_curv = _lowest_projected_curvature(
                working_guess,
                make_tier_calculator(
                    spec,
                    charge=working_guess.charge,
                    spin=working_guess.spin,
                    use_gpu=use_gpu,
                ),
                frozen_indices=init_search_frozen,
                internal=resolved_internal,
            )
            if not np.isfinite(init_curv) or init_curv >= -1e-6:
                raise RuntimeError(
                    f"Sella on tier '{spec.name}' stopped at a non-saddle stationary "
                    f"point (lowest projected curvature {init_curv:.6f} >= -1e-6)"
                )
        ts_cluster = find_ts(
            working_guess,
            spec.dft,
            fmax_ev_a=fmax_ev_a,
            max_steps=max_steps,
            trajectory=traj_str,
            initial_mode=mode,
            internal=resolved_internal,
            active_indices=active_indices,
        )
        search_frozen = saddle_search_frozen_indices(ts_cluster, active_indices)
        final_curv = _lowest_projected_curvature(
            ts_cluster,
            make_tier_calculator(
                spec,
                charge=ts_cluster.charge,
                spin=ts_cluster.spin,
                use_gpu=use_gpu,
            ),
            frozen_indices=search_frozen,
            internal=resolved_internal,
        )
        if not np.isfinite(final_curv) or final_curv >= -1e-6:
            raise RuntimeError(
                f"Sella on tier '{spec.name}' stopped at a non-saddle stationary "
                f"point (lowest projected curvature {final_curv:.6f} >= -1e-6)"
            )
        sp = tier_single_point(ts_cluster, spec, use_gpu=use_gpu)
        search_fmax, _, _ = _movable_force_stats(sp.forces_ev_a, search_frozen)
        if search_fmax >= fmax_ev_a:
            raise RuntimeError(
                f"Sella reported convergence on tier '{spec.name}' with search fmax "
                f"{search_fmax:.6f} eV/A >= {fmax_ev_a:.6f} eV/A"
            )
        if sp.movable_fmax_ev_a >= fmax_ev_a:
            raise RuntimeError(
                f"Sella active-subspace search on tier '{spec.name}' left unrelaxed "
                f"spectator forces (physical fmax {sp.movable_fmax_ev_a:.6f} eV/A >= "
                f"{fmax_ev_a:.6f} eV/A)"
            )
        receipt = {
            "method": "sella-dft",
            "tier": spec.name,
            "search_fmax_ev_a": search_fmax,
            "physical_fmax_ev_a": sp.movable_fmax_ev_a,
            "physical_frms_ev_a": sp.movable_frms_ev_a,
            "lowest_projected_curvature": final_curv,
            "active_subspace_seed": active_indices is not None,
            "final_energy_ev": sp.energy_ev,
            "final_energy_hartree": sp.energy_hartree,
        }
        if seed_receipt is not None:
            receipt["seed_receipt"] = seed_receipt
        return ts_cluster, receipt

    calc = make_tier_calculator(
        spec, charge=working_guess.charge, spin=working_guess.spin, use_gpu=use_gpu
    )
    ts_cluster, receipt = _ase_sella_find_ts(
        working_guess,
        calc,
        tier_name=spec.name,
        initial_mode=mode,
        internal=resolved_internal,
        active_indices=active_indices,
        fmax_ev_a=fmax_ev_a,
        max_steps=max_steps,
        trajectory=traj_str,
    )
    if seed_receipt is not None:
        receipt["seed_receipt"] = seed_receipt
    return ts_cluster, receipt


def _ase_finite_difference_frequencies(
    cluster: Cluster,
    spec: TierSpec,
    *,
    use_gpu: bool,
    step_bohr: float,
) -> FrequencyResult:
    """Compute full or PHVA harmonic frequencies from an ASE calculator by FD."""
    from ase import Atoms
    from ase.calculators.calculator import all_changes

    if not np.isfinite(step_bohr) or step_bohr <= 0.0:
        raise ValueError("step_bohr must be finite and positive")

    calc = make_tier_calculator(
        spec, charge=cluster.charge, spin=cluster.spin, use_gpu=use_gpu
    )
    n = len(cluster.symbols)
    free = (
        sorted(set(range(n)) - set(cluster.frozen_indices))
        if cluster.frozen_indices
        else list(range(n))
    )

    atoms0 = Atoms(symbols=cluster.symbols, positions=cluster.coords.copy())
    calc.calculate(atoms0, ("energy", "forces"), all_changes)
    e0_hartree = float(calc.results["energy"]) / HARTREE_TO_EV

    ev_a_to_ha_bohr = BOHR_TO_ANGSTROM / HARTREE_TO_EV
    disp_a = step_bohr * BOHR_TO_ANGSTROM
    hess = np.zeros((n, n, 3, 3), dtype=float)

    for atom_idx in free:
        for axis in range(3):
            plus_pos = cluster.coords.copy()
            minus_pos = cluster.coords.copy()
            plus_pos[atom_idx, axis] += disp_a
            minus_pos[atom_idx, axis] -= disp_a

            atoms_p = Atoms(symbols=cluster.symbols, positions=plus_pos)
            calc.calculate(atoms_p, ("energy", "forces"), all_changes)
            grad_plus = (
                -np.asarray(calc.results["forces"], dtype=float) * ev_a_to_ha_bohr
            )

            atoms_m = Atoms(symbols=cluster.symbols, positions=minus_pos)
            calc.calculate(atoms_m, ("energy", "forces"), all_changes)
            grad_minus = (
                -np.asarray(calc.results["forces"], dtype=float) * ev_a_to_ha_bohr
            )

            hess[atom_idx, :, axis, :] = (grad_plus - grad_minus) / (2.0 * step_bohr)

    mat = hess.transpose(0, 2, 1, 3).reshape(3 * n, 3 * n)
    mat = 0.5 * (mat + mat.T)
    hess = mat.reshape(n, 3, n, 3).transpose(0, 2, 1, 3)

    mass_mol = build_mol(cluster, DftSettings(xc="hf", basis="def2-svp"))
    synthetic_settings = DftSettings(xc=spec.name, basis="ase")
    return _analyze_hessian(cluster, synthetic_settings, mass_mol, hess, e0_hartree)


def tier_frequencies(
    cluster: Cluster,
    tier: str | TierSpec | DftSettings,
    *,
    use_gpu: bool = False,
    method: str = "auto",
    step_bohr: float = 1e-3,
) -> FrequencyResult:
    """Compute harmonic (or PHVA) frequencies on any DFT or ASE/MLIP tier."""
    if method not in {"auto", "analytic", "fd"}:
        raise ValueError("method must be 'auto', 'analytic', or 'fd'")

    spec = resolve_tier(tier, use_gpu=use_gpu)
    if spec.kind == "dft":
        if spec.dft is None:
            raise RuntimeError("DFT TierSpec is missing DftSettings")
        _ensure_dft_dependencies(spec.dft)
        use_fd = method == "fd" or (method == "auto" and spec.dft.composite is not None)
        if use_fd:
            return frequencies_finite_difference(cluster, spec.dft, step_bohr=step_bohr)
        return frequencies(cluster, spec.dft)

    if method == "analytic":
        raise ValueError(
            f"tier '{spec.name}' does not expose an analytic PySCF Hessian; "
            "use method='auto' or 'fd'"
        )
    return _ase_finite_difference_frequencies(
        cluster, spec, use_gpu=use_gpu, step_bohr=step_bohr
    )


__all__ = [
    "BUILTIN_TIERS",
    "ScanSummary",
    "SinglePointSummary",
    "TierSpec",
    "energy",
    "make_orbmol_ase_calculator",
    "make_tier_calculator",
    "parse_distance_constraint",
    "resolve_distance_constraints",
    "resolve_tier",
    "tier_find_ts",
    "tier_frequencies",
    "tier_optimize",
    "tier_scan",
    "tier_single_point",
]
