"""Command-line interface for ad-hoc quarry exploration and diagnostics.

Enforces workstation etiquette (OpenMP/BLAS thread cap before importing NumPy
or PySCF, cuTENSOR preload, CuPy pool cap, and shared GPU lease management when
``--gpu`` is passed) while keeping stdout clean for ``--json`` piping.
"""

from __future__ import annotations

import argparse
import contextlib
import ctypes
import fcntl
import importlib.util
import json
import os
import sys
import sysconfig
import threading
from collections.abc import Iterator
from pathlib import Path
from typing import Any

from quarry.etiquette import (
    DEFAULT_GPU_MEM_GB,
    DEFAULT_GPU_TTL_HOURS,
    GpuLeaseBusy,
    _Tee,
    _validate_gpu_mem_gb,
    acquire_gpu,
    apply_cupy_memory_limit,
    enforce,
    gpu_lane_available,
)


def preload_cutensor(*, required: bool = True) -> bool:
    """Preload ``cutensor-cu12`` wheel shared libraries with ``RTLD_GLOBAL``."""
    libdir = Path(sysconfig.get_paths()["purelib"]) / "cutensor" / "lib"
    core = libdir / "libcutensor.so.2"
    try:
        ctypes.CDLL(str(core), mode=ctypes.RTLD_GLOBAL)
    except OSError as exc:
        if required:
            raise RuntimeError(
                f"failed to load required cuTENSOR library {core}: {exc}; "
                "install cutensor-cu12 before running DFT with --gpu"
            ) from exc
        return False

    with contextlib.suppress(OSError):
        ctypes.CDLL(str(libdir / "libcutensorMg.so.2"), mode=ctypes.RTLD_GLOBAL)
    return True


@contextlib.contextmanager
def _optional_log_tee(log_path: str | None) -> Iterator[None]:
    if not log_path:
        yield
        return
    dest = Path(log_path).expanduser()
    dest.parent.mkdir(parents=True, exist_ok=True)
    orig_out, orig_err = sys.stdout, sys.stderr
    print(f"quarry log: {dest}", file=orig_err, flush=True)
    handle = dest.open("a", encoding="utf-8", buffering=1)
    sys.stdout = _Tee(orig_out, handle)
    sys.stderr = _Tee(orig_err, handle)
    try:
        yield
    finally:
        sys.stdout = orig_out
        sys.stderr = orig_err
        handle.flush()
        handle.close()


def apply_torch_memory_limit(gpu_mem_gb: float) -> None:
    """Cap per-process Torch CUDA allocations to ``gpu_mem_gb``."""
    _validate_gpu_mem_gb(gpu_mem_gb)
    try:
        import torch
    except ImportError as exc:
        raise RuntimeError(
            "Torch is required to enforce --gpu-mem-gb on Torch/MLIP GPU tiers"
        ) from exc
    if not torch.cuda.is_available():
        raise RuntimeError(
            "--gpu requested for Torch/MLIP tier, "
            "but torch.cuda.is_available() is False"
        )
    device_idx = int(torch.cuda.current_device())
    props = torch.cuda.get_device_properties(device_idx)
    total_bytes = int(props.total_memory)
    if total_bytes <= 0:
        raise RuntimeError("Torch reported non-positive total CUDA device memory")
    limit_bytes = int(gpu_mem_gb * (1024**3))
    fraction = min(1.0, max(0.0, limit_bytes / total_bytes))
    torch.cuda.set_per_process_memory_fraction(fraction, device=device_idx)


@contextlib.contextmanager
def _gpu_runtime_context(
    *,
    enabled: bool,
    owner: str,
    gpu_mem_gb: float,
    backend_kinds: set[str] | frozenset[str] = frozenset({"dft"}),
) -> Iterator[None]:
    if not enabled:
        yield
        return
    _validate_gpu_mem_gb(gpu_mem_gb)
    needs_dft = "dft" in backend_kinds
    needs_orbmol = "orbmol" in backend_kinds
    needs_ase = "ase" in backend_kinds
    lease = acquire_gpu(owner, gpu_mem_gb, DEFAULT_GPU_TTL_HOURS)
    try:
        preload_cutensor(required=needs_dft)
        if needs_dft or importlib.util.find_spec("cupy") is not None:
            apply_cupy_memory_limit(gpu_mem_gb)

        if needs_orbmol:
            apply_torch_memory_limit(gpu_mem_gb)
        elif needs_ase and importlib.util.find_spec("torch") is not None:
            import torch

            if torch.cuda.is_available():
                apply_torch_memory_limit(gpu_mem_gb)
        yield
    finally:
        lease.release()


_TAG_LOCK_GUARD = threading.Lock()
_TAG_PATH_LOCKS: dict[Path, threading.Lock] = {}


@contextlib.contextmanager
def _exclusive_file_lock(target: Path) -> Iterator[None]:
    """Serialize in-process and cross-process tag updates on ``target``."""
    resolved = target.expanduser().resolve(strict=False)
    resolved.parent.mkdir(parents=True, exist_ok=True)
    lock_path = resolved.parent / f".{resolved.name}.quarry.lock"

    with _TAG_LOCK_GUARD:
        thread_lock = _TAG_PATH_LOCKS.setdefault(lock_path, threading.Lock())

    flags = os.O_CREAT | os.O_RDWR | getattr(os, "O_NOFOLLOW", 0)
    with thread_lock:
        fd = os.open(lock_path, flags, 0o600)
        try:
            fcntl.flock(fd, fcntl.LOCK_EX)
            try:
                yield
            finally:
                fcntl.flock(fd, fcntl.LOCK_UN)
        finally:
            os.close(fd)


def _print_json(payload: dict[str, Any]) -> None:
    print(json.dumps(payload, indent=2, allow_nan=False))


@contextlib.contextmanager
def _solver_output_context(*, json_mode: bool) -> Iterator[None]:
    """Keep solver progress logs on stderr when ``--json`` owns stdout."""
    if not json_mode:
        yield
        return
    with contextlib.redirect_stdout(sys.stderr):
        yield


def _parse_role_assignments(items: list[str]) -> dict[int, str]:
    roles: dict[int, str] = {}
    for raw in items:
        if "=" not in raw:
            raise ValueError(
                f"invalid role assignment '{raw}': expected 'INDEX=ROLE_NAME'"
            )
        idx_str, role_name = raw.split("=", 1)
        idx = int(idx_str.strip())
        if idx in roles:
            raise ValueError(f"duplicate role assignment for atom index {idx}")
        roles[idx] = role_name.strip()
    return roles


def _parse_index_csv(raw: str) -> list[int]:
    if not raw.strip():
        return []
    out: list[int] = []
    for part in raw.split(","):
        token = part.strip()
        if not token:
            continue
        if "-" in token and not token.startswith("-"):
            lo_str, hi_str = token.split("-", 1)
            lo, hi = int(lo_str.strip()), int(hi_str.strip())
            if hi < lo:
                raise ValueError(f"invalid index range '{token}' (end < start)")
            out.extend(range(lo, hi + 1))
        else:
            out.append(int(token))
    return sorted(set(out))


def _add_runtime_flags(parser: argparse.ArgumentParser, *, with_gpu: bool) -> None:
    parser.add_argument(
        "--threads",
        type=int,
        default=16,
        help="OpenMP/BLAS thread limit (default: 16)",
    )
    parser.add_argument(
        "--nice",
        type=int,
        default=0,
        help="process niceness increment (default: 0)",
    )
    parser.add_argument(
        "--log",
        help="optional path to tee stdout/stderr log output",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="emit structured JSON output on stdout",
    )
    if with_gpu:
        parser.add_argument(
            "--gpu",
            action="store_true",
            help="acquire shared GPU lane and run on CUDA/GPU4PySCF",
        )
        parser.add_argument(
            "--gpu-mem-gb",
            type=float,
            default=DEFAULT_GPU_MEM_GB,
            help=(
                "CUDA device memory limit in GB for CuPy/Torch "
                f"(default: {DEFAULT_GPU_MEM_GB:g})"
            ),
        )


def _cmd_tiers(args: argparse.Namespace) -> int:
    from quarry.tiers import BUILTIN_TIERS

    if args.json:
        _print_json(
            {
                "tiers": {
                    name: {
                        "kind": spec.kind,
                        "description": spec.description,
                        "dft": (
                            {
                                "xc": spec.dft.xc,
                                "basis": spec.dft.basis,
                                "composite": spec.dft.composite,
                                "density_fit": spec.dft.density_fit,
                                "solvent": spec.dft.solvent,
                            }
                            if spec.dft is not None
                            else None
                        ),
                        "orbmol_model": spec.orbmol_model,
                    }
                    for name, spec in BUILTIN_TIERS.items()
                }
            }
        )
        return 0

    print("Built-in quarry tiers:")
    for name, spec in BUILTIN_TIERS.items():
        print(f"  {name:<11} [{spec.kind:<6}] {spec.description}")
    print("\nCustom DFT syntax: --tier <xc>/<basis>[/df][/smd|/pcm][/d3bj|/d4]")
    return 0


def _cmd_lease(args: argparse.Namespace) -> int:
    try:
        available, message = gpu_lane_available()
    except GpuLeaseBusy as exc:
        if args.json:
            _print_json({"available": False, "message": str(exc)})
            return 1
        print(str(exc), file=sys.stderr)
        return 1

    if args.json:
        _print_json({"available": bool(available), "message": message})
    else:
        print(message)
    return 0 if available else 1


def _cmd_build(args: argparse.Namespace) -> int:
    from quarry.clusters import (
        BENCHMARKS,
        hydrolysis_complex,
        hydronium,
        hydroxide,
        water,
    )
    from quarry.crystal import KIND_TO_FAMILY, attack_complex, from_deck_cell

    attackers = {
        "water": water,
        "hydronium": hydronium,
        "hydroxide": hydroxide,
    }
    if bool(args.preset) == bool(args.deck):
        raise ValueError("specify either a benchmark <preset> or --deck <path.toml>")

    if args.preset:
        if args.preset not in BENCHMARKS:
            known = ", ".join(sorted(BENCHMARKS))
            raise ValueError(f"unknown preset '{args.preset}' (available: {known})")
        cluster = BENCHMARKS[args.preset]()
        if args.attack:
            if args.preset not in {"disilicate", "aluminosilicate-dimer"}:
                raise ValueError(
                    "--attack on benchmark presets requires 'disilicate' or "
                    "'aluminosilicate-dimer'"
                )
            atk = attackers[args.attack]()
            cluster = hydrolysis_complex(
                cluster, atk, approach_a=args.approach, mode=args.mode
            )
    else:
        if not args.site or args.site not in KIND_TO_FAMILY:
            known = ", ".join(sorted(KIND_TO_FAMILY))
            raise ValueError(f"--deck requires --site in {{{known}}}")
        cc = from_deck_cell(
            args.deck,
            args.site,
            center_index=args.center_site,
            metal_shells=args.shells,
            n_intact=args.intact,
            target_charge=args.charge,
        )
        cluster = cc.cluster
        if args.attack:
            atk = attackers[args.attack]()
            cluster, _ = attack_complex(cc, atk, approach_a=args.approach)

    if args.role:
        cluster = cluster.with_roles(_parse_role_assignments(args.role))

    if args.output:
        saved = cluster.save(args.output)
        if args.json:
            _print_json(
                {
                    "path": str(saved),
                    "name": cluster.name,
                    "formula": cluster.formula,
                    "n_atoms": len(cluster.symbols),
                    "charge": cluster.charge,
                    "spin": cluster.spin,
                    "n_frozen": len(cluster.frozen_indices),
                    "roles": {str(k): v for k, v in cluster.roles.items()},
                    "structural_hash": cluster.structural_hash(),
                }
            )
        else:
            roles_str = (
                ", ".join(
                    f"{v}={cluster.symbols[k]}{k}" for k, v in cluster.roles.items()
                )
                or "none"
            )
            print(
                f"Wrote {saved} ({cluster.formula}, {len(cluster.symbols)} atoms, "
                f"q={cluster.charge}, 2S={cluster.spin}, "
                f"frozen={len(cluster.frozen_indices)}, roles: {roles_str})"
            )
    elif args.json:
        _print_json(
            {
                "path": None,
                "name": cluster.name,
                "formula": cluster.formula,
                "n_atoms": len(cluster.symbols),
                "charge": cluster.charge,
                "spin": cluster.spin,
                "n_frozen": len(cluster.frozen_indices),
                "roles": {str(k): v for k, v in cluster.roles.items()},
                "structural_hash": cluster.structural_hash(),
                "extxyz": cluster.to_extxyz(),
            }
        )
    else:
        print(cluster.to_extxyz())
    return 0


def _cmd_tag(args: argparse.Namespace) -> int:
    from dataclasses import replace

    from quarry.clusters import Cluster

    in_path = Path(args.input)
    out_path = Path(args.output) if args.output else in_path
    parsed_roles = _parse_role_assignments(args.role) if args.role else None
    parsed_freeze = _parse_index_csv(args.freeze) if args.freeze is not None else None
    if args.spin is not None and args.spin < 0:
        raise ValueError("--spin must be non-negative")

    lock_targets = sorted(
        {
            in_path.expanduser().resolve(strict=False),
            out_path.expanduser().resolve(strict=False),
        },
        key=str,
    )
    with contextlib.ExitStack() as stack:
        for target in lock_targets:
            stack.enter_context(_exclusive_file_lock(target))
        cluster, preserved_info = Cluster.load_with_info(in_path)
        updates: dict[str, Any] = {}
        if args.name is not None:
            updates["name"] = args.name
        if args.charge is not None:
            updates["charge"] = args.charge
        if args.spin is not None:
            updates["spin"] = args.spin
        if parsed_freeze is not None:
            updates["frozen_indices"] = parsed_freeze
        if args.note is not None:
            updates["note"] = args.note
        if updates:
            cluster = replace(cluster, **updates)
        if parsed_roles is not None:
            cluster = cluster.with_roles(
                parsed_roles,
                replace_existing=args.clear_roles,
            )
        elif args.clear_roles:
            cluster = cluster.with_roles({}, replace_existing=True)

        cluster.save(out_path, info=preserved_info or None)
    if args.json:
        _print_json(
            {
                "path": str(out_path),
                "name": cluster.name,
                "charge": cluster.charge,
                "spin": cluster.spin,
                "frozen_indices": cluster.frozen_indices,
                "roles": {str(k): v for k, v in cluster.roles.items()},
                "structural_hash": cluster.structural_hash(),
            }
        )
    else:
        roles_str = (
            ", ".join(f"{v}->{cluster.symbols[k]}{k}" for k, v in cluster.roles.items())
            or "none"
        )
        print(
            f"Saved {out_path}: q={cluster.charge}, 2S={cluster.spin}, "
            f"frozen={len(cluster.frozen_indices)}, roles=[{roles_str}]"
        )
    return 0


def _cmd_inspect(args: argparse.Namespace) -> int:
    from quarry.clusters import Cluster, sanitize_terminal_text
    from quarry.inspect import detect_covalent_bonds, detect_hbonds, proton_owners

    cluster = Cluster.load(args.input)
    bonds = detect_covalent_bonds(cluster)
    hbonds = detect_hbonds(cluster)
    owners = proton_owners(cluster)
    n_movable = len(cluster.symbols) - len(set(cluster.frozen_indices))

    if args.json:
        _print_json(
            {
                "name": cluster.name,
                "formula": cluster.formula,
                "n_atoms": len(cluster.symbols),
                "charge": cluster.charge,
                "spin": cluster.spin,
                "n_frozen": len(set(cluster.frozen_indices)),
                "n_movable": n_movable,
                "site_family": (
                    cluster.site_family.name if cluster.site_family else None
                ),
                "roles": {
                    role: {"index": idx, "symbol": cluster.symbols[idx]}
                    for idx, role in cluster.roles.items()
                },
                "n_covalent_bonds": len(bonds),
                "n_hbonds": len(hbonds),
                "proton_owners": [
                    {
                        "h_index": p.h_index,
                        "h_label": p.h_label,
                        "owner_index": p.owner_index,
                        "owner_label": p.owner_label,
                        "distance_a": p.distance_a,
                    }
                    for p in owners.values()
                ],
                "structural_hash": cluster.structural_hash(),
            }
        )
        return 0

    safe_name = sanitize_terminal_text(cluster.name)
    print(f"Cluster: {safe_name} ({cluster.formula}, {len(cluster.symbols)} atoms)")
    print(
        f"  State: q={cluster.charge}, 2S={cluster.spin} | "
        f"Movable: {n_movable}, Frozen: {len(set(cluster.frozen_indices))}"
    )
    print(f"  Structural SHA-256: {cluster.structural_hash()[:16]}...")
    if cluster.roles:
        role_entries = ", ".join(
            f"{role}={cluster.symbols[idx]}{idx}" for idx, role in cluster.roles.items()
        )
        print(f"  Roles: {role_entries}")
    print(f"  Topology: {len(bonds)} covalent bonds, {len(hbonds)} H-bonds")
    unowned = [p for p in owners.values() if p.owner_index is None]
    if unowned:
        tags = ", ".join(
            f"{p.h_label} (nearest {p.nearest_heavy_label} @ {p.distance_a:.2f} A)"
            if p.distance_a is not None
            else p.h_label
            for p in unowned
        )
        print(f"  Unowned/in-flight protons: {tags}")
    return 0


def _cmd_diff(args: argparse.Namespace) -> int:
    from quarry.clusters import Cluster
    from quarry.inspect import diff_clusters, format_cluster_diff

    cluster_a = Cluster.load(args.file_a)
    cluster_b = Cluster.load(args.file_b)
    diff = diff_clusters(cluster_a, cluster_b, top_n=args.top)
    if args.json:
        _print_json(diff.to_dict())
    else:
        print(format_cluster_diff(diff))
    return 0


def _cmd_sp(args: argparse.Namespace) -> int:
    from quarry.clusters import Cluster, sanitize_terminal_text
    from quarry.tiers import resolve_tier, tier_single_point

    cluster = Cluster.load(args.input)
    spec = resolve_tier(args.tier, use_gpu=args.gpu)
    with (
        _solver_output_context(json_mode=args.json),
        _gpu_runtime_context(
            enabled=args.gpu,
            owner="quarry-sp",
            gpu_mem_gb=args.gpu_mem_gb,
            backend_kinds={spec.kind},
        ),
    ):
        summary = tier_single_point(cluster, spec, use_gpu=args.gpu)

    if args.json:
        _print_json(
            {
                "name": cluster.name,
                "tier": summary.tier_name,
                "energy_hartree": summary.energy_hartree,
                "energy_ev": summary.energy_ev,
                "movable_fmax_ev_a": summary.movable_fmax_ev_a,
                "movable_frms_ev_a": summary.movable_frms_ev_a,
                "raw_fmax_ev_a": summary.raw_fmax_ev_a,
            }
        )
    else:
        safe_name = sanitize_terminal_text(cluster.name)
        print(
            f"[{summary.tier_name}] {safe_name}: "
            f"E = {summary.energy_hartree:.8f} Eh ({summary.energy_ev:.6f} eV) | "
            f"movable fmax = {summary.movable_fmax_ev_a:.4f} eV/A "
            f"(rms {summary.movable_frms_ev_a:.4f} eV/A)"
        )
    return 0


def _cmd_opt(args: argparse.Namespace) -> int:
    from quarry.clusters import Cluster
    from quarry.tiers import resolve_tier, tier_optimize, tier_single_point

    cluster = Cluster.load(args.input)
    spec = resolve_tier(args.tier, use_gpu=args.gpu)
    with (
        _solver_output_context(json_mode=args.json),
        _gpu_runtime_context(
            enabled=args.gpu,
            owner="quarry-opt",
            gpu_mem_gb=args.gpu_mem_gb,
            backend_kinds={spec.kind},
        ),
    ):
        relaxed = tier_optimize(
            cluster,
            spec,
            use_gpu=args.gpu,
            fixed_distances=args.fix or (),
            fmax_ev_a=args.fmax,
            max_steps=args.steps,
        )
        sp = tier_single_point(relaxed, spec, use_gpu=args.gpu)

    saved = relaxed.save(
        args.output,
        info={
            "tier": spec.name,
            "energy_hartree": sp.energy_hartree,
            "movable_fmax_ev_a": sp.movable_fmax_ev_a,
        },
    )
    if args.json:
        _print_json(
            {
                "output": str(saved),
                "tier": spec.name,
                "energy_hartree": sp.energy_hartree,
                "movable_fmax_ev_a": sp.movable_fmax_ev_a,
                "structural_hash": relaxed.structural_hash(),
            }
        )
    else:
        print(
            f"[{spec.name}] Optimized -> {saved} | "
            f"E = {sp.energy_hartree:.8f} Eh | "
            f"movable fmax = {sp.movable_fmax_ev_a:.4f} eV/A"
        )
    return 0


def _resolve_scan_grid(args: argparse.Namespace) -> list[float]:
    import numpy as np

    has_explicit = args.distances is not None
    has_range = any(val is not None for val in (args.start, args.stop, args.num))
    if has_explicit and has_range:
        raise ValueError("use either --distances or --start/--stop/--num, not both")
    if has_explicit:
        vals = [float(tok.strip()) for tok in args.distances.split(",") if tok.strip()]
        if not vals:
            raise ValueError("--distances must not be empty")
        return vals
    if args.start is None or args.stop is None or args.num is None:
        raise ValueError(
            "specify --distances R1,R2,... or all of --start, --stop, --num"
        )
    if args.num < 1:
        raise ValueError("--num must be at least 1")
    return [float(v) for v in np.linspace(args.start, args.stop, args.num)]


def _cmd_scan(args: argparse.Namespace) -> int:
    from quarry.clusters import Cluster, _atomic_write_batch, dump_xyz_frames
    from quarry.tiers import resolve_tier, tier_scan

    if args.output and args.crest_out:
        out_resolved = Path(args.output).expanduser().resolve(strict=False)
        crest_resolved = Path(args.crest_out).expanduser().resolve(strict=False)
        if out_resolved == crest_resolved:
            raise ValueError(
                "--output and --crest-out must not resolve to the same file path"
            )

    cluster = Cluster.load(args.input)
    grid = _resolve_scan_grid(args)
    spec = resolve_tier(args.tier, use_gpu=args.gpu)

    with (
        _solver_output_context(json_mode=args.json),
        _gpu_runtime_context(
            enabled=args.gpu,
            owner="quarry-scan",
            gpu_mem_gb=args.gpu_mem_gb,
            backend_kinds={spec.kind},
        ),
    ):
        summary = tier_scan(
            cluster,
            spec,
            atom_i=args.atom_i,
            atom_j=args.atom_j,
            distances_a=grid,
            fixed_distances=args.fix or (),
            use_gpu=args.gpu,
            fmax_ev_a=args.fmax,
            max_steps=args.steps,
        )

    pending_writes: list[tuple[Path, str]] = []
    if args.output:
        frames = [
            (
                pt_cluster,
                {
                    "tier": summary.tier_name,
                    "scan_r_a": r_val,
                    "energy_hartree": e_val,
                    "rel_kj_mol": rel_kj,
                },
            )
            for (r_val, e_val, pt_cluster), rel_kj in zip(
                summary.points, summary.relative_kj_mol, strict=True
            )
        ]
        pending_writes.append((Path(args.output), dump_xyz_frames(frames)))

    if args.crest_out:
        crest_payload = (
            summary.crest.to_extxyz(
                info={
                    "tier": summary.tier_name,
                    "crest_r_a": summary.crest_distance_a,
                    "energy_hartree": summary.points[summary.peak_index][1],
                    "rel_kj_mol": summary.crest_barrier_kj_mol,
                    "interior_crest": summary.has_interior_crest,
                }
            )
            + "\n"
        )
        pending_writes.append((Path(args.crest_out), crest_payload))

    if pending_writes:
        _atomic_write_batch(pending_writes)

    if args.json:
        _print_json(
            {
                "tier": summary.tier_name,
                "atom_i": summary.atom_i,
                "atom_j": summary.atom_j,
                "label_i": summary.label_i,
                "label_j": summary.label_j,
                "peak_index": summary.peak_index,
                "has_interior_crest": summary.has_interior_crest,
                "crest_distance_a": summary.crest_distance_a,
                "crest_barrier_kj_mol": summary.crest_barrier_kj_mol,
                "output": str(args.output) if args.output else None,
                "crest_out": str(args.crest_out) if args.crest_out else None,
                "points": [
                    {
                        "distance_a": r_val,
                        "energy_hartree": e_val,
                        "relative_kj_mol": rel_kj,
                    }
                    for (r_val, e_val, _), rel_kj in zip(
                        summary.points, summary.relative_kj_mol, strict=True
                    )
                ],
            }
        )
        return 0

    print(
        f"[{summary.tier_name}] Relaxed scan r({summary.label_i} - {summary.label_j}) "
        f"({len(summary.points)} points)"
    )
    for idx, ((r_val, e_val, _), rel_kj) in enumerate(
        zip(summary.points, summary.relative_kj_mol, strict=True)
    ):
        marker = " <-- peak" if idx == summary.peak_index else ""
        print(
            f"  r = {r_val:6.3f} A | E = {e_val:14.8f} Eh | "
            f"dE = {rel_kj:+8.2f} kJ/mol{marker}"
        )
    crest_kind = (
        "INTERIOR CREST"
        if summary.has_interior_crest
        else "BOUNDARY MAX (no interior crest)"
    )
    print(
        f"  Result: {crest_kind} at r = {summary.crest_distance_a:.3f} A "
        f"(dE = {summary.crest_barrier_kj_mol:+.2f} kJ/mol)"
    )
    if args.output:
        print(f"  Scan frames written to {args.output}")
    if args.crest_out:
        print(f"  Peak structure written to {args.crest_out}")
    return 0


def _cmd_ts(args: argparse.Namespace) -> int:
    from quarry.clusters import Cluster
    from quarry.inspect import analyze_imaginary_modes, format_frequency_report
    from quarry.tiers import resolve_tier, tier_find_ts, tier_frequencies
    from quarry.ts import _require_single_imaginary_mode

    if bool(args.from_xyz) != bool(args.to_xyz):
        raise ValueError("--from and --to must be provided together")

    guess = Cluster.load(args.input)
    endpoints: tuple[Cluster, Cluster] | None = None
    if args.from_xyz and args.to_xyz:
        endpoints = (Cluster.load(args.from_xyz), Cluster.load(args.to_xyz))

    active_list: list[str] | None = None
    if args.active:
        active_list = [tok.strip() for tok in args.active.split(",") if tok.strip()]

    internal_opt: bool | None = None
    if args.internal:
        internal_opt = True
    elif args.cartesian:
        internal_opt = False

    spec = resolve_tier(args.tier, use_gpu=args.gpu)
    ts_backends = {spec.kind}
    if args.delta is not None:
        ts_backends.add(resolve_tier(args.delta, use_gpu=args.gpu).kind)
    if args.seed_tier is not None:
        ts_backends.add(resolve_tier(args.seed_tier, use_gpu=args.gpu).kind)

    freq = None
    with (
        _solver_output_context(json_mode=args.json),
        _gpu_runtime_context(
            enabled=args.gpu,
            owner="quarry-ts",
            gpu_mem_gb=args.gpu_mem_gb,
            backend_kinds=ts_backends,
        ),
    ):
        ts_cluster, receipt = tier_find_ts(
            guess,
            spec,
            use_gpu=args.gpu,
            delta_from=args.delta,
            seed_tier=args.seed_tier,
            mode_endpoints=endpoints,
            active=active_list,
            internal=internal_opt,
            fmax_ev_a=args.fmax,
            max_steps=args.steps,
            trajectory=args.trajectory,
        )
        if args.verify:
            freq = tier_frequencies(ts_cluster, spec, use_gpu=args.gpu)
            _require_single_imaginary_mode(
                freq, name=ts_cluster.name, noise_floor_cm=args.noise_floor_cm
            )

    save_info: dict[str, str | int | float | bool] = {
        "tier": spec.name,
        "physical_fmax_ev_a": float(receipt["physical_fmax_ev_a"]),
    }
    if "final_energy_hartree" in receipt:
        save_info["energy_hartree"] = float(receipt["final_energy_hartree"])
    if freq is not None and freq.n_imaginary:
        save_info["imag_cm"] = float(freq.imaginary_cm[-1])

    saved = ts_cluster.save(args.output, info=save_info)

    if args.json:
        payload: dict[str, Any] = {
            "output": str(saved),
            "receipt": receipt,
            "structural_hash": ts_cluster.structural_hash(),
        }
        if freq is not None:
            payload["verified"] = True
            payload["imaginary_modes"] = [
                b.to_dict() for b in analyze_imaginary_modes(ts_cluster, freq)
            ]
        _print_json(payload)
        return 0

    e_str = (
        f"E = {float(receipt['final_energy_hartree']):.8f} Eh | "
        if "final_energy_hartree" in receipt
        else ""
    )
    print(
        f"[{spec.name}] Converged saddle -> {saved} | "
        f"{e_str}physical fmax = {float(receipt['physical_fmax_ev_a']):.4f} eV/A"
    )
    if freq is not None:
        print(format_frequency_report(ts_cluster, freq))
    return 0


def _cmd_modes(args: argparse.Namespace) -> int:
    from quarry.clusters import Cluster, dump_xyz_frames, sanitize_terminal_text
    from quarry.inspect import (
        analyze_imaginary_modes,
        format_frequency_report,
        mode_oscillation_frames,
    )
    from quarry.tiers import resolve_tier, tier_frequencies

    cluster = Cluster.load(args.input)
    spec = resolve_tier(args.tier, use_gpu=args.gpu)

    with (
        _solver_output_context(json_mode=args.json),
        _gpu_runtime_context(
            enabled=args.gpu,
            owner="quarry-modes",
            gpu_mem_gb=args.gpu_mem_gb,
            backend_kinds={spec.kind},
        ),
    ):
        freq = tier_frequencies(
            cluster,
            spec,
            use_gpu=args.gpu,
            method=args.method,
            step_bohr=args.step_bohr,
        )

    breakdowns = analyze_imaginary_modes(cluster, freq)

    if args.anim_out:
        if freq.n_imaginary == 0:
            raise RuntimeError(
                f"{sanitize_terminal_text(cluster.name)} has 0 imaginary modes; "
                "cannot export --anim-out"
            )
        modes_desc = (
            list(reversed(freq.imaginary_modes))
            if freq.imaginary_modes is not None
            else ([freq.imaginary_mode] if freq.imaginary_mode is not None else [])
        )
        nus_desc = list(reversed(freq.imaginary_cm.tolist()))
        if not (0 <= args.mode_index < len(modes_desc)):
            raise IndexError(
                f"--mode-index {args.mode_index} out of range for "
                f"{len(modes_desc)} imaginary modes"
            )
        selected_vec = modes_desc[args.mode_index]
        if selected_vec is None:
            raise RuntimeError("selected imaginary mode vector is unavailable")
        frames = mode_oscillation_frames(
            cluster,
            selected_vec,
            amplitude_a=args.amplitude,
            n_frames=args.frames,
            wavenumber_cm=float(nus_desc[args.mode_index]),
            imaginary=True,
        )
        dump_xyz_frames(frames, args.anim_out)

    if args.json:
        _print_json(
            {
                "name": cluster.name,
                "tier": spec.name,
                "phva": bool(cluster.frozen_indices),
                "electronic_hartree": freq.electronic_hartree,
                "n_imaginary": freq.n_imaginary,
                "imaginary_cm": [
                    float(v) for v in reversed(freq.imaginary_cm.tolist())
                ],
                "real_cm": [float(v) for v in freq.frequencies_cm.tolist()],
                "imaginary_breakdowns": [b.to_dict() for b in breakdowns],
                "anim_out": str(args.anim_out) if args.anim_out else None,
            }
        )
        return 0

    print(format_frequency_report(cluster, freq))
    if args.anim_out:
        print(f"  Animation written to {args.anim_out} ({args.frames} frames)")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="quarry",
        description=(
            "Ad-hoc cluster building, two-speed tier execution, "
            "and chemical inspection."
        ),
    )
    sub = parser.add_subparsers(dest="command", required=True)

    # quarry tiers
    p_tiers = sub.add_parser("tiers", help="list built-in MLIP and DFT tiers")
    _add_runtime_flags(p_tiers, with_gpu=False)
    p_tiers.set_defaults(handler=_cmd_tiers)

    # quarry lease
    p_lease = sub.add_parser("lease", help="check shared workstation GPU lane")
    _add_runtime_flags(p_lease, with_gpu=False)
    p_lease.set_defaults(handler=_cmd_lease)

    # quarry build
    p_build = sub.add_parser(
        "build", help="build benchmark or crystallographic Extended-XYZ clusters"
    )
    p_build.add_argument(
        "preset",
        nargs="?",
        help=(
            "benchmark preset (e.g. disilicate, aluminosilicate-dimer, "
            "water, silicic-acid)"
        ),
    )
    p_build.add_argument("--deck", help="petra TOML deck for crystallographic cut")
    p_build.add_argument("--site", help="deck site kind (Al, Si, Oss, Osa, Oaa)")
    p_build.add_argument(
        "--center-site", type=int, help="specific unit-cell site index"
    )
    p_build.add_argument(
        "--shells", type=int, default=2, help="metal shells (default: 2)"
    )
    p_build.add_argument("--intact", type=int, help="requested intact bridge count")
    p_build.add_argument("--charge", type=int, default=0, help="target crystal charge")
    p_build.add_argument(
        "--attack",
        choices=["water", "hydronium", "hydroxide"],
        help="position an attacking species onto the reactive center",
    )
    p_build.add_argument(
        "--mode",
        choices=["flank", "backside"],
        default="flank",
        help="dimer attack orientation (default: flank)",
    )
    p_build.add_argument(
        "--approach",
        type=float,
        default=3.2,
        help="initial attacker approach distance in Angstrom (default: 3.2)",
    )
    p_build.add_argument(
        "--role",
        action="append",
        help="add or override semantic role 'INDEX=NAME' (repeatable)",
    )
    p_build.add_argument(
        "-o", "--output", help="write Extended-XYZ file (default: stdout)"
    )
    _add_runtime_flags(p_build, with_gpu=False)
    p_build.set_defaults(handler=_cmd_build)

    # quarry tag
    p_tag = sub.add_parser(
        "tag",
        help="annotate any XYZ/Extended-XYZ with roles, charge, spin, or frozen atoms",
    )
    p_tag.add_argument("input", help="input .xyz / .extxyz file")
    p_tag.add_argument(
        "role",
        nargs="*",
        help="role assignments 'INDEX=ROLE_NAME' (e.g. 0=Obr 1=Si_atk)",
    )
    p_tag.add_argument(
        "-o", "--output", help="output path (default: update input in-place)"
    )
    p_tag.add_argument("--name", help="set cluster name")
    p_tag.add_argument("--charge", type=int, help="set formal charge")
    p_tag.add_argument("--spin", type=int, help="set 2S spin")
    p_tag.add_argument(
        "--freeze",
        help=(
            "comma-separated 0-based atom indices/ranges to freeze "
            "(e.g. '0,2,8-14', or '' to clear)"
        ),
    )
    p_tag.add_argument("--note", help="set note metadata")
    p_tag.add_argument(
        "--clear-roles",
        action="store_true",
        help="discard existing roles before applying new assignments",
    )
    _add_runtime_flags(p_tag, with_gpu=False)
    p_tag.set_defaults(handler=_cmd_tag)

    # quarry inspect
    p_inspect = sub.add_parser(
        "inspect", help="summarize cluster metadata, roles, bonds, and proton owners"
    )
    p_inspect.add_argument("input", help="input .xyz / .extxyz file")
    _add_runtime_flags(p_inspect, with_gpu=False)
    p_inspect.set_defaults(handler=_cmd_inspect)

    # quarry diff
    p_diff = sub.add_parser(
        "diff",
        help=(
            "compare two geometries (formed/broken bonds, "
            "proton transfers, shell drift)"
        ),
    )
    p_diff.add_argument("file_a", help="starting .xyz / .extxyz structure")
    p_diff.add_argument("file_b", help="ending .xyz / .extxyz structure")
    p_diff.add_argument(
        "--top",
        type=int,
        default=8,
        help="number of largest local distance changes to list (default: 8)",
    )
    _add_runtime_flags(p_diff, with_gpu=False)
    p_diff.set_defaults(handler=_cmd_diff)

    # quarry sp
    p_sp = sub.add_parser("sp", help="evaluate single-point energy and movable forces")
    p_sp.add_argument("input", help="input .xyz / .extxyz file")
    p_sp.add_argument(
        "--tier", default="survey", help="tier preset or xc/basis (default: survey)"
    )
    _add_runtime_flags(p_sp, with_gpu=True)
    p_sp.set_defaults(handler=_cmd_sp)

    # quarry opt
    p_opt = sub.add_parser(
        "opt", help="relax geometry (with optional role/index fixed distances)"
    )
    p_opt.add_argument("input", help="input .xyz / .extxyz file")
    p_opt.add_argument("-o", "--output", required=True, help="output .extxyz path")
    p_opt.add_argument(
        "--tier", default="survey", help="tier preset or xc/basis (default: survey)"
    )
    p_opt.add_argument(
        "--fix",
        action="append",
        help="hold distance 'ATOM_I:ATOM_J=DIST_A' by role or index (repeatable)",
    )
    p_opt.add_argument(
        "--fmax", type=float, default=0.05, help="force threshold in eV/A"
    )
    p_opt.add_argument(
        "--steps", type=int, default=150, help="maximum optimization steps"
    )
    _add_runtime_flags(p_opt, with_gpu=True)
    p_opt.set_defaults(handler=_cmd_opt)

    # quarry scan
    p_scan = sub.add_parser(
        "scan", help="run a 1D relaxed distance scan using role names or atom indices"
    )
    p_scan.add_argument("input", help="starting .xyz / .extxyz file")
    p_scan.add_argument("atom_i", help="first atom index or role (e.g. Si_atk)")
    p_scan.add_argument("atom_j", help="second atom index or role (e.g. Ow)")
    p_scan.add_argument("--distances", help="comma-separated distances in Angstrom")
    p_scan.add_argument("--start", type=float, help="starting distance in Angstrom")
    p_scan.add_argument("--stop", type=float, help="ending distance in Angstrom")
    p_scan.add_argument("--num", type=int, help="number of evenly spaced scan points")
    p_scan.add_argument(
        "--fix",
        action="append",
        help="additional fixed distance 'ATOM_A:ATOM_B=DIST_A' (repeatable)",
    )
    p_scan.add_argument("-o", "--output", help="write multi-frame scan .extxyz")
    p_scan.add_argument("--crest-out", help="write highest-energy crest .extxyz")
    p_scan.add_argument(
        "--tier", default="survey", help="tier preset or xc/basis (default: survey)"
    )
    p_scan.add_argument(
        "--fmax", type=float, default=0.05, help="force threshold in eV/A"
    )
    p_scan.add_argument(
        "--steps", type=int, default=150, help="max steps per scan point"
    )
    _add_runtime_flags(p_scan, with_gpu=True)
    p_scan.set_defaults(handler=_cmd_scan)

    # quarry ts
    p_ts = sub.add_parser(
        "ts",
        help=(
            "first-order saddle search (OrbMol prototyping, "
            "seed-tier, or Delta-Sella DFT)"
        ),
    )
    p_ts.add_argument("input", help="saddle guess .xyz / .extxyz file")
    p_ts.add_argument("-o", "--output", required=True, help="output TS .extxyz path")
    p_ts.add_argument("--tier", default="survey", help="target tier preset or xc/basis")
    p_ts.add_argument(
        "--delta", help="baseline tier for online GP Delta-Sella (e.g. orbmol)"
    )
    p_ts.add_argument(
        "--seed-tier", help="fast tier to pre-converge saddle before target tier"
    )
    p_ts.add_argument(
        "--from", dest="from_xyz", help="reactant/intermediate .xyz for directed mode"
    )
    p_ts.add_argument("--to", dest="to_xyz", help="product .xyz for directed mode")
    p_ts.add_argument(
        "--active",
        help=(
            "comma-separated active-subspace roles or indices "
            "(e.g. 'Obr,Si_atk,Ow,Hw1')"
        ),
    )
    coord_group = p_ts.add_mutually_exclusive_group()
    coord_group.add_argument(
        "--internal", action="store_true", help="force Sella internal coordinates"
    )
    coord_group.add_argument(
        "--cartesian", action="store_true", help="force Sella Cartesian coordinates"
    )
    p_ts.add_argument(
        "--fmax", type=float, default=0.02, help="saddle force tolerance in eV/A"
    )
    p_ts.add_argument(
        "--steps", type=int, default=200, help="max Sella steps / DFT budget"
    )
    p_ts.add_argument("--trajectory", help="optional ASE .traj path")
    p_ts.add_argument(
        "--verify",
        action="store_true",
        help="compute harmonic/PHVA Hessian and require 1 imaginary mode",
    )
    p_ts.add_argument(
        "--noise-floor-cm",
        type=float,
        default=0.0,
        help="ignore soft imaginary modes <= threshold during --verify (default: 0.0)",
    )
    _add_runtime_flags(p_ts, with_gpu=True)
    p_ts.set_defaults(handler=_cmd_ts)

    # quarry modes
    p_modes = sub.add_parser(
        "modes",
        help=(
            "compute harmonic/PHVA frequencies, decompose imaginary stretches, "
            "and animate modes"
        ),
    )
    p_modes.add_argument("input", help="input .xyz / .extxyz file")
    p_modes.add_argument(
        "--tier", default="survey", help="tier preset or xc/basis (default: survey)"
    )
    p_modes.add_argument(
        "--method",
        choices=["auto", "analytic", "fd"],
        default="auto",
        help="Hessian evaluation method (default: auto)",
    )
    p_modes.add_argument(
        "--step-bohr",
        type=float,
        default=1e-3,
        help="central finite-difference displacement in Bohr (default: 1e-3)",
    )
    p_modes.add_argument(
        "--anim-out",
        help="export multi-frame oscillation .extxyz for an imaginary mode",
    )
    p_modes.add_argument(
        "--mode-index",
        type=int,
        default=0,
        help="0-based imaginary mode rank (0 = largest magnitude; default: 0)",
    )
    p_modes.add_argument(
        "--amplitude",
        type=float,
        default=0.35,
        help="max single-atom animation displacement in Angstrom (default: 0.35)",
    )
    p_modes.add_argument(
        "--frames", type=int, default=21, help="animation frame count (default: 21)"
    )
    _add_runtime_flags(p_modes, with_gpu=True)
    p_modes.set_defaults(handler=_cmd_modes)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.threads < 1:
        parser.error("--threads must be at least 1")
    if args.nice < 0 and getattr(__import__("os"), "geteuid", lambda: 1)() != 0:
        parser.error("negative --nice requires root")

    # Enforce thread limits BEFORE importing NumPy/PySCF inside handlers.
    enforce(threads=args.threads, niceness=args.nice)
    try:
        with _optional_log_tee(args.log):
            return int(args.handler(args))
    except GpuLeaseBusy as exc:
        print(str(exc), file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
