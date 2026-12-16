"""Chemical structure inspection, geometric diffing, and normal-mode analysis.

Answers the two questions that come up constantly during ad-hoc reaction
exploration without writing one-off scripts:

1. **What actually changed between two geometries?** (``diff_clusters``)
   Formed/broken covalent bonds, formed/broken hydrogen bonds, **proton-owner
   transfers** (``H52: O27 -> O32``), top active-site distance changes, movable
   RMSD, and frozen-shell drift.
2. **What motion does an imaginary or soft vibrational mode represent?**
   (``decompose_mode``, ``analyze_frequency_modes``, ``mode_oscillation_frames``)
   Projects Cartesian eigenvectors onto per-atom weights and internal bond
   stretches, flags whether a mode is localized on tagged reactive roles vs.
   spectator atoms, and exports smooth multi-frame Extended-XYZ vibrations.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import Any

import numpy as np

from quarry.clusters import Cluster, sanitize_terminal_text
from quarry.pipeline import BOHR_TO_ANGSTROM, FrequencyResult

_HBOND_ELEMENTS = frozenset({"O", "N", "F"})


def _covalent_radius_a(symbol: str) -> float:
    from pyscf.data import elements, radii

    z = elements.charge(symbol)
    if 0 < z < len(radii.COVALENT):
        return float(radii.COVALENT[z]) * BOHR_TO_ANGSTROM
    return 1.50


def detect_covalent_bonds(
    cluster: Cluster,
    *,
    cov_scale: float = 1.25,
    min_dist_a: float = 0.40,
) -> dict[tuple[int, int], float]:
    """Return ``{(i, j): dist_a}`` for covalently bonded pairs (``i < j``)."""
    if not np.all(np.isfinite(cluster.coords)):
        raise ValueError("detect_covalent_bonds requires finite coordinates")
    if cov_scale <= 0.0 or not math.isfinite(cov_scale):
        raise ValueError("cov_scale must be finite and positive")

    n = len(cluster.symbols)
    rad = np.array([_covalent_radius_a(s) for s in cluster.symbols], dtype=float)
    bonds: dict[tuple[int, int], float] = {}
    for i in range(n):
        for j in range(i + 1, n):
            dist = float(np.linalg.norm(cluster.coords[j] - cluster.coords[i]))
            cutoff = cov_scale * (rad[i] + rad[j])
            if min_dist_a <= dist <= cutoff:
                bonds[(i, j)] = dist
    return bonds


@dataclass(frozen=True)
class ProtonOwnership:
    """Nearest heavy-atom assignment for one hydrogen atom."""

    h_index: int
    h_label: str
    owner_index: int | None
    owner_label: str | None
    nearest_heavy_index: int | None
    nearest_heavy_label: str | None
    distance_a: float | None


def proton_owners(
    cluster: Cluster, *, max_owner_bond_a: float = 1.35
) -> dict[int, ProtonOwnership]:
    """Assign each ``H`` atom to its nearest heavy atom within ``max_owner_bond_a``."""
    if not np.all(np.isfinite(cluster.coords)):
        raise ValueError("proton_owners requires finite coordinates")
    if not math.isfinite(max_owner_bond_a) or max_owner_bond_a <= 0.0:
        raise ValueError("max_owner_bond_a must be finite and positive")

    heavy = [i for i, sym in enumerate(cluster.symbols) if sym != "H"]
    owners: dict[int, ProtonOwnership] = {}
    for h_idx, sym in enumerate(cluster.symbols):
        if sym != "H":
            continue
        if not heavy:
            owners[h_idx] = ProtonOwnership(
                h_index=h_idx,
                h_label=cluster.atom_label(h_idx),
                owner_index=None,
                owner_label=None,
                nearest_heavy_index=None,
                nearest_heavy_label=None,
                distance_a=None,
            )
            continue
        dists = [
            (float(np.linalg.norm(cluster.coords[h_idx] - cluster.coords[m])), m)
            for m in heavy
        ]
        min_dist, nearest_idx = min(dists, key=lambda item: item[0])
        nearest_label = cluster.atom_label(nearest_idx)
        if min_dist <= max_owner_bond_a:
            owners[h_idx] = ProtonOwnership(
                h_index=h_idx,
                h_label=cluster.atom_label(h_idx),
                owner_index=nearest_idx,
                owner_label=nearest_label,
                nearest_heavy_index=nearest_idx,
                nearest_heavy_label=nearest_label,
                distance_a=min_dist,
            )
        else:
            owners[h_idx] = ProtonOwnership(
                h_index=h_idx,
                h_label=cluster.atom_label(h_idx),
                owner_index=None,
                owner_label=None,
                nearest_heavy_index=nearest_idx,
                nearest_heavy_label=nearest_label,
                distance_a=min_dist,
            )
    return owners


@dataclass(frozen=True)
class HydrogenBond:
    """Directed ``Donor-H...Acceptor`` hydrogen bond."""

    donor_index: int
    h_index: int
    acceptor_index: int
    donor_label: str
    h_label: str
    acceptor_label: str
    h_acceptor_a: float
    donor_acceptor_a: float
    angle_deg: float


def detect_hbonds(
    cluster: Cluster,
    *,
    max_h_acceptor_a: float = 2.45,
    min_angle_deg: float = 120.0,
    max_owner_bond_a: float = 1.35,
) -> dict[tuple[int, int, int], HydrogenBond]:
    """Detect directed ``D-H...A`` hydrogen bonds (``D, A in {O, N, F}``)."""
    owners = proton_owners(cluster, max_owner_bond_a=max_owner_bond_a)
    covalent = detect_covalent_bonds(cluster)
    acceptors = [i for i, sym in enumerate(cluster.symbols) if sym in _HBOND_ELEMENTS]
    hbonds: dict[tuple[int, int, int], HydrogenBond] = {}
    for h_idx, own in owners.items():
        donor = own.owner_index
        if donor is None or cluster.symbols[donor] not in _HBOND_ELEMENTS:
            continue
        vec_hd = cluster.coords[donor] - cluster.coords[h_idx]
        norm_hd = float(np.linalg.norm(vec_hd))
        if norm_hd < 1e-12:
            continue
        for acc in acceptors:
            if acc == donor:
                continue
            cov_key = (h_idx, acc) if h_idx < acc else (acc, h_idx)
            if cov_key in covalent:
                continue
            vec_ha = cluster.coords[acc] - cluster.coords[h_idx]
            r_ha = float(np.linalg.norm(vec_ha))
            if not (max_owner_bond_a < r_ha <= max_h_acceptor_a):
                continue
            cos_theta = float(np.dot(vec_hd, vec_ha) / (norm_hd * r_ha))
            cos_theta = max(-1.0, min(1.0, cos_theta))
            angle = math.degrees(math.acos(cos_theta))
            if angle >= min_angle_deg:
                r_da = float(
                    np.linalg.norm(cluster.coords[acc] - cluster.coords[donor])
                )
                key = (donor, h_idx, acc)
                hbonds[key] = HydrogenBond(
                    donor_index=donor,
                    h_index=h_idx,
                    acceptor_index=acc,
                    donor_label=cluster.atom_label(donor),
                    h_label=cluster.atom_label(h_idx),
                    acceptor_label=cluster.atom_label(acc),
                    h_acceptor_a=r_ha,
                    donor_acceptor_a=r_da,
                    angle_deg=angle,
                )
    return hbonds


@dataclass(frozen=True)
class BondDelta:
    """Distance change between one atom pair across two structures."""

    atom_i: int
    atom_j: int
    label_i: str
    label_j: str
    dist_a_start: float
    dist_a_end: float
    delta_a: float


@dataclass(frozen=True)
class ProtonTransfer:
    """Change in heavy-atom ownership for one hydrogen atom."""

    h_index: int
    h_label: str
    old_owner: int | None
    old_owner_label: str
    old_dist_a: float | None
    new_owner: int | None
    new_owner_label: str
    new_dist_a: float | None


@dataclass(frozen=True)
class ClusterDiff:
    """Structured chemical and geometric comparison between two clusters."""

    name_a: str
    name_b: str
    n_atoms: int
    charge_a: int
    charge_b: int
    spin_a: int
    spin_b: int
    frozen_sets_match: bool
    n_frozen: int
    max_frozen_drift_a: float
    movable_rmsd_a: float
    max_movable_disp_a: float
    max_movable_atom_label: str | None
    formed_bonds: list[BondDelta]
    broken_bonds: list[BondDelta]
    formed_hbonds: list[HydrogenBond]
    broken_hbonds: list[HydrogenBond]
    proton_transfers: list[ProtonTransfer]
    top_distance_changes: list[BondDelta]

    def to_dict(self) -> dict[str, Any]:
        return {
            "name_a": self.name_a,
            "name_b": self.name_b,
            "n_atoms": self.n_atoms,
            "charge_a": self.charge_a,
            "charge_b": self.charge_b,
            "spin_a": self.spin_a,
            "spin_b": self.spin_b,
            "frozen_sets_match": self.frozen_sets_match,
            "n_frozen": self.n_frozen,
            "max_frozen_drift_a": self.max_frozen_drift_a,
            "movable_rmsd_a": self.movable_rmsd_a,
            "max_movable_disp_a": self.max_movable_disp_a,
            "max_movable_atom_label": self.max_movable_atom_label,
            "formed_bonds": [
                {
                    "atom_i": b.atom_i,
                    "atom_j": b.atom_j,
                    "label_i": b.label_i,
                    "label_j": b.label_j,
                    "dist_a_start": b.dist_a_start,
                    "dist_a_end": b.dist_a_end,
                    "delta_a": b.delta_a,
                }
                for b in self.formed_bonds
            ],
            "broken_bonds": [
                {
                    "atom_i": b.atom_i,
                    "atom_j": b.atom_j,
                    "label_i": b.label_i,
                    "label_j": b.label_j,
                    "dist_a_start": b.dist_a_start,
                    "dist_a_end": b.dist_a_end,
                    "delta_a": b.delta_a,
                }
                for b in self.broken_bonds
            ],
            "formed_hbonds": [
                {
                    "donor_index": hb.donor_index,
                    "h_index": hb.h_index,
                    "acceptor_index": hb.acceptor_index,
                    "donor_label": hb.donor_label,
                    "h_label": hb.h_label,
                    "acceptor_label": hb.acceptor_label,
                    "h_acceptor_a": hb.h_acceptor_a,
                    "donor_acceptor_a": hb.donor_acceptor_a,
                    "angle_deg": hb.angle_deg,
                }
                for hb in self.formed_hbonds
            ],
            "broken_hbonds": [
                {
                    "donor_index": hb.donor_index,
                    "h_index": hb.h_index,
                    "acceptor_index": hb.acceptor_index,
                    "donor_label": hb.donor_label,
                    "h_label": hb.h_label,
                    "acceptor_label": hb.acceptor_label,
                    "h_acceptor_a": hb.h_acceptor_a,
                    "donor_acceptor_a": hb.donor_acceptor_a,
                    "angle_deg": hb.angle_deg,
                }
                for hb in self.broken_hbonds
            ],
            "proton_transfers": [
                {
                    "h_index": p.h_index,
                    "h_label": p.h_label,
                    "old_owner": p.old_owner,
                    "old_owner_label": p.old_owner_label,
                    "old_dist_a": p.old_dist_a,
                    "new_owner": p.new_owner,
                    "new_owner_label": p.new_owner_label,
                    "new_dist_a": p.new_dist_a,
                }
                for p in self.proton_transfers
            ],
            "top_distance_changes": [
                {
                    "atom_i": d.atom_i,
                    "atom_j": d.atom_j,
                    "label_i": d.label_i,
                    "label_j": d.label_j,
                    "dist_a_start": d.dist_a_start,
                    "dist_a_end": d.dist_a_end,
                    "delta_a": d.delta_a,
                }
                for d in self.top_distance_changes
            ],
        }


def _shared_label(a: Cluster, b: Cluster, index: int) -> str:
    role = a.roles.get(index) or b.roles.get(index)
    sym = a.symbols[index]
    return f"{sym}{index}({role})" if role else f"{sym}{index}"


def diff_clusters(
    a: Cluster,
    b: Cluster,
    *,
    cov_scale: float = 1.25,
    max_owner_bond_a: float = 1.35,
    local_cutoff_a: float = 3.60,
    top_n: int = 8,
) -> ClusterDiff:
    """Compare two atom-matched structures chemically and geometrically."""
    if len(a.symbols) != len(b.symbols):
        raise ValueError(
            f"atom count mismatch: {a.name} has {len(a.symbols)}, "
            f"{b.name} has {len(b.symbols)}"
        )
    if a.symbols != b.symbols:
        mismatch = next(
            i
            for i, (sa, sb) in enumerate(zip(a.symbols, b.symbols, strict=True))
            if sa != sb
        )
        raise ValueError(
            f"atom order mismatch at index {mismatch}: "
            f"{a.symbols[mismatch]} vs {b.symbols[mismatch]}"
        )
    if not (np.all(np.isfinite(a.coords)) and np.all(np.isfinite(b.coords))):
        raise ValueError("diff_clusters requires finite coordinates")
    if top_n <= 0:
        raise ValueError("top_n must be positive")

    n = len(a.symbols)
    frozen_a = set(a.frozen_indices)
    frozen_b = set(b.frozen_indices)
    frozen_match = frozen_a == frozen_b
    shared_frozen = sorted(frozen_a & frozen_b)
    movable = [i for i in range(n) if i not in shared_frozen]

    atom_disps = np.linalg.norm(b.coords - a.coords, axis=1)
    max_frozen_drift = (
        float(np.max(atom_disps[shared_frozen])) if shared_frozen else 0.0
    )
    if movable:
        mov_disps = atom_disps[movable]
        movable_rmsd = float(np.sqrt(np.mean(mov_disps**2)))
        best_rel = int(np.argmax(mov_disps))
        max_mov_disp = float(mov_disps[best_rel])
        max_mov_label: str | None = _shared_label(a, b, movable[best_rel])
    else:
        movable_rmsd = 0.0
        max_mov_disp = 0.0
        max_mov_label = None

    bonds_a = detect_covalent_bonds(a, cov_scale=cov_scale)
    bonds_b = detect_covalent_bonds(b, cov_scale=cov_scale)

    def _make_delta(i: int, j: int) -> BondDelta:
        ra = float(np.linalg.norm(a.coords[j] - a.coords[i]))
        rb = float(np.linalg.norm(b.coords[j] - b.coords[i]))
        return BondDelta(
            atom_i=i,
            atom_j=j,
            label_i=_shared_label(a, b, i),
            label_j=_shared_label(a, b, j),
            dist_a_start=ra,
            dist_a_end=rb,
            delta_a=rb - ra,
        )

    formed_bonds = [_make_delta(i, j) for (i, j) in sorted(set(bonds_b) - set(bonds_a))]
    broken_bonds = [_make_delta(i, j) for (i, j) in sorted(set(bonds_a) - set(bonds_b))]

    hb_a = detect_hbonds(a, max_owner_bond_a=max_owner_bond_a)
    hb_b = detect_hbonds(b, max_owner_bond_a=max_owner_bond_a)
    formed_hbonds = [hb_b[k] for k in sorted(set(hb_b) - set(hb_a))]
    broken_hbonds = [hb_a[k] for k in sorted(set(hb_a) - set(hb_b))]

    own_a = proton_owners(a, max_owner_bond_a=max_owner_bond_a)
    own_b = proton_owners(b, max_owner_bond_a=max_owner_bond_a)
    transfers: list[ProtonTransfer] = []
    for h_idx in sorted(own_a):
        oa = own_a[h_idx]
        ob = own_b[h_idx]
        if oa.owner_index != ob.owner_index:
            old_lbl = (
                _shared_label(a, b, oa.owner_index)
                if oa.owner_index is not None
                else "unowned"
            )
            new_lbl = (
                _shared_label(a, b, ob.owner_index)
                if ob.owner_index is not None
                else "unowned"
            )
            transfers.append(
                ProtonTransfer(
                    h_index=h_idx,
                    h_label=_shared_label(a, b, h_idx),
                    old_owner=oa.owner_index,
                    old_owner_label=old_lbl,
                    old_dist_a=oa.distance_a,
                    new_owner=ob.owner_index,
                    new_owner_label=new_lbl,
                    new_dist_a=ob.distance_a,
                )
            )

    local_deltas: list[BondDelta] = []
    all_deltas: list[BondDelta] = []
    for i in range(n):
        for j in range(i + 1, n):
            if i in shared_frozen and j in shared_frozen:
                continue
            bd = _make_delta(i, j)
            all_deltas.append(bd)
            if min(bd.dist_a_start, bd.dist_a_end) <= local_cutoff_a:
                local_deltas.append(bd)
    pool = local_deltas if local_deltas else all_deltas
    pool.sort(key=lambda item: abs(item.delta_a), reverse=True)

    return ClusterDiff(
        name_a=a.name,
        name_b=b.name,
        n_atoms=n,
        charge_a=a.charge,
        charge_b=b.charge,
        spin_a=a.spin,
        spin_b=b.spin,
        frozen_sets_match=frozen_match,
        n_frozen=len(shared_frozen),
        max_frozen_drift_a=max_frozen_drift,
        movable_rmsd_a=movable_rmsd,
        max_movable_disp_a=max_mov_disp,
        max_movable_atom_label=max_mov_label,
        formed_bonds=formed_bonds,
        broken_bonds=broken_bonds,
        formed_hbonds=formed_hbonds,
        broken_hbonds=broken_hbonds,
        proton_transfers=transfers,
        top_distance_changes=pool[:top_n],
    )


def format_cluster_diff(diff: ClusterDiff) -> str:
    """Format a :class:`ClusterDiff` into a compact human-readable report."""
    safe_a = sanitize_terminal_text(diff.name_a)
    safe_b = sanitize_terminal_text(diff.name_b)
    lines = [
        f"Diff: {safe_a} -> {safe_b} ({diff.n_atoms} atoms)",
        (
            f"  Movable RMSD: {diff.movable_rmsd_a:.4f} A | "
            f"Max disp: {diff.max_movable_disp_a:.4f} A"
            + (
                f" ({diff.max_movable_atom_label})"
                if diff.max_movable_atom_label
                else ""
            )
        ),
    ]
    if diff.n_frozen or not diff.frozen_sets_match:
        match_tag = "ok" if diff.frozen_sets_match else "MISMATCH"
        lines.append(
            f"  Frozen shell ({diff.n_frozen} atoms, set={match_tag}): "
            f"max drift {diff.max_frozen_drift_a:.2e} A"
        )
    if diff.charge_a != diff.charge_b or diff.spin_a != diff.spin_b:
        lines.append(
            f"  Electronic state changed: q={diff.charge_a}->{diff.charge_b}, "
            f"2S={diff.spin_a}->{diff.spin_b}"
        )

    if diff.formed_bonds:
        lines.append("  Formed covalent bonds:")
        for b in diff.formed_bonds:
            lines.append(
                f"    + {b.label_i} - {b.label_j}: "
                f"{b.dist_a_start:.3f} -> {b.dist_a_end:.3f} A ({b.delta_a:+.3f} A)"
            )
    if diff.broken_bonds:
        lines.append("  Broken covalent bonds:")
        for b in diff.broken_bonds:
            lines.append(
                f"    - {b.label_i} - {b.label_j}: "
                f"{b.dist_a_start:.3f} -> {b.dist_a_end:.3f} A ({b.delta_a:+.3f} A)"
            )
    if diff.proton_transfers:
        lines.append("  Proton-owner changes:")
        for p in diff.proton_transfers:
            d_old = f"{p.old_dist_a:.3f} A" if p.old_dist_a is not None else "n/a"
            d_new = f"{p.new_dist_a:.3f} A" if p.new_dist_a is not None else "n/a"
            lines.append(
                f"    * {p.h_label}: {p.old_owner_label} ({d_old}) -> "
                f"{p.new_owner_label} ({d_new})"
            )
    if diff.formed_hbonds or diff.broken_hbonds:
        lines.append(
            f"  H-bond network: +{len(diff.formed_hbonds)} formed, "
            f"-{len(diff.broken_hbonds)} broken"
        )
    if diff.top_distance_changes:
        lines.append("  Top local distance deltas:")
        for d in diff.top_distance_changes:
            lines.append(
                f"    {d.label_i} .. {d.label_j}: "
                f"{d.dist_a_start:.3f} -> {d.dist_a_end:.3f} A ({d.delta_a:+.3f} A)"
            )
    return "\n".join(lines)


@dataclass(frozen=True)
class StretchContribution:
    """Projection of a normal mode onto one interatomic bond/contact axis."""

    atom_i: int
    atom_j: int
    label_i: str
    label_j: str
    distance_a: float
    signed_projection: float
    weight: float


@dataclass(frozen=True)
class ModeBreakdown:
    """Atom- and internal-stretch decomposition of one normal mode."""

    wavenumber_cm: float
    imaginary: bool
    role_weight_fraction: float
    top_atoms: list[tuple[int, str, float]]
    top_stretches: list[StretchContribution]

    def to_dict(self) -> dict[str, Any]:
        return {
            "wavenumber_cm": self.wavenumber_cm,
            "imaginary": self.imaginary,
            "role_weight_fraction": self.role_weight_fraction,
            "top_atoms": [
                {"atom_index": idx, "label": lbl, "weight": w}
                for idx, lbl, w in self.top_atoms
            ],
            "top_stretches": [
                {
                    "atom_i": s.atom_i,
                    "atom_j": s.atom_j,
                    "label_i": s.label_i,
                    "label_j": s.label_j,
                    "distance_a": s.distance_a,
                    "signed_projection": s.signed_projection,
                    "weight": s.weight,
                }
                for s in self.top_stretches
            ],
        }


def decompose_mode(
    cluster: Cluster,
    mode: np.ndarray,
    *,
    wavenumber_cm: float,
    imaginary: bool = True,
    pair_cutoff_a: float = 3.20,
    top_n: int = 5,
) -> ModeBreakdown:
    """Decompose a ``(N, 3)`` Cartesian mode vector into atom & bond weights."""
    vec = np.asarray(mode, dtype=float)
    if vec.shape != cluster.coords.shape:
        raise ValueError(
            f"mode shape {vec.shape} does not match cluster {cluster.coords.shape}"
        )
    if not (np.all(np.isfinite(vec)) and np.all(np.isfinite(cluster.coords))):
        raise ValueError("decompose_mode requires finite coordinates and mode vector")
    total_sq = float(np.sum(vec * vec))
    if total_sq < 1e-24:
        raise ValueError("mode vector has zero norm")
    if top_n <= 0:
        raise ValueError("top_n must be positive")

    unit_vec = vec / math.sqrt(total_sq)
    atom_weights = np.sum(unit_vec * unit_vec, axis=1)
    role_indices = list(cluster.roles.keys())
    role_fraction = float(np.sum(atom_weights[role_indices])) if role_indices else 0.0

    ranked_atoms = sorted(
        ((i, cluster.atom_label(i), float(atom_weights[i])) for i in range(len(vec))),
        key=lambda item: item[2],
        reverse=True,
    )
    top_atoms = [item for item in ranked_atoms[:top_n] if item[2] > 1e-6]

    n = len(cluster.symbols)
    frozen = set(cluster.frozen_indices)
    raw_stretches: list[tuple[int, int, float, float]] = []
    for i in range(n):
        for j in range(i + 1, n):
            if i in frozen and j in frozen:
                continue
            rij_vec = cluster.coords[j] - cluster.coords[i]
            dist = float(np.linalg.norm(rij_vec))
            if not (1e-6 < dist <= pair_cutoff_a):
                continue
            u_ij = rij_vec / dist
            proj = float(np.dot(u_ij, unit_vec[j] - unit_vec[i]))
            if abs(proj) > 1e-8:
                raw_stretches.append((i, j, dist, proj))

    denom = sum(abs(p) for _, _, _, p in raw_stretches) or 1.0
    stretches = [
        StretchContribution(
            atom_i=i,
            atom_j=j,
            label_i=cluster.atom_label(i),
            label_j=cluster.atom_label(j),
            distance_a=dist,
            signed_projection=proj,
            weight=abs(proj) / denom,
        )
        for i, j, dist, proj in raw_stretches
    ]
    stretches.sort(key=lambda item: abs(item.signed_projection), reverse=True)

    return ModeBreakdown(
        wavenumber_cm=float(wavenumber_cm),
        imaginary=bool(imaginary),
        role_weight_fraction=role_fraction,
        top_atoms=top_atoms,
        top_stretches=stretches[:top_n],
    )


def analyze_imaginary_modes(
    cluster: Cluster,
    freq: FrequencyResult,
    *,
    top_n: int = 5,
) -> list[ModeBreakdown]:
    """Decompose all imaginary modes carried on a :class:`FrequencyResult`."""
    if freq.n_imaginary == 0:
        return []
    modes = freq.imaginary_modes
    if modes is None:
        if freq.n_imaginary == 1 and freq.imaginary_mode is not None:
            modes = freq.imaginary_mode[None, ...]
        else:
            return []
    # FrequencyResult stores imaginary_cm ascending; reverse so largest comes first.
    out: list[ModeBreakdown] = []
    for nu, vec in reversed(list(zip(freq.imaginary_cm, modes, strict=True))):
        out.append(
            decompose_mode(
                cluster,
                vec,
                wavenumber_cm=float(nu),
                imaginary=True,
                top_n=top_n,
            )
        )
    return out


def format_frequency_report(
    cluster: Cluster,
    freq: FrequencyResult,
    *,
    lowest_real_count: int = 6,
    top_n: int = 4,
) -> str:
    """Format imaginary-mode decompositions and lowest real harmonic frequencies."""
    mode_tag = "PHVA (frozen shell)" if cluster.frozen_indices else "Full harmonic"
    safe_name = sanitize_terminal_text(cluster.name)
    lines = [
        f"Frequencies for {safe_name} [{mode_tag}]: "
        f"{freq.n_imaginary} imaginary, {freq.frequencies_cm.size} real",
        f"  Electronic energy: {freq.electronic_hartree:.8f} Eh",
    ]
    breakdowns = analyze_imaginary_modes(cluster, freq, top_n=top_n)
    if breakdowns:
        lines.append("  Imaginary modes:")
        for idx, b in enumerate(breakdowns):
            role_note = (
                f" | tagged-role weight {100.0 * b.role_weight_fraction:.1f}%"
                if cluster.roles
                else ""
            )
            lines.append(f"    [{idx}] {b.wavenumber_cm:.2f}i cm^-1{role_note}")
            atoms_str = ", ".join(
                f"{lbl} ({100.0 * w:.1f}%)" for _, lbl, w in b.top_atoms
            )
            lines.append(f"        Atoms: {atoms_str}")
            if b.top_stretches:
                stretch_str = ", ".join(
                    f"r({s.label_i}-{s.label_j}) {s.signed_projection:+.2f}"
                    for s in b.top_stretches
                )
                lines.append(f"        Stretches: {stretch_str}")
    if freq.frequencies_cm.size:
        low_real = ", ".join(
            f"{v:.1f}" for v in freq.frequencies_cm[: max(1, lowest_real_count)]
        )
        high_real = float(freq.frequencies_cm[-1])
        lines.append(f"  Lowest real (cm^-1): {low_real}  |  Highest: {high_real:.1f}")
    return "\n".join(lines)


def mode_oscillation_frames(
    cluster: Cluster,
    mode: np.ndarray,
    *,
    amplitude_a: float = 0.35,
    n_frames: int = 21,
    wavenumber_cm: float | None = None,
    imaginary: bool = True,
) -> list[tuple[Cluster, dict[str, str | int | float | bool]]]:
    """Generate a full-period sinusoidal animation of a normal mode."""
    if not math.isfinite(amplitude_a) or amplitude_a <= 0.0:
        raise ValueError("amplitude_a must be finite and positive")
    if n_frames < 3:
        raise ValueError("n_frames must be at least 3")

    vec = np.asarray(mode, dtype=float).copy()
    if vec.shape != cluster.coords.shape:
        raise ValueError(
            f"mode shape {vec.shape} does not match cluster {cluster.coords.shape}"
        )
    if not np.all(np.isfinite(vec)):
        raise ValueError("mode contains non-finite displacements")
    if cluster.frozen_indices:
        vec[np.asarray(sorted(cluster.frozen_indices), dtype=int)] = 0.0
    atom_norms = np.linalg.norm(vec, axis=1)
    max_atom_norm = float(np.max(atom_norms)) if atom_norms.size else 0.0
    if max_atom_norm < 1e-12:
        raise ValueError("mode has zero movable displacement")
    scaled = vec * (amplitude_a / max_atom_norm)

    frames: list[tuple[Cluster, dict[str, str | int | float | bool]]] = []
    for k in range(n_frames):
        phase = math.sin(2.0 * math.pi * k / n_frames)
        info: dict[str, str | int | float | bool] = {
            "frame": k,
            "phase": round(phase, 8),
            "imaginary": imaginary,
        }
        if wavenumber_cm is not None:
            info["wavenumber_cm"] = float(wavenumber_cm)
        displaced = replace(
            cluster,
            coords=cluster.coords + phase * scaled,
            name=f"{cluster.name}-mode-f{k:02d}",
        )
        frames.append((displaced, info))
    return frames
