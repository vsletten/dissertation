"""Cluster models per KMC site family and protonation state.

Phase 0/1 scope: the benchmark molecules (Xiao & Lasaga's dimers, their
monomer fragments, and the attacking species) built as clean initial
geometries — the pipeline pre-optimizes everything, so these only need
to be topologically right with sane bond lengths. The crystallographic
builder (terminated, constrained edge clusters cut from kaolinite
coordinates, SURVEY.md §6.2) is Phase 2; the ``frozen_indices``
constraint contract is already part of the dataclass so the pipeline
layer never changes.
"""

from __future__ import annotations

import hashlib
import math
import os
import re
import stat
import tempfile
from collections.abc import Iterable
from dataclasses import dataclass, field, replace
from enum import Enum
from pathlib import Path

import numpy as np

# Initial-guess bond lengths, Angstrom.
R_SI_O = 1.63
R_AL_O = 1.75
R_O_H = 0.96


class SiteFamily(Enum):
    """The KMC state taxonomy (legacy 100s-500s; petra kind names)."""

    AL = 100  # petra kind "Al"
    SI = 200  # petra kind "Si"
    SI_O_SI = 300  # petra kind "Oss"
    SI_O_AL2 = 400  # petra kind "Osa"
    AL_OH_AL = 500  # petra kind "Oaa"


_ROLE_NAME_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_-]*$")
_EXTXYZ_KEY_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
_ELEMENT_SYMBOL_RE = re.compile(r"^[A-Z][a-z]?$")
_RESERVED_EXTXYZ_KEYS = frozenset(
    {"Properties", "name", "charge", "spin", "site_family", "note"}
)
_INTERNAL_EXTRA_KEYS = frozenset({"_default_name"})


def sanitize_terminal_text(text: str) -> str:
    """Escape ASCII/C1 control bytes so untrusted labels cannot spoof terminal text."""
    out: list[str] = []
    for ch in str(text):
        code = ord(ch)
        if code < 32 or 0x7F <= code <= 0x9F:
            out.append(f"\\x{code:02x}")
        else:
            out.append(ch)
    return "".join(out)


def _has_control_chars(text: str) -> bool:
    return any(ord(ch) < 32 or 0x7F <= ord(ch) <= 0x9F for ch in text)


def _atomic_write_batch(items: list[tuple[Path, str]]) -> list[Path]:
    """Atomically stage and commit one or more text files without following symlinks.

    Each target is written to a unique ``mkstemp`` temporary file (``O_CREAT |
    O_EXCL``) in its destination directory so concurrent writers never collide
    and planted symlinks are never followed. When multiple files are committed
    together, pre-existing targets are snapshotted so any mid-commit failure
    rolls back cleanly without leaving partial outputs.
    """
    if not items:
        return []
    staged: list[tuple[Path, Path]] = []
    backups: list[tuple[Path, Path | None]] = []
    committed: list[tuple[Path, Path | None]] = []

    try:
        for dest, payload in items:
            dest.parent.mkdir(parents=True, exist_ok=True)
            existing_mode: int | None = None
            try:
                st = os.lstat(dest)
                if stat.S_ISREG(st.st_mode):
                    existing_mode = stat.S_IMODE(st.st_mode)
            except FileNotFoundError:
                existing_mode = None

            fd, tmp_str = tempfile.mkstemp(
                prefix=f".{dest.name}.",
                suffix=".tmp",
                dir=dest.parent,
            )
            tmp_path = Path(tmp_str)
            try:
                if existing_mode is not None:
                    os.fchmod(fd, existing_mode)
                else:
                    umask = os.umask(0)
                    os.umask(umask)
                    os.fchmod(fd, 0o666 & ~umask)
                with os.fdopen(fd, "w", encoding="utf-8") as handle:
                    handle.write(payload)
                    handle.flush()
                    os.fsync(handle.fileno())
            except BaseException:
                tmp_path.unlink(missing_ok=True)
                raise
            staged.append((dest, tmp_path))

        if len(staged) > 1:
            for dest, _ in staged:
                try:
                    st = os.lstat(dest)
                except FileNotFoundError:
                    backups.append((dest, None))
                    continue
                if stat.S_ISREG(st.st_mode):
                    bfd, bstr = tempfile.mkstemp(
                        prefix=f".{dest.name}.bak.",
                        suffix=".tmp",
                        dir=dest.parent,
                    )
                    os.close(bfd)
                    bpath = Path(bstr)
                    bpath.write_bytes(dest.read_bytes())
                    backups.append((dest, bpath))
                elif stat.S_ISLNK(st.st_mode):
                    bfd, bstr = tempfile.mkstemp(
                        prefix=f".{dest.name}.bak.",
                        suffix=".tmp",
                        dir=dest.parent,
                    )
                    os.close(bfd)
                    bpath = Path(bstr)
                    bpath.unlink()
                    os.symlink(os.readlink(dest), bpath)
                    backups.append((dest, bpath))
                else:
                    backups.append((dest, None))
        else:
            backups = [(staged[0][0], None)]

        for (dest, tmp_path), (_, bpath) in zip(staged, backups, strict=True):
            os.replace(tmp_path, dest)
            committed.append((dest, bpath))
    except BaseException:
        for dest, bpath in reversed(committed):
            try:
                if bpath is not None and (bpath.exists() or bpath.is_symlink()):
                    os.replace(bpath, dest)
                else:
                    dest.unlink(missing_ok=True)
            except OSError:
                pass
        for _, tmp_path in staged:
            tmp_path.unlink(missing_ok=True)
        for _, bpath in backups:
            if bpath is not None:
                bpath.unlink(missing_ok=True)
        raise
    else:
        for _, bpath in backups:
            if bpath is not None:
                bpath.unlink(missing_ok=True)
        return [dest for dest, _ in staged]


def _atomic_write_text(dest: Path, payload: str) -> Path:
    return _atomic_write_batch([(dest, payload)])[0]


def _validate_role_name(role: str) -> str:
    if not isinstance(role, str) or not _ROLE_NAME_RE.fullmatch(role):
        raise ValueError(
            f"invalid atom role '{role}': expected identifier matching "
            "[A-Za-z_][A-Za-z0-9_-]*"
        )
    return role


def _quote_extxyz_value(value: str | int | float | bool) -> str:
    if isinstance(value, bool):
        return "T" if value else "F"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError("Extended-XYZ header float values must be finite")
        return f"{value:.12g}"
    text = str(value)
    escaped = (
        text.replace("\\", "\\\\")
        .replace('"', '\\"')
        .replace("\n", "\\n")
        .replace("\r", "\\r")
    )
    return f'"{escaped}"'


def _parse_extxyz_header_with_quotes(line: str) -> tuple[dict[str, str], set[str]]:
    """Parse ``key=value`` pairs from an Extended-XYZ header and track quoted keys."""
    out: dict[str, str] = {}
    quoted_keys: set[str] = set()
    n = len(line)
    idx = 0
    while idx < n:
        while idx < n and line[idx].isspace():
            idx += 1
        if idx >= n:
            break
        eq = line.find("=", idx)
        if eq == -1:
            raise ValueError(f"malformed Extended-XYZ header token near '{line[idx:]}'")
        key = line[idx:eq].strip()
        if not _EXTXYZ_KEY_RE.fullmatch(key):
            raise ValueError(f"invalid Extended-XYZ header key '{key}'")
        if key in out:
            raise ValueError(f"duplicate Extended-XYZ header key '{key}'")
        idx = eq + 1
        if idx < n and line[idx] == '"':
            quoted_keys.add(key)
            idx += 1
            chars: list[str] = []
            closed = False
            while idx < n:
                ch = line[idx]
                if ch == "\\":
                    idx += 1
                    if idx >= n:
                        raise ValueError(
                            f"unterminated escape in Extended-XYZ key '{key}'"
                        )
                    esc = line[idx]
                    if esc == "n":
                        chars.append("\n")
                    elif esc == "r":
                        chars.append("\r")
                    elif esc in ('"', "\\"):
                        chars.append(esc)
                    else:
                        chars.append("\\" + esc)
                    idx += 1
                elif ch == '"':
                    closed = True
                    idx += 1
                    break
                else:
                    chars.append(ch)
                    idx += 1
            if not closed:
                raise ValueError(f"unterminated quoted value for key '{key}'")
            if idx < n and not line[idx].isspace():
                raise ValueError(
                    f"unexpected trailing characters after quoted key '{key}'"
                )
            out[key] = "".join(chars)
        else:
            start = idx
            while idx < n and not line[idx].isspace():
                idx += 1
            if idx == start:
                raise ValueError(f"missing value for Extended-XYZ key '{key}'")
            out[key] = line[start:idx]
    return out, quoted_keys


def _parse_extxyz_header(line: str) -> dict[str, str]:
    """Parse ``key=value`` pairs from an ASE-compatible Extended-XYZ header line."""
    out, _ = _parse_extxyz_header_with_quotes(line)
    return out


def _coerce_unquoted_extxyz_scalar(token: str) -> str | int | float | bool:
    if token == "T":
        return True
    if token == "F":
        return False
    try:
        return int(token)
    except ValueError:
        pass
    try:
        val = float(token)
        if math.isfinite(val):
            return val
    except ValueError:
        pass
    return token


def _is_extxyz_comment(comment: str) -> bool:
    stripped = comment.lstrip()
    return stripped.startswith("Properties=") or " Properties=" in comment


def _parse_frozen_flag(token: str) -> bool:
    if token in ("1", "T", "True", "true"):
        return True
    if token in ("0", "F", "False", "false"):
        return False
    raise ValueError(f"invalid Extended-XYZ frozen flag '{token}'")


@dataclass
class Cluster:
    """A molecular model: geometry + electronic state + constraint set."""

    name: str
    symbols: list[str]
    coords: np.ndarray  # (n, 3) Angstrom
    charge: int = 0
    spin: int = 0  # 2S, pyscf convention
    frozen_indices: list[int] = field(default_factory=list)
    site_family: SiteFamily | None = None
    note: str = ""
    roles: dict[int, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.coords = np.asarray(self.coords, dtype=float).reshape(-1, 3)
        if len(self.symbols) != len(self.coords):
            raise ValueError("symbols and coords length mismatch")
        if any(not 0 <= i < len(self.symbols) for i in self.frozen_indices):
            raise ValueError("frozen index out of range")
        normalized_roles: dict[int, str] = {}
        seen_roles: set[str] = set()
        for raw_idx, raw_role in dict(self.roles or {}).items():
            if isinstance(raw_idx, bool) or not isinstance(raw_idx, int | np.integer):
                raise TypeError("role atom index must be an integer")
            idx = int(raw_idx)
            if not 0 <= idx < len(self.symbols):
                raise ValueError(f"role atom index {idx} out of range")
            role = _validate_role_name(raw_role)
            if role in seen_roles:
                raise ValueError(f"duplicate atom role '{role}'")
            seen_roles.add(role)
            normalized_roles[idx] = role
        self.roles = dict(sorted(normalized_roles.items()))

    @property
    def formula(self) -> str:
        counts: dict[str, int] = {}
        for s in self.symbols:
            counts[s] = counts.get(s, 0) + 1
        return "".join(f"{el}{n if n > 1 else ''}" for el, n in sorted(counts.items()))

    def atom_index(self, selector: int | str) -> int:
        """Resolve a 0-based atom index, integer string, or semantic role name."""
        if isinstance(selector, bool):
            raise TypeError("atom selector must be an int or role string, not bool")
        if isinstance(selector, int | np.integer):
            idx = int(selector)
            if not 0 <= idx < len(self.symbols):
                raise IndexError(
                    f"atom index {idx} out of range for {len(self.symbols)} atoms"
                )
            return idx
        if isinstance(selector, str):
            token = selector.strip()
            if not token:
                raise ValueError("atom selector must not be empty")
            if token.isdigit() or (token.startswith("-") and token[1:].isdigit()):
                idx = int(token)
                if not 0 <= idx < len(self.symbols):
                    raise IndexError(
                        f"atom index {idx} out of range for {len(self.symbols)} atoms"
                    )
                return idx
            for idx, role in self.roles.items():
                if role == token:
                    return idx
            available = (
                ", ".join(f"{role}->{idx}" for idx, role in self.roles.items())
                or "none"
            )
            raise KeyError(
                f"unknown atom role '{token}' (available roles: {available})"
            )
        raise TypeError(f"unsupported atom selector type {type(selector).__name__}")

    def atom_indices(
        self, selectors: Iterable[int | str], *, unique: bool = True
    ) -> list[int]:
        """Resolve an iterable of atom selectors (indices or roles) to 0-based ints."""
        resolved = [self.atom_index(sel) for sel in selectors]
        if unique and len(set(resolved)) != len(resolved):
            raise ValueError(f"duplicate atom indices in selector list: {resolved}")
        return resolved

    def atom_label(self, index: int | str) -> str:
        """Human-readable atom tag, e.g. ``Si1(Si_atk)`` or ``O0``."""
        idx = self.atom_index(index)
        role = self.roles.get(idx)
        return (
            f"{self.symbols[idx]}{idx}({role})" if role else f"{self.symbols[idx]}{idx}"
        )

    def with_roles(
        self, roles: dict[int, str], *, replace_existing: bool = False
    ) -> Cluster:
        """Return a copy with merged (or replaced) semantic atom roles."""
        merged = {} if replace_existing else dict(self.roles)
        merged.update(roles)
        return replace(self, roles=merged)

    def structural_hash(self) -> str:
        """Name- and role-invariant SHA-256 of geometry, charge, spin, and freezes."""
        if not np.all(np.isfinite(self.coords)):
            raise ValueError("structural_hash requires finite coordinates")
        clean = np.where(self.coords == 0.0, 0.0, self.coords)
        frozen = ",".join(str(i) for i in sorted(set(self.frozen_indices)))
        lines = [f"q={self.charge} s={self.spin} frozen={frozen}"]
        lines.extend(
            f"{sym} {x:.10f} {y:.10f} {z:.10f}"
            for sym, (x, y, z) in zip(self.symbols, clean, strict=True)
        )
        return hashlib.sha256("\n".join(lines).encode("utf-8")).hexdigest()

    def to_xyz(self, comment: str = "") -> str:
        lines = [str(len(self.symbols)), comment or self.name]
        lines += [
            f"{s} {x:.8f} {y:.8f} {z:.8f}"
            for s, (x, y, z) in zip(self.symbols, self.coords, strict=True)
        ]
        return "\n".join(lines)

    def to_extxyz(
        self,
        *,
        info: dict[str, str | int | float | bool] | None = None,
    ) -> str:
        """Serialize to ASE Extended-XYZ preserving state, freezes, and roles."""
        if not self.symbols:
            raise ValueError("Extended-XYZ requires at least one atom")
        if not np.all(np.isfinite(self.coords)):
            raise ValueError("Extended-XYZ requires finite coordinates")
        header_parts = [
            "Properties=species:S:1:pos:R:3:frozen:I:1:role:S:1",
            f"name={_quote_extxyz_value(self.name)}",
            f"charge={_quote_extxyz_value(int(self.charge))}",
            f"spin={_quote_extxyz_value(int(self.spin))}",
        ]
        if self.site_family is not None:
            header_parts.append(
                f"site_family={_quote_extxyz_value(self.site_family.name)}"
            )
        if self.note:
            header_parts.append(f"note={_quote_extxyz_value(self.note)}")
        if info:
            for key, val in info.items():
                if not _EXTXYZ_KEY_RE.fullmatch(key):
                    raise ValueError(f"invalid Extended-XYZ info key '{key}'")
                if key in _RESERVED_EXTXYZ_KEYS:
                    raise ValueError(
                        f"Extended-XYZ info key '{key}' is reserved by Cluster metadata"
                    )
                header_parts.append(f"{key}={_quote_extxyz_value(val)}")

        frozen_set = set(self.frozen_indices)
        lines = [str(len(self.symbols)), " ".join(header_parts)]
        for idx, (sym, (x, y, z)) in enumerate(
            zip(self.symbols, self.coords, strict=True)
        ):
            frozen_flag = 1 if idx in frozen_set else 0
            role_token = self.roles.get(idx, "-")
            lines.append(f"{sym} {x:.12f} {y:.12f} {z:.12f} {frozen_flag} {role_token}")
        return "\n".join(lines)

    @classmethod
    def from_extxyz_with_info(
        cls, text: str, *, name: str | None = None
    ) -> tuple[Cluster, dict[str, str]]:
        """Parse a single-frame Extended-XYZ (or plain XYZ) block and extra info."""
        frames = load_xyz_frames(text, parse_text=True)
        if not frames:
            raise ValueError("XYZ input is empty")
        if len(frames) > 1:
            raise ValueError(
                f"expected 1 XYZ frame, found {len(frames)}; use load_xyz_frames()"
            )
        cluster, extra = frames[0]
        if name is not None:
            cluster = replace(cluster, name=name)
        return cluster, extra

    @classmethod
    def from_extxyz(cls, text: str, *, name: str | None = None) -> Cluster:
        """Parse a single-frame Extended-XYZ or plain 4-column XYZ block."""
        cluster, _ = cls.from_extxyz_with_info(text, name=name)
        return cluster

    def save(
        self,
        path: str | Path,
        *,
        info: dict[str, str | int | float | bool] | None = None,
    ) -> Path:
        """Atomically write this cluster as an Extended-XYZ file."""
        dest = Path(path)
        payload = self.to_extxyz(info=info) + "\n"
        return _atomic_write_text(dest, payload)

    @classmethod
    def load_with_info(
        cls, path: str | Path, *, name: str | None = None
    ) -> tuple[Cluster, dict[str, str | int | float | bool]]:
        """Load a single-frame XYZ/Extended-XYZ file and non-reserved header info."""
        src = Path(path)
        text = src.read_text(encoding="utf-8")
        lines = [ln for ln in text.splitlines() if ln.strip()]
        quoted_keys: set[str] = set()
        if len(lines) >= 2 and _is_extxyz_comment(lines[1]):
            _, quoted_keys = _parse_extxyz_header_with_quotes(lines[1])
        cluster, raw_extra = cls.from_extxyz_with_info(text)
        is_default = raw_extra.get("_default_name") == "1"
        if name is not None:
            cluster = replace(cluster, name=name)
        elif is_default:
            cluster = replace(cluster, name=src.stem)
        typed_info: dict[str, str | int | float | bool] = {}
        for key, raw_val in raw_extra.items():
            if key in _RESERVED_EXTXYZ_KEYS or key in _INTERNAL_EXTRA_KEYS:
                continue
            typed_info[key] = (
                raw_val
                if key in quoted_keys
                else _coerce_unquoted_extxyz_scalar(raw_val)
            )
        return cluster, typed_info

    @classmethod
    def load(cls, path: str | Path, *, name: str | None = None) -> Cluster:
        """Load a single-frame Extended-XYZ or plain XYZ file."""
        cluster, _ = cls.load_with_info(path, name=name)
        return cluster

    def to_pyscf_atom(self) -> str:
        """Geometry block for ``pyscf.gto.M(atom=...)`` (Angstrom)."""
        return "; ".join(
            f"{s} {x:.8f} {y:.8f} {z:.8f}"
            for s, (x, y, z) in zip(self.symbols, self.coords, strict=True)
        )


def _parse_single_frame(
    n_atoms: int, comment: str, atom_lines: list[str]
) -> tuple[Cluster, dict[str, str]]:
    if n_atoms <= 0:
        raise ValueError(f"XYZ atom count must be positive, got {n_atoms}")
    if len(atom_lines) != n_atoms:
        raise ValueError(
            f"XYZ frame declared {n_atoms} atoms, found {len(atom_lines)} atom lines"
        )

    if not _is_extxyz_comment(comment):
        symbols: list[str] = []
        coords = np.empty((n_atoms, 3), dtype=float)
        for row_idx, line in enumerate(atom_lines):
            parts = line.split()
            if len(parts) != 4:
                raise ValueError(
                    f"plain XYZ line {row_idx + 1} must have 4 fields, got {len(parts)}"
                )
            sym = parts[0]
            if not _ELEMENT_SYMBOL_RE.fullmatch(sym):
                raise ValueError(
                    f"invalid element symbol '{sym}' on XYZ line {row_idx + 1}"
                )
            xyz = [float(parts[1]), float(parts[2]), float(parts[3])]
            if not all(math.isfinite(v) for v in xyz):
                raise ValueError(f"non-finite coordinates on XYZ line {row_idx + 1}")
            symbols.append(sym)
            coords[row_idx] = xyz
        stripped_comment = comment.strip()
        extra: dict[str, str] = {}
        if stripped_comment:
            if _has_control_chars(stripped_comment):
                raise ValueError(
                    "XYZ structure comment/name contains terminal control characters"
                )
            frame_name = stripped_comment
        else:
            frame_name = "cluster"
            extra["_default_name"] = "1"
        return Cluster(name=frame_name, symbols=symbols, coords=coords), extra

    header = _parse_extxyz_header(comment)
    props_raw = header.get("Properties")
    if not props_raw:
        raise ValueError("Extended-XYZ header missing Properties specification")
    prop_tokens = props_raw.split(":")
    if len(prop_tokens) < 6 or len(prop_tokens) % 3 != 0:
        raise ValueError(f"invalid Extended-XYZ Properties '{props_raw}'")

    col_offsets: dict[str, tuple[str, int, int]] = {}
    total_cols = 0
    for k in range(0, len(prop_tokens), 3):
        p_name, p_type, p_count_str = prop_tokens[k : k + 3]
        if p_type not in {"S", "R", "I", "L"}:
            raise ValueError(f"unsupported Extended-XYZ property type '{p_type}'")
        count = int(p_count_str)
        if count <= 0:
            raise ValueError(f"Extended-XYZ property '{p_name}' count must be positive")
        if p_name in col_offsets:
            raise ValueError(f"duplicate Extended-XYZ property '{p_name}'")
        col_offsets[p_name] = (p_type, total_cols, count)
        total_cols += count

    if col_offsets.get("species", ("", -1, 0))[2] != 1:
        raise ValueError("Extended-XYZ Properties must include species:S:1")
    if col_offsets.get("pos", ("", -1, 0))[2] != 3:
        raise ValueError("Extended-XYZ Properties must include pos:R:3")

    sp_offset = col_offsets["species"][1]
    pos_offset = col_offsets["pos"][1]
    frozen_spec = col_offsets.get("frozen")
    if frozen_spec is not None and (
        frozen_spec[0] not in {"I", "L"} or frozen_spec[2] != 1
    ):
        raise ValueError("Extended-XYZ frozen property must have type I:1 or L:1")
    role_spec = col_offsets.get("role")
    if role_spec is not None and (role_spec[0] != "S" or role_spec[2] != 1):
        raise ValueError("Extended-XYZ role property must have type S:1")

    symbols = []
    coords = np.empty((n_atoms, 3), dtype=float)
    frozen_indices: list[int] = []
    roles: dict[int, str] = {}
    for row_idx, line in enumerate(atom_lines):
        parts = line.split()
        if len(parts) != total_cols:
            raise ValueError(
                f"Extended-XYZ line {row_idx + 1} expected {total_cols} columns, "
                f"got {len(parts)}"
            )
        sym = parts[sp_offset]
        if not _ELEMENT_SYMBOL_RE.fullmatch(sym):
            raise ValueError(
                f"invalid element symbol '{sym}' on Extended-XYZ line {row_idx + 1}"
            )
        xyz = [
            float(parts[pos_offset]),
            float(parts[pos_offset + 1]),
            float(parts[pos_offset + 2]),
        ]
        if not all(math.isfinite(v) for v in xyz):
            raise ValueError(
                f"non-finite coordinates on Extended-XYZ line {row_idx + 1}"
            )
        symbols.append(sym)
        coords[row_idx] = xyz
        if frozen_spec is not None and _parse_frozen_flag(parts[frozen_spec[1]]):
            frozen_indices.append(row_idx)
        if role_spec is not None:
            role_val = parts[role_spec[1]]
            if role_val != "-":
                roles[row_idx] = role_val

    charge = int(header.get("charge", "0"))
    spin = int(header.get("spin", "0"))
    if spin < 0:
        raise ValueError(f"Extended-XYZ spin must be non-negative, got {spin}")

    site_family: SiteFamily | None = None
    if "site_family" in header:
        fam_name = header["site_family"]
        try:
            site_family = SiteFamily[fam_name]
        except KeyError as exc:
            raise ValueError(f"unknown SiteFamily '{fam_name}'") from exc

    extra = {k: v for k, v in header.items() if k not in _RESERVED_EXTXYZ_KEYS}
    if "name" in header and header["name"]:
        if _has_control_chars(header["name"]):
            raise ValueError(
                "Extended-XYZ structure name contains terminal control characters"
            )
        frame_name = header["name"]
    else:
        frame_name = "cluster"
        extra["_default_name"] = "1"

    cluster = Cluster(
        name=frame_name,
        symbols=symbols,
        coords=coords,
        charge=charge,
        spin=spin,
        frozen_indices=frozen_indices,
        site_family=site_family,
        note=header.get("note", ""),
        roles=roles,
    )
    return cluster, extra


def load_xyz_frames(
    source: str | Path, *, parse_text: bool = False
) -> list[tuple[Cluster, dict[str, str]]]:
    """Read one or more concatenated Extended-XYZ or plain-XYZ frames."""
    if parse_text:
        text = str(source)
        default_stem: str | None = None
    else:
        src = Path(source)
        text = src.read_text(encoding="utf-8")
        default_stem = src.stem

    lines = text.splitlines()
    frames: list[tuple[Cluster, dict[str, str]]] = []
    idx = 0
    total = len(lines)
    while idx < total:
        while idx < total and not lines[idx].strip():
            idx += 1
        if idx >= total:
            break
        count_token = lines[idx].strip()
        try:
            n_atoms = int(count_token)
        except ValueError as exc:
            raise ValueError(
                f"invalid XYZ atom count '{count_token}' on line {idx + 1}"
            ) from exc
        if idx + 1 >= total:
            raise ValueError("unexpected end of XYZ input before comment line")
        comment = lines[idx + 1]
        start = idx + 2
        end = start + n_atoms
        if end > total:
            raise ValueError(
                f"unexpected end of XYZ frame: needed {n_atoms} atom lines, "
                f"found {total - start}"
            )
        cluster, extra = _parse_single_frame(n_atoms, comment, lines[start:end])
        if default_stem is not None and extra.get("_default_name") == "1":
            frame_label = (
                default_stem if len(frames) == 0 else f"{default_stem}-{len(frames)}"
            )
            cluster = replace(cluster, name=frame_label)
        frames.append((cluster, extra))
        idx = end
    return frames


def dump_xyz_frames(
    frames: Iterable[Cluster | tuple[Cluster, dict[str, str | int | float | bool]]],
    path: str | Path | None = None,
) -> str:
    """Serialize multiple clusters (with optional per-frame info) to Extended-XYZ."""
    blocks: list[str] = []
    for item in frames:
        if isinstance(item, tuple):
            cluster, info = item
            blocks.append(cluster.to_extxyz(info=info))
        else:
            blocks.append(item.to_extxyz())
    if not blocks:
        raise ValueError("dump_xyz_frames requires at least one frame")
    payload = "\n".join(blocks) + "\n"
    if path is not None:
        _atomic_write_text(Path(path), payload)
    return payload


def _unit(v: np.ndarray) -> np.ndarray:
    return v / np.linalg.norm(v)


def _tetrahedral_completion(axis: np.ndarray) -> list[np.ndarray]:
    """Three unit vectors completing a tetrahedron whose fourth arm is ``axis``."""
    a = _unit(axis)
    # Any vector not parallel to a.
    ref = np.array([1.0, 0.0, 0.0])
    if abs(np.dot(ref, a)) > 0.9:
        ref = np.array([0.0, 1.0, 0.0])
    e1 = _unit(np.cross(a, ref))
    e2 = np.cross(a, e1)
    cos_t = math.cos(math.radians(109.471))  # tetrahedral angle from `a`
    sin_t = math.sin(math.radians(109.471))
    dirs = []
    for k in range(3):
        phi = 2.0 * math.pi * k / 3.0
        dirs.append(cos_t * a + sin_t * (math.cos(phi) * e1 + math.sin(phi) * e2))
    return dirs


def _hydroxylate(
    center: np.ndarray, directions: list[np.ndarray], r_mo: float
) -> tuple[list[str], list[np.ndarray]]:
    """Attach OH groups along ``directions`` from ``center``."""
    symbols: list[str] = []
    coords: list[np.ndarray] = []
    for d in directions:
        o = center + r_mo * d
        # Tilt the O-H off the M-O axis so the guess isn't linear.
        tilt = _unit(np.cross(d, _tetrahedral_completion(d)[0]) + 0.4 * d)
        h = o + R_O_H * tilt
        symbols += ["O", "H"]
        coords += [o, h]
    return symbols, coords


def water() -> Cluster:
    """H2O at the experimental-ish geometry."""
    ang = math.radians(104.5)
    return Cluster(
        name="water",
        symbols=["O", "H", "H"],
        coords=np.array(
            [
                [0.0, 0.0, 0.0],
                [R_O_H, 0.0, 0.0],
                [R_O_H * math.cos(ang), R_O_H * math.sin(ang), 0.0],
            ]
        ),
    )


def hydronium() -> Cluster:
    """H3O+ (C3v pyramid) — the acid-pathway attacking species."""
    r = 0.98
    z = -0.25
    coords = [[0.0, 0.0, 0.0]]
    for k in range(3):
        phi = 2.0 * math.pi * k / 3.0
        coords.append([r * math.cos(phi), r * math.sin(phi), z])
    return Cluster(
        name="hydronium",
        symbols=["O", "H", "H", "H"],
        coords=np.array(coords),
        charge=1,
    )


ACID_MICROSOLVATION_WATER_COUNTS = frozenset({1, 3, 4, 5, 6})
ACID_MICROSOLVATION_FAMILIES = (
    "bridge-donor-chain",
    "attacker-centered-ring",
    "split-bridge-attacker",
    "compact-cyclic-relay",
)
CONCERTED_ACID_WATER_COUNTS = (3, 4)
CONCERTED_ACID_FAMILIES = ("bridge-donor-chain", "compact-cyclic-relay")
SEPARATED_ACID_WATER_COUNT = 4
SEPARATED_ACID_FAMILY = "separated-donor-neutral-attacker"
BRIDGE_SIDE_ACID_WATER_COUNT = 4
BRIDGE_SIDE_ACID_FAMILY = "bridge-side-hydronium-neutral-attacker"


def _validate_acid_water_count(n_water: int) -> None:
    if n_water not in ACID_MICROSOLVATION_WATER_COUNTS:
        allowed = ", ".join(
            str(value) for value in sorted(ACID_MICROSOLVATION_WATER_COUNTS)
        )
        raise ValueError(f"n_water must be one of {allowed}")


def hydronium_hydrate(n_water: int) -> Cluster:
    """H3O+ · (n-1)H2O fragment used by matched acid calculations.

    ``n_water=1`` preserves the historical one-water model. Production
    microsolvation uses 3--6 total explicit water oxygens. The extra waters
    form a deterministic first shell around hydronium; geometry optimization,
    not this seed, establishes the stationary point.
    """
    _validate_acid_water_count(n_water)
    base = hydronium()
    symbols = list(base.symbols)
    coords = list(base.coords)
    for direction in _shell_directions(n_water - 1):
        symbols += ["O", "H", "H"]
        coords += _water_at(direction, 2.75)
    return Cluster(
        name=f"hydronium-{n_water}w",
        symbols=symbols,
        coords=np.array(coords),
        charge=1,
        note=f"H3O+ with {n_water - 1} first-shell waters",
    )


def hydroxide() -> Cluster:
    """OH- — the base-pathway attacking species."""
    return Cluster(
        name="hydroxide",
        symbols=["O", "H"],
        coords=np.array([[0.0, 0.0, 0.0], [R_O_H, 0.0, 0.0]]),
        charge=-1,
    )


def silicic_acid() -> Cluster:
    """Si(OH)4 — the dissolved monomer and smoke-test workhorse."""
    si = np.zeros(3)
    corners = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
    dirs = [_unit(np.array(d, dtype=float)) for d in corners]
    symbols, coords = _hydroxylate(si, dirs, R_SI_O)
    return Cluster(
        name="silicic-acid",
        symbols=["Si", *symbols],
        coords=np.array([si, *coords]),
        site_family=SiteFamily.SI,
    )


def _shell_directions(n: int) -> list[np.ndarray]:
    """n roughly-uniform unit vectors (golden-spiral points on a sphere)."""
    golden = math.pi * (3.0 - math.sqrt(5.0))
    dirs = []
    for k in range(n):
        z = 1.0 - 2.0 * (k + 0.5) / n
        r = math.sqrt(max(0.0, 1.0 - z * z))
        phi = golden * k
        dirs.append(np.array([r * math.cos(phi), r * math.sin(phi), z]))
    return dirs


MAX_HYDRATE_WATERS = 24


def _water_at(direction: np.ndarray, radius: float) -> list[np.ndarray]:
    """[O, H, H] for a water at ``radius`` along ``direction``, H2 pointing
    outward (dipole bisector along the shell normal) so shell waters never
    reach back toward the core."""
    d = _unit(direction)
    return _water_centered(radius * d, d)


def _water_centered(oxygen: np.ndarray, direction: np.ndarray) -> list[np.ndarray]:
    """Return O/H/H coordinates with the HOH bisector along ``direction``."""
    d = _unit(direction)
    ref = np.array([1.0, 0.0, 0.0])
    if abs(np.dot(ref, d)) > 0.9:
        ref = np.array([0.0, 1.0, 0.0])
    e1 = _unit(np.cross(d, ref))
    half = math.radians(104.5 / 2.0)
    o = np.asarray(oxygen, dtype=float)
    h1 = o + R_O_H * (math.cos(half) * d + math.sin(half) * e1)
    h2 = o + R_O_H * (math.cos(half) * d - math.sin(half) * e1)
    return [o, h1, h2]


def _water_donating_to(
    oxygen: np.ndarray,
    acceptor: np.ndarray,
    plane_hint: np.ndarray,
) -> list[np.ndarray]:
    """Return O/H/H with one O-H bond aimed at an H-bond acceptor."""
    donor = np.asarray(oxygen, dtype=float)
    direction = _unit(np.asarray(acceptor, dtype=float) - donor)
    perpendicular = np.asarray(plane_hint, dtype=float)
    perpendicular -= np.dot(perpendicular, direction) * direction
    if np.linalg.norm(perpendicular) < 1.0e-8:
        reference = np.array([1.0, 0.0, 0.0])
        if abs(np.dot(reference, direction)) > 0.9:
            reference = np.array([0.0, 1.0, 0.0])
        perpendicular = np.cross(direction, reference)
    perpendicular = _unit(perpendicular)
    angle = math.radians(104.5)
    h1 = donor + R_O_H * direction
    h2 = donor + R_O_H * (math.cos(angle) * direction + math.sin(angle) * perpendicular)
    return [donor, h1, h2]


def _rotate_vector(vector: np.ndarray, axis: np.ndarray, angle: float) -> np.ndarray:
    unit_axis = _unit(axis)
    return (
        vector * math.cos(angle)
        + np.cross(unit_axis, vector) * math.sin(angle)
        + unit_axis * np.dot(unit_axis, vector) * (1.0 - math.cos(angle))
    )


def _relay_arc_oxygens(
    start: np.ndarray,
    end: np.ndarray,
    count: int,
    *,
    segment_a: float,
    plane: np.ndarray,
) -> list[np.ndarray]:
    """Internal points on a major circular arc with fixed adjacent spacing."""
    chord = np.asarray(end, dtype=float) - np.asarray(start, dtype=float)
    chord_length = float(np.linalg.norm(chord))
    segments = count + 1
    if segment_a <= chord_length / segments:
        raise ValueError("relay segment is too short for the endpoint chord")

    def spacing(theta: float) -> float:
        return chord_length * math.sin(theta / (2.0 * segments)) / math.sin(theta / 2.0)

    low, high = 1.0e-8, 2.0 * math.pi - 1.0e-8
    for _ in range(100):
        midpoint_angle = 0.5 * (low + high)
        if spacing(midpoint_angle) < segment_a:
            low = midpoint_angle
        else:
            high = midpoint_angle
    theta = 0.5 * (low + high)
    radius = chord_length / (2.0 * math.sin(theta / 2.0))
    edge = chord / chord_length
    radial = np.asarray(plane, dtype=float)
    radial -= np.dot(radial, edge) * edge
    radial = _unit(radial)
    chord_midpoint = 0.5 * (
        np.asarray(start, dtype=float) + np.asarray(end, dtype=float)
    )
    center = chord_midpoint - radius * math.cos(theta / 2.0) * radial
    return [
        center
        + radius
        * (
            math.cos(-theta / 2.0 + index * theta / segments) * radial
            + math.sin(-theta / 2.0 + index * theta / segments) * edge
        )
        for index in range(1, segments)
    ]


def _attacker_ring_oxygens(
    bridge: np.ndarray,
    attacker: np.ndarray,
    count: int,
    *,
    normal: np.ndarray,
    in_plane: np.ndarray,
) -> list[np.ndarray]:
    """Complete a regular solvent ring whose first water also accepts Obr-H."""
    total_waters = count + 1
    side = 2.85
    chord = np.asarray(attacker, dtype=float) - np.asarray(bridge, dtype=float)
    chord_length = float(np.linalg.norm(chord))
    if chord_length >= 2.0 * side:
        raise ValueError("bridge and attacker are too far apart for the relay ring")
    ring_radial = _unit(normal + in_plane)
    first = (
        0.5 * (np.asarray(bridge, dtype=float) + np.asarray(attacker, dtype=float))
        + math.sqrt(side**2 - (0.5 * chord_length) ** 2) * ring_radial
    )
    edge = first - attacker
    edge_midpoint = 0.5 * (first + attacker)
    perpendicular = np.asarray(in_plane, dtype=float)
    perpendicular -= np.dot(perpendicular, edge) / np.dot(edge, edge) * edge
    perpendicular = _unit(perpendicular)
    apothem = side / (2.0 * math.tan(math.pi / total_waters))
    center = edge_midpoint + apothem * perpendicular
    first_vector = np.asarray(attacker, dtype=float) - center
    second_vector = first - center
    axis = _unit(np.cross(first_vector, second_vector))
    step = 2.0 * math.pi / total_waters
    vertices = [
        center + _rotate_vector(first_vector, axis, index * step)
        for index in range(total_waters)
    ]
    if not np.allclose(vertices[1], first, atol=1.0e-8):
        raise RuntimeError("regular relay ring construction lost its first edge")
    return vertices[1:]


def acid_microsolvation_hbond_edges(
    ow_index: int,
    n_water: int,
    family: str,
) -> tuple[tuple[int, int], ...]:
    """Directed donor-O -> acceptor-O graph encoded by one seed family."""
    if family not in ACID_MICROSOLVATION_FAMILIES:
        allowed = ", ".join(ACID_MICROSOLVATION_FAMILIES)
        raise ValueError(f"conformer_family must be one of {allowed}")
    extra = tuple(ow_index + 4 + 3 * index for index in range(n_water - 1))
    chain = tuple(zip(extra, extra[1:], strict=False))
    if family == "attacker-centered-ring":
        return ((0, extra[0]), (ow_index, extra[0]), *chain, (extra[-1], ow_index))
    if family == "split-bridge-attacker":
        return ((0, extra[0]), *chain, (ow_index, extra[-1]))
    if family == "compact-cyclic-relay":
        return ((0, extra[0]), *chain, (extra[-1], ow_index), (ow_index, 0))
    return ((0, extra[0]), *chain, (extra[-1], ow_index))


def _acid_conformer_waters(
    coords: np.ndarray,
    *,
    ow_index: int,
    n_water: int,
    family: str,
) -> tuple[list[np.ndarray], np.ndarray, np.ndarray | None]:
    """Return O/H/H blocks plus bridge/attacker H-bond targets."""
    if family not in ACID_MICROSOLVATION_FAMILIES:
        allowed = ", ".join(ACID_MICROSOLVATION_FAMILIES)
        raise ValueError(f"conformer_family must be one of {allowed}")
    count = n_water - 1
    bridge = coords[0]
    attacker = coords[ow_index]
    bridge_to_si = _unit(coords[1] - bridge)
    outward = _unit(attacker - bridge)
    normal_raw = np.cross(bridge_to_si, outward)
    if np.linalg.norm(normal_raw) < 1.0e-8:
        reference = np.array([0.0, 0.0, 1.0])
        if abs(np.dot(reference, bridge_to_si)) > 0.9:
            reference = np.array([0.0, 1.0, 0.0])
        normal_raw = np.cross(bridge_to_si, reference)
    normal = _unit(normal_raw)
    in_plane = _unit(np.cross(normal, outward))

    if family == "attacker-centered-ring":
        oxygens = _attacker_ring_oxygens(
            bridge,
            attacker,
            count,
            normal=normal,
            in_plane=in_plane,
        )
        attacker_target: np.ndarray | None = oxygens[0]
        bridge_target = oxygens[0] + in_plane
        targets = [*oxygens[1:], attacker]
    else:
        bridge_target = None
        plane = normal
        segment = 2.75
        if family == "split-bridge-attacker":
            plane = normal + 0.40 * in_plane
        elif family == "compact-cyclic-relay":
            plane = normal - 2.0 * in_plane
            segment = 2.60
        oxygens = _relay_arc_oxygens(
            bridge,
            attacker,
            count,
            segment_a=segment,
            plane=plane,
        )
        bridge_target = oxygens[0]
        if family == "split-bridge-attacker":
            attacker_target = oxygens[-1]
            targets = [*oxygens[1:], oxygens[-1] + normal]
        else:
            attacker_target = bridge if family == "compact-cyclic-relay" else None
            targets = [*oxygens[1:], attacker]

    waters = [
        point
        for oxygen, target in zip(oxygens, targets, strict=True)
        for point in _water_donating_to(oxygen, target, normal)
    ]
    return waters, bridge_target, attacker_target


def silicic_acid_hydrate(n_water: int) -> Cluster:
    """Si(OH)4 · n H2O — the Phase 0 smoke-test series (SURVEY.md §9).

    Waters are placed on a loose golden-spiral shell around the cluster;
    only the topology matters (the smoke test measures E+grad+Hessian
    cost, and real work pre-optimizes). Larger n exists purely to push
    the benchmark toward the 100+-atom regime where the GPU pays off.
    """
    if not 0 <= n_water <= MAX_HYDRATE_WATERS:
        raise ValueError(f"n_water must be in 0..{MAX_HYDRATE_WATERS}")
    base = silicic_acid()
    symbols = list(base.symbols)
    coords = list(base.coords)
    # Second shell sits further out so waters never collide.
    for d in _shell_directions(min(n_water, 12)):
        symbols += ["O", "H", "H"]
        coords += _water_at(d, 3.4)
    for d in _shell_directions(max(0, n_water - 12)):
        symbols += ["O", "H", "H"]
        coords += _water_at(d, 6.2)
    return Cluster(
        name=f"silicic-acid-{n_water}w",
        symbols=symbols,
        coords=np.array(coords),
        site_family=SiteFamily.SI,
    )


def _bridged_dimer(m2_symbol: str, r_m2_o: float, charge: int, name: str) -> Cluster:
    """(HO)3Si-O-M(OH)3 with a bridging oxygen and ~140 deg Si-O-M angle."""
    bridge = np.zeros(3)
    half = math.radians(140.0) / 2.0
    # Directions from the bridging O to the two centers, 140 deg apart.
    d_si = np.array([math.cos(half), math.sin(half), 0.0])
    d_m2 = np.array([math.cos(half), -math.sin(half), 0.0])
    si = bridge + R_SI_O * d_si
    m2 = bridge + r_m2_o * d_m2
    symbols: list[str] = ["O", "Si", m2_symbol]
    coords: list[np.ndarray] = [bridge, si, m2]
    s, c = _hydroxylate(si, _tetrahedral_completion(si - bridge), R_SI_O)
    symbols += s
    coords += c
    s, c = _hydroxylate(m2, _tetrahedral_completion(m2 - bridge), r_m2_o)
    symbols += s
    coords += c
    return Cluster(
        name=name,
        symbols=symbols,
        coords=np.array(coords),
        charge=charge,
        roles={0: "Obr", 1: "Si_atk", 2: f"{m2_symbol}_2"},
    )


def disilicate() -> Cluster:
    """(HO)3Si-O-Si(OH)3 — the Xiao & Lasaga Si-O-Si benchmark cluster."""
    c = _bridged_dimer("Si", R_SI_O, 0, "disilicate")
    c.site_family = SiteFamily.SI_O_SI
    return c


def aluminosilicate_dimer() -> Cluster:
    """(HO)3Si-O-Al(OH)3^- — the Xiao & Lasaga Si-O-Al benchmark cluster."""
    c = _bridged_dimer("Al", R_AL_O, -1, "aluminosilicate-dimer")
    c.site_family = SiteFamily.SI_O_AL2
    return c


def merge(a: Cluster, b: Cluster, name: str | None = None) -> Cluster:
    """One cluster from two (frozen sets and semantic roles carried over)."""
    offset = len(a.symbols)
    merged_roles = dict(a.roles)
    used_names = set(merged_roles.values())
    for idx, role in sorted(b.roles.items()):
        candidate = role
        suffix = 2
        while candidate in used_names:
            candidate = f"{role}_{suffix}"
            suffix += 1
        merged_roles[idx + offset] = candidate
        used_names.add(candidate)
    return Cluster(
        name=name or f"{a.name}+{b.name}",
        symbols=[*a.symbols, *b.symbols],
        coords=np.vstack([a.coords, b.coords]),
        charge=a.charge + b.charge,
        spin=a.spin + b.spin,
        frozen_indices=[
            *a.frozen_indices,
            *(i + offset for i in b.frozen_indices),
        ],
        site_family=a.site_family,
        roles=merged_roles,
    )


def _rotation_between(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Rotation matrix taking unit direction of ``a`` onto that of ``b``."""
    a, b = _unit(a), _unit(b)
    v = np.cross(a, b)
    c = float(np.dot(a, b))
    s = np.linalg.norm(v)
    if s < 1e-12:
        if c > 0.0:
            return np.eye(3)
        # Antiparallel: rotate pi about any axis perpendicular to a.
        p = _unit(np.cross(a, [1.0, 0.0, 0.0] if abs(a[0]) < 0.9 else [0.0, 1.0, 0.0]))
        return 2.0 * np.outer(p, p) - np.eye(3)
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + vx + vx @ vx * ((1.0 - c) / s**2)


def hydrolysis_complex(
    dimer: Cluster,
    attacker: Cluster,
    *,
    approach_a: float = 3.2,
    mode: str = "flank",
) -> Cluster:
    """Attacker positioned to attack the dimer's Si (atom 1; atom 0 is
    the bridging O). The geometry is a starting guess; the pipeline
    optimizes it.

    ``mode="flank"`` (default): the 4-center X&L geometry — attacker O
    ~80 deg off the Si->Obr axis (same side as the bridge) with its
    first H aimed at the bridging O, so the concerted proton transfer
    is geometrically available. ``mode="backside"``: SN2-like approach
    opposite the bridge (proton transfer NOT reachable from here —
    measured live: nearest water H sat 3.9 A from the bridging O and
    driving it across never produced an interior maximum).
    """
    bridge, si = dimer.coords[0], dimer.coords[1]
    to_bridge = _unit(bridge - si)
    if mode == "backside":
        target = si + approach_a * -to_bridge
        rotated = attacker.coords - attacker.coords[0]
    elif mode == "flank":
        ref = np.array([1.0, 0.0, 0.0])
        if abs(np.dot(ref, to_bridge)) > 0.9:
            ref = np.array([0.0, 1.0, 0.0])
        perp = _unit(np.cross(np.cross(to_bridge, ref), to_bridge))
        theta = math.radians(80.0)
        target = si + approach_a * (
            math.cos(theta) * to_bridge + math.sin(theta) * perp
        )
        shifted = attacker.coords - attacker.coords[0]
        if len(attacker.symbols) > 1:
            # Aim the first O-H bond at the bridging O.
            rot = _rotation_between(shifted[1], bridge - target)
            rotated = shifted @ rot.T
        else:
            rotated = shifted
    else:
        raise ValueError(f"unknown attack mode '{mode}'")
    attacker_roles = dict(attacker.roles)
    if not attacker_roles and attacker.symbols and attacker.symbols[0] == "O":
        attacker_roles[0] = "Ow"
        h_ord = 1
        for idx in range(1, len(attacker.symbols)):
            if attacker.symbols[idx] == "H":
                attacker_roles[idx] = f"Hw{h_ord}"
                h_ord += 1
    moved = Cluster(
        name=attacker.name,
        symbols=list(attacker.symbols),
        coords=rotated + target,
        charge=attacker.charge,
        spin=attacker.spin,
        roles=attacker_roles,
    )
    return merge(dimer, moved, name=f"{dimer.name}+{attacker.name}")


def protonated_bridge_complex(
    dimer: Cluster,
    *,
    approach_a: float = 3.2,
    mode: str = "flank",
    n_water: int = 1,
    conformer_family: str | None = None,
) -> Cluster:
    """Pre-equilibrated acid complex with one or 3--6 explicit waters.

    Acid hydrolysis is not neutral hydrolysis with hydronium used as the
    nucleophile. H3O+ first transfers one proton to the bridging oxygen; the
    water left behind then attacks the weakened Si-O(bridge) bond. Preserve the
    hydronium atom order (attacker O followed by three H atoms), then append
    each additional solvent water as O/H/H so the Phase-1 driver can derive a
    stable mobile-proton/solvent index map.
    """
    _validate_acid_water_count(n_water)
    if n_water == 1 and conformer_family is not None:
        raise ValueError("conformer_family is not valid for n_water=1")
    if (
        conformer_family is not None
        and conformer_family not in ACID_MICROSOLVATION_FAMILIES
    ):
        allowed = ", ".join(ACID_MICROSOLVATION_FAMILIES)
        raise ValueError(f"conformer_family must be one of {allowed}")
    complex_ = hydrolysis_complex(
        dimer,
        hydronium(),
        approach_a=approach_a,
        mode=mode,
    )
    ow_index = len(dimer.symbols)
    bridge_proton = ow_index + 1
    coords = complex_.coords.copy()
    bridge_to_si = _unit(coords[1] - coords[0])
    toward_attacker = coords[ow_index] - coords[0]
    proton_direction = (
        toward_attacker - np.dot(toward_attacker, bridge_to_si) * bridge_to_si
    )
    if np.linalg.norm(proton_direction) < 1.0e-8:
        reference = np.array([1.0, 0.0, 0.0])
        if abs(np.dot(reference, bridge_to_si)) > 0.9:
            reference = np.array([0.0, 1.0, 0.0])
        proton_direction = np.cross(bridge_to_si, reference)
    coords[bridge_proton] = coords[0] + R_O_H * _unit(proton_direction)
    for water_h in (ow_index + 2, ow_index + 3):
        coords[water_h] = coords[ow_index] + R_O_H * _unit(
            coords[water_h] - coords[ow_index]
        )

    symbols = list(complex_.symbols)
    if n_water > 1:
        # Put the transferred proton into a deterministic solvent-facing
        # orientation, then seed a compact network above and below the reactive
        # plane. The first added water accepts the Obr-H hydrogen bond; the
        # others solvate the residual attacker. Optimization establishes the
        # actual microsolvated minimum.
        attacker_vector = coords[ow_index] - coords[0]
        normal_raw = np.cross(bridge_to_si, attacker_vector)
        if np.linalg.norm(normal_raw) < 1.0e-8:
            reference = np.array([0.0, 0.0, 1.0])
            if abs(np.dot(reference, bridge_to_si)) > 0.9:
                reference = np.array([0.0, 1.0, 0.0])
            normal_raw = np.cross(bridge_to_si, reference)
        normal = _unit(normal_raw)
        coords[bridge_proton] = coords[0] + R_O_H * normal
        midpoint = 0.5 * (coords[0] + coords[ow_index])
        outward = _unit(attacker_vector)
        in_plane = _unit(np.cross(normal, outward))
        expanded = list(coords)
        if conformer_family is None:
            placements = [
                (coords[0], normal, 2.75),
                (coords[ow_index], normal, 2.75),
                (coords[ow_index], -normal, 2.75),
                (coords[0], -normal, 2.75),
                (midpoint, in_plane + 0.75 * normal, 3.10),
            ]
            for origin, direction, radius in placements[: n_water - 1]:
                symbols += ["O", "H", "H"]
                expanded += [origin + point for point in _water_at(direction, radius)]
        else:
            symbols += ["O", "H", "H"] * (n_water - 1)
            waters, bridge_target, attacker_target = _acid_conformer_waters(
                coords,
                ow_index=ow_index,
                n_water=n_water,
                family=conformer_family,
            )
            coords[bridge_proton] = coords[0] + R_O_H * _unit(bridge_target - coords[0])
            if attacker_target is not None:
                attacker_water = _water_donating_to(
                    coords[ow_index], attacker_target, normal
                )
                coords[ow_index + 2] = attacker_water[1]
                coords[ow_index + 3] = attacker_water[2]
            expanded = [*coords, *waters]
        coords = np.array(expanded)

    family_suffix = f"+{conformer_family}" if conformer_family else ""
    family_note = (
        f"; microsolvation family {conformer_family}" if conformer_family else ""
    )
    return Cluster(
        name=f"{dimer.name}+protonated-bridge+{n_water}water{family_suffix}",
        symbols=symbols,
        coords=coords,
        charge=complex_.charge,
        spin=complex_.spin,
        frozen_indices=list(complex_.frozen_indices),
        site_family=complex_.site_family,
        note=(
            "H3O+ pre-equilibrated to a protonated bridging oxygen; "
            f"the residual H2O is the attacker in {n_water} explicit waters"
            f"{family_note}"
        ),
        roles=dict(complex_.roles),
    )


@dataclass(frozen=True)
class ConcertedRelayEndpoints:
    """Atom-matched endpoints for one concerted hydronium relay path."""

    reactant: Cluster
    product: Cluster
    ow_index: int
    transferred_h_index: int
    relay_h_indices: tuple[int, ...]
    solvent_oxygen_indices: tuple[int, ...]


def concerted_acid_relay_endpoints(
    dimer: Cluster,
    *,
    n_water: int,
    family: str,
) -> ConcertedRelayEndpoints:
    """Build unconstrained R/P seeds for concerted acid hydrolysis.

    Atom order matches the A1c contract: dimer atoms, hydronium ``O/H/H/H``,
    then ``O/H/H`` shell waters. The reactant has an intact, unprotonated
    bridge and H3O+. The product transfers exactly H1 to Obr, forms Si--Ow,
    and cleaves Si--Obr. These are seeds; no production coordinate is frozen.
    """
    if n_water not in CONCERTED_ACID_WATER_COUNTS:
        raise ValueError("concerted acid relay requires exactly 3 or 4 waters")
    if family not in CONCERTED_ACID_FAMILIES:
        allowed = ", ".join(CONCERTED_ACID_FAMILIES)
        raise ValueError(f"concerted acid relay family must be one of {allowed}")

    # Reuse A1c's non-colliding oxygen topology and atom order, then reverse its
    # proton wire: hydronium -> shell -> Obr. Returning H1 from Obr to Ow is the
    # load-bearing distinction from the retired pre-equilibrium mechanism.
    template = protonated_bridge_complex(
        dimer,
        n_water=n_water,
        conformer_family=family,
    )
    ow_index = len(dimer.symbols)
    transferred_h = ow_index + 1
    shell_oxygens = tuple(ow_index + 4 + 3 * index for index in range(n_water - 1))
    solvent_oxygens = (ow_index, *shell_oxygens)
    coords = template.coords.copy()

    attacker = coords[ow_index]
    donor_target = 0 if family == "compact-cyclic-relay" else shell_oxygens[-1]
    hydronium_seed = hydronium()
    relative = hydronium_seed.coords - hydronium_seed.coords[0]
    rotation = _rotation_between(relative[1], coords[donor_target] - attacker)
    oriented_hydronium = relative @ rotation.T + attacker
    coords[ow_index + 1 : ow_index + 4] = oriented_hydronium[1:]
    if family == "bridge-donor-chain":
        for position, oxygen_index in enumerate(shell_oxygens):
            target_index = 0 if position == 0 else shell_oxygens[position - 1]
            water_block = _water_donating_to(
                coords[oxygen_index], coords[target_index], np.array([0.0, 0.0, 1.0])
            )
            coords[oxygen_index + 1] = water_block[1]
            coords[oxygen_index + 2] = water_block[2]

    reactant = Cluster(
        name=f"{dimer.name}+concerted-acid-{n_water}w-{family}-reactant",
        symbols=list(template.symbols),
        coords=coords,
        charge=template.charge,
        spin=template.spin,
        frozen_indices=list(template.frozen_indices),
        site_family=template.site_family,
        note="intact unprotonated bridge; H3O+ -> solvent relay -> Obr",
        roles=dict(template.roles),
    )

    product_coords = (
        coords.copy() if family == "bridge-donor-chain" else template.coords.copy()
    )
    # Dimer atom order is fixed: 1,3..8 are the attacked Si(OH)3 fragment.
    old_si = product_coords[1].copy()
    old_attacker = product_coords[ow_index].copy()
    separation = 1.15 * _unit(old_si - product_coords[0])
    for index in (1, 3, 4, 5, 6, 7, 8):
        product_coords[index] += separation
    attack_direction = _unit(old_attacker - old_si)
    new_attacker = product_coords[1] + 1.70 * attack_direction
    solvent_shift = new_attacker - old_attacker
    product_coords[ow_index:] += solvent_shift
    if family == "bridge-donor-chain":
        # Grotthuss-style physical-H relay: H1 moves from H3O+ to the last
        # shell water, and each shell donor proton moves one owner toward Obr.
        bridge_proton = shell_oxygens[0] + 1
        product_coords[bridge_proton] = product_coords[0] + R_O_H * _unit(
            product_coords[shell_oxygens[0]] - product_coords[0]
        )
        for position, oxygen_index in enumerate(shell_oxygens):
            previous_owner = 0 if position == 0 else shell_oxygens[position - 1]
            incoming_proton = (
                shell_oxygens[position + 1] + 1
                if position + 1 < len(shell_oxygens)
                else transferred_h
            )
            water_block = _water_centered(
                product_coords[oxygen_index],
                product_coords[oxygen_index] - product_coords[previous_owner],
            )
            product_coords[incoming_proton] = water_block[1]
            product_coords[oxygen_index + 2] = water_block[2]
        relay_h_indices = (transferred_h, *(oxygen + 1 for oxygen in shell_oxygens))
    else:
        product_coords[transferred_h] = product_coords[0] + R_O_H * _unit(
            product_coords[shell_oxygens[0]] - product_coords[0]
        )
        bridge_proton = transferred_h
        relay_h_indices = (transferred_h,)

    # Reorient the product Ow hydrogens away from both the attacked framework
    # and the translated shell. Pick the deterministic candidate with the
    # largest nearest-neighbor clearance; this is a geometry seed, not a gate.
    normal = np.cross(product_coords[1] - product_coords[0], attack_direction)
    if np.linalg.norm(normal) < 1.0e-8:
        normal = np.array([0.0, 0.0, 1.0])
    shell_center = np.mean(product_coords[list(shell_oxygens)], axis=0)
    candidate_directions = (
        new_attacker - product_coords[7],
        new_attacker - shell_center,
        new_attacker - product_coords[1],
        normal,
        -normal,
    )
    h2, h3 = ow_index + 2, ow_index + 3
    fixed = np.delete(product_coords, [ow_index, h2, h3], axis=0)
    other_oxygen_indices = [
        index
        for index, symbol in enumerate(template.symbols)
        if symbol == "O" and index != ow_index
    ]
    best_hydrogens = None
    best_score = (-1, -math.inf)
    for direction in candidate_directions:
        water_block = _water_centered(new_attacker, direction)
        hydrogens = np.asarray(water_block[1:])
        clearance = min(
            float(np.linalg.norm(hydrogens[0] - hydrogens[1])),
            float(
                np.min(
                    np.linalg.norm(hydrogens[:, None, :] - fixed[None, :, :], axis=2)
                )
            ),
        )
        oxygen_clearance = float(
            np.min(
                np.linalg.norm(
                    hydrogens[:, None, :]
                    - product_coords[other_oxygen_indices][None, :, :],
                    axis=2,
                )
            )
        )
        score = (int(oxygen_clearance >= 1.05), clearance)
        if score > best_score:
            best_score = score
            best_hydrogens = hydrogens
    assert best_hydrogens is not None
    product_coords[[h2, h3]] = best_hydrogens

    product = Cluster(
        name=f"{dimer.name}+concerted-acid-{n_water}w-{family}-product",
        symbols=list(template.symbols),
        coords=product_coords,
        charge=template.charge,
        spin=template.spin,
        frozen_indices=list(template.frozen_indices),
        site_family=template.site_family,
        note="hydrolyzed product; hydronium proton delivered to Obr during attack",
        roles=dict(template.roles),
    )
    return ConcertedRelayEndpoints(
        reactant=reactant,
        product=product,
        ow_index=ow_index,
        transferred_h_index=bridge_proton,
        relay_h_indices=relay_h_indices,
        solvent_oxygen_indices=solvent_oxygens,
    )


@dataclass(frozen=True)
class SeparatedRelayEndpoints:
    """Atom-matched endpoints with distinct acid donor and nucleophile roles."""

    reactant: Cluster
    product: Cluster
    ow_index: int
    donor_oxygen_index: int
    relay_oxygen_index: int
    spectator_oxygen_index: int
    donor_h_index: int
    transferred_h_index: int
    relay_h_indices: tuple[int, ...]
    solvent_oxygen_indices: tuple[int, ...]
    solvent_h_indices: tuple[int, ...]


def separated_acid_relay_endpoints(
    dimer: Cluster,
    *,
    n_water: int = SEPARATED_ACID_WATER_COUNT,
    family: str = SEPARATED_ACID_FAMILY,
) -> SeparatedRelayEndpoints:
    """Build A1f's one four-water donor/attacker-separated R/P pair.

    Atom order remains the A1e order: dimer, H3O+ ``O/H/H/H``, then
    three neutral-water ``O/H/H`` blocks.  The first neutral water occupies
    A1e's measured flank and attacks Si; a second water relays the donor proton
    to Obr; the last water solvates the donor/attacker edge.  No production
    coordinate is frozen.
    """
    if n_water != SEPARATED_ACID_WATER_COUNT:
        raise ValueError("separated acid relay requires exactly 4 waters")
    if family != SEPARATED_ACID_FAMILY:
        raise ValueError(f"separated acid relay family must be {SEPARATED_ACID_FAMILY}")

    # Reuse A1e's non-colliding four-oxygen ring and exact atom order, but
    # repartition its oxygen positions.  The old hydronium flank becomes the
    # neutral attacker; the opposite shell oxygen becomes H3O+; the bridge-side
    # shell water is the relay; and the remaining shell water is the spectator.
    a1e = concerted_acid_relay_endpoints(
        dimer,
        n_water=SEPARATED_ACID_WATER_COUNT,
        family="bridge-donor-chain",
    )
    donor_oxygen = len(dimer.symbols)
    attacker_oxygen = donor_oxygen + 4
    relay_oxygen = attacker_oxygen + 3
    spectator_oxygen = relay_oxygen + 3
    solvent_oxygens = (
        donor_oxygen,
        attacker_oxygen,
        relay_oxygen,
        spectator_oxygen,
    )
    solvent_hydrogens = (
        donor_oxygen + 1,
        donor_oxygen + 2,
        donor_oxygen + 3,
        attacker_oxygen + 1,
        attacker_oxygen + 2,
        relay_oxygen + 1,
        relay_oxygen + 2,
        spectator_oxygen + 1,
        spectator_oxygen + 2,
    )
    donor_h = donor_oxygen + 1
    bridge_h = relay_oxygen + 1

    old_attacker, old_relay, old_donor, old_spectator = a1e.solvent_oxygen_indices
    attacker_position = a1e.reactant.coords[old_attacker].copy()
    relay_position = a1e.reactant.coords[old_relay].copy()
    donor_position = a1e.reactant.coords[old_donor].copy()
    spectator_position = a1e.reactant.coords[old_spectator].copy()
    coords = a1e.reactant.coords.copy()

    hydronium_seed = hydronium()
    hydronium_relative = hydronium_seed.coords - hydronium_seed.coords[0]
    donor_rotation = _rotation_between(
        hydronium_relative[1], relay_position - donor_position
    )
    coords[donor_oxygen : donor_oxygen + 4] = (
        hydronium_relative @ donor_rotation.T + donor_position
    )
    coords[attacker_oxygen : attacker_oxygen + 3] = _water_centered(
        attacker_position,
        attacker_position - coords[1],
    )
    coords[relay_oxygen : relay_oxygen + 3] = _water_donating_to(
        relay_position,
        coords[0],
        np.array([0.0, 0.0, 1.0]),
    )
    coords[spectator_oxygen : spectator_oxygen + 3] = _water_centered(
        spectator_position,
        spectator_position - 0.5 * (donor_position + attacker_position),
    )

    sep_roles = dict(dimer.roles)
    used_role_names = set(sep_roles.values())
    for r_idx, r_name in (
        (attacker_oxygen, "Ow"),
        (attacker_oxygen + 1, "Hw1"),
        (attacker_oxygen + 2, "Hw2"),
        (donor_oxygen, "O_donor"),
        (relay_oxygen, "O_relay"),
        (spectator_oxygen, "O_spec"),
    ):
        if r_idx not in sep_roles and r_name not in used_role_names:
            sep_roles[r_idx] = r_name
            used_role_names.add(r_name)

    reactant = Cluster(
        name=f"{dimer.name}+{SEPARATED_ACID_FAMILY}-reactant",
        symbols=list(a1e.reactant.symbols),
        coords=coords,
        charge=a1e.reactant.charge,
        spin=a1e.reactant.spin,
        frozen_indices=list(a1e.reactant.frozen_indices),
        site_family=a1e.reactant.site_family,
        note=(
            "intact unprotonated bridge; H3O+ donor -> H2O relay -> Obr; "
            "distinct neutral H2O attacks Si"
        ),
        roles=dict(sep_roles),
    )

    product_coords = coords.copy()
    old_si = product_coords[1].copy()
    old_attacker_position = product_coords[attacker_oxygen].copy()
    separation = 1.15 * _unit(old_si - product_coords[0])
    for index in (1, 3, 4, 5, 6, 7, 8):
        product_coords[index] += separation
    attack_direction = _unit(old_attacker_position - old_si)
    new_attacker_position = product_coords[1] + 1.70 * attack_direction
    product_coords[attacker_oxygen] = new_attacker_position
    normal = np.cross(product_coords[1] - product_coords[0], attack_direction)
    if np.linalg.norm(normal) < 1.0e-8:
        normal = np.array([0.0, 0.0, 1.0])
    solvent_center = np.mean(
        product_coords[[donor_oxygen, relay_oxygen, spectator_oxygen]], axis=0
    )
    candidate_directions = (
        new_attacker_position - product_coords[7],
        new_attacker_position - solvent_center,
        new_attacker_position - product_coords[1],
        normal,
        -normal,
    )
    attacker_hydrogens = (attacker_oxygen + 1, attacker_oxygen + 2)
    fixed = np.delete(
        product_coords,
        [attacker_oxygen, *attacker_hydrogens],
        axis=0,
    )
    other_oxygen_indices = [
        index
        for index, symbol in enumerate(a1e.product.symbols)
        if symbol == "O" and index != attacker_oxygen
    ]
    best_hydrogens = None
    best_score = (-1, -math.inf)
    for direction in candidate_directions:
        water_block = _water_centered(new_attacker_position, direction)
        hydrogens = np.asarray(water_block[1:])
        clearance = min(
            float(np.linalg.norm(hydrogens[0] - hydrogens[1])),
            float(
                np.min(
                    np.linalg.norm(hydrogens[:, None, :] - fixed[None, :, :], axis=2)
                )
            ),
        )
        oxygen_clearance = float(
            np.min(
                np.linalg.norm(
                    hydrogens[:, None, :]
                    - product_coords[other_oxygen_indices][None, :, :],
                    axis=2,
                )
            )
        )
        score = (int(oxygen_clearance >= 1.05), clearance)
        if score > best_score:
            best_score = score
            best_hydrogens = hydrogens
    assert best_hydrogens is not None
    product_coords[list(attacker_hydrogens)] = best_hydrogens

    # Physical-H relay: donor H1 becomes a relay-water H, while relay H1
    # becomes Obr-H.  The distinct neutral attacker keeps both of its own H.
    product_coords[bridge_h] = product_coords[0] + R_O_H * _unit(
        product_coords[relay_oxygen] - product_coords[0]
    )
    donor_water = _water_centered(
        product_coords[donor_oxygen],
        product_coords[donor_oxygen] - product_coords[relay_oxygen],
    )
    product_coords[donor_oxygen + 2] = donor_water[1]
    product_coords[donor_oxygen + 3] = donor_water[2]
    relay_water = _water_centered(
        product_coords[relay_oxygen],
        product_coords[relay_oxygen] - product_coords[donor_oxygen],
    )
    product_coords[donor_h] = relay_water[1]
    product_coords[relay_oxygen + 2] = relay_water[2]
    spectator_water = _water_centered(
        product_coords[spectator_oxygen],
        product_coords[spectator_oxygen]
        - 0.5 * (product_coords[donor_oxygen] + product_coords[attacker_oxygen]),
    )
    product_coords[spectator_oxygen + 1 : spectator_oxygen + 3] = spectator_water[1:]

    product = Cluster(
        name=f"{dimer.name}+{SEPARATED_ACID_FAMILY}-product",
        symbols=list(a1e.product.symbols),
        coords=product_coords,
        charge=a1e.product.charge,
        spin=a1e.product.spin,
        frozen_indices=list(a1e.product.frozen_indices),
        site_family=a1e.product.site_family,
        note=(
            "hydrolyzed product; neutral attacker remains Si-bound while "
            "the donor/relay wire protonates Obr"
        ),
        roles=dict(sep_roles),
    )
    return SeparatedRelayEndpoints(
        reactant=reactant,
        product=product,
        ow_index=attacker_oxygen,
        donor_oxygen_index=donor_oxygen,
        relay_oxygen_index=relay_oxygen,
        spectator_oxygen_index=spectator_oxygen,
        donor_h_index=donor_h,
        transferred_h_index=bridge_h,
        relay_h_indices=(donor_h, bridge_h),
        solvent_oxygen_indices=solvent_oxygens,
        solvent_h_indices=solvent_hydrogens,
    )


@dataclass(frozen=True)
class BridgeSideHydroniumEndpoints:
    """A1g endpoints with bridge-side H3O+ and a distinct neutral attacker."""

    reactant: Cluster
    product: Cluster
    ow_index: int
    hydronium_oxygen_index: int
    outer_solvator_oxygen_index: int
    spectator_oxygen_index: int
    migrated_h_index: int
    transferred_h_index: int
    hydronium_h_indices: tuple[int, ...]
    relay_h_indices: tuple[int, ...]
    solvent_oxygen_indices: tuple[int, ...]
    solvent_h_indices: tuple[int, ...]


def bridge_side_hydronium_endpoints(
    dimer: Cluster,
    *,
    n_water: int = BRIDGE_SIDE_ACID_WATER_COUNT,
    family: str = BRIDGE_SIDE_ACID_FAMILY,
) -> BridgeSideHydroniumEndpoints:
    """Build A1g's one four-water direct hydronium-transfer R/P pair.

    This is the topology selected by A1f's unconstrained reactant. Atom order
    remains unchanged: the former outer donor becomes neutral, the measured
    flank water remains the neutral attacker, and physical H16 moves onto the
    bridge-side solvent oxygen. The product transfers that hydronium's existing
    bridge-facing H directly to Obr; no donor/relay identity is relabelled and
    no production coordinate is constrained.
    """
    if n_water != BRIDGE_SIDE_ACID_WATER_COUNT:
        raise ValueError("bridge-side acid relay requires exactly 4 waters")
    if family != BRIDGE_SIDE_ACID_FAMILY:
        raise ValueError(
            f"bridge-side acid relay family must be {BRIDGE_SIDE_ACID_FAMILY}"
        )

    a1f = separated_acid_relay_endpoints(dimer)
    outer_solvator = a1f.donor_oxygen_index
    attacker = a1f.ow_index
    hydronium_oxygen = a1f.relay_oxygen_index
    spectator = a1f.spectator_oxygen_index
    migrated_h = a1f.donor_h_index
    original_bridge_h = a1f.transferred_h_index

    reactant_coords = a1f.reactant.coords.copy()
    # Seed the exact physical-H migration selected by A1f. The new O-H vector
    # points back toward the now-neutral outer solvator, matching the direction
    # taken by H16 in A1f's optimized endpoint while keeping the bridge-facing
    # hydronium proton free to reorganize during unconstrained optimization.
    reactant_coords[migrated_h] = reactant_coords[hydronium_oxygen] + R_O_H * _unit(
        reactant_coords[outer_solvator] - reactant_coords[hydronium_oxygen]
    )
    reactant = Cluster(
        name=f"{dimer.name}+{BRIDGE_SIDE_ACID_FAMILY}-reactant",
        symbols=list(a1f.reactant.symbols),
        coords=reactant_coords,
        charge=a1f.reactant.charge,
        spin=a1f.reactant.spin,
        frozen_indices=list(a1f.reactant.frozen_indices),
        site_family=a1f.reactant.site_family,
        note=(
            "intact bridge; bridge-side H3O+ carries migrated physical H; "
            "distinct neutral H2O attacks Si"
        ),
        roles=dict(a1f.reactant.roles),
    )

    # A1f already built the exact collision-safe atom-matched product selected
    # by this topology. H16's migration makes the bridge-side oxygen H3O+;
    # its bridge-facing H23 then transfers directly to Obr while H16 remains
    # on the resulting neutral water. No outer-donor-to-relay step remains.
    product_coords = a1f.product.coords.copy()
    product = Cluster(
        name=f"{dimer.name}+{BRIDGE_SIDE_ACID_FAMILY}-product",
        symbols=list(a1f.product.symbols),
        coords=product_coords,
        charge=a1f.product.charge,
        spin=a1f.product.spin,
        frozen_indices=list(a1f.product.frozen_indices),
        site_family=a1f.product.site_family,
        note=(
            "hydrolyzed product; bridge-facing hydronium H is on Obr, the "
            "migrated H remains on neutral water, and the distinct attacker "
            "remains Si-bound"
        ),
        roles=dict(a1f.product.roles),
    )
    return BridgeSideHydroniumEndpoints(
        reactant=reactant,
        product=product,
        ow_index=attacker,
        hydronium_oxygen_index=hydronium_oxygen,
        outer_solvator_oxygen_index=outer_solvator,
        spectator_oxygen_index=spectator,
        migrated_h_index=migrated_h,
        transferred_h_index=original_bridge_h,
        hydronium_h_indices=(
            migrated_h,
            hydronium_oxygen + 1,
            hydronium_oxygen + 2,
        ),
        relay_h_indices=(
            migrated_h,
            hydronium_oxygen + 1,
            hydronium_oxygen + 2,
        ),
        solvent_oxygen_indices=(
            outer_solvator,
            attacker,
            hydronium_oxygen,
            spectator,
        ),
        solvent_h_indices=a1f.solvent_h_indices,
    )


BENCHMARKS = {
    "water": water,
    "hydronium": hydronium,
    "hydroxide": hydroxide,
    "silicic-acid": silicic_acid,
    "disilicate": disilicate,
    "aluminosilicate-dimer": aluminosilicate_dimer,
}
