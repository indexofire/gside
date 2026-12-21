"""Named per-layer databases: resolution, enumeration, and validation.

Every identification layer owns one tier directory — ``D1_marker``,
``D2_ani``, ``D3_mash``, ``D4_sourmash`` or ``D5_gtdbtk`` — and databases
live **inside** it, one subdirectory per database: the ``default`` database
plus any number of named ones (``data/db/D1_marker/default``,
``data/db/D1_marker/cpin``). The (layer, name) pair is unique because names
are unique inside a single directory. A ``-d/--db`` value resolves as:

1. an existing directory path → used directly (layout must validate);
2. the reserved name ``default`` → ``<root>/<tier>/default``;
3. a name → ``<root>/<tier>/<name>``.

``LAYER:NAME`` qualifies a selection when several database-capable layers run
in one invocation (``-m marker+ani``); the prefix accepts the canonical layer
name or a legacy mode spelling (``panel:`` == ``ani:``, ``mash_refseq:`` ==
``mash:``). All five layers support named databases, including ``gtdbtk``
(whose D5 entries point at external GTDB-Tk reference data).
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import yaml

from gside import config

#: Canonical identification layers, in D1..D5 order.
LAYER_MODES: tuple[str, ...] = ("marker", "ani", "mash", "sourmash", "gtdbtk")

# Backwards-compatible name for the layer → family map. Families are now
# identical to layer names; keeping the mapping avoids a second vocabulary.
FAMILY_BY_MODE: dict[str, str] = {mode: mode for mode in LAYER_MODES}

# Legacy mode spellings accepted in ``-d MODE:`` prefixes and normalized to
# the canonical names (which mirror the tier directories).
_FAMILY_ALIAS: dict[str, str] = {"panel": "ani", "mash_refseq": "mash", "mini": "marker"}

_TIER_DIR_BY_MODE: dict[str, str] = {
    "marker": "D1_marker",
    "ani": "D2_ani",
    "mash": "D3_mash",
    "sourmash": "D4_sourmash",
    "gtdbtk": "D5_gtdbtk",
}

DEFAULT_NAME = "default"

__all__ = [
    "DbChoice",
    "FAMILY_BY_MODE",
    "LAYER_MODES",
    "DEFAULT_NAME",
    "default_db_dir",
    "enumerate_databases",
    "gtdbtk_data_dir",
    "layout_valid",
    "parse_db_value",
    "resolve_db",
    "resolve_selections",
    "tier_dir",
    "validate_database",
]


@dataclass(frozen=True)
class DbChoice:
    """One resolved database for one layer."""

    mode: str
    name: str
    path: Path
    ready: bool = True


def _effective_root(root: str | Path | None) -> Path:
    return Path(root) if root else config.SPECIES_DB_DIR


def tier_dir(mode: str, root: str | Path | None = None) -> Path:
    """The layer's tier directory (``D1_marker`` … ``D5_gtdbtk``)."""
    return _effective_root(root) / _TIER_DIR_BY_MODE[mode]


def default_db_dir(mode: str, root: str | Path | None = None) -> Path:
    """The layer's default database: ``<root>/<tier>/default``."""
    return tier_dir(mode, root) / DEFAULT_NAME


def _layout_requirements(mode: str) -> tuple[tuple[str, ...], ...]:
    """Alternative file groups that make a directory valid for *mode*.

    Marker databases keep the stricter ``MarkerDatabase`` contract (checked
    directly in :func:`layout_valid`); the groups below mirror
    ``db._COMPONENTS`` readiness probes for the sketch families. GTDB-Tk
    databases are pointers to external reference data and are validated by
    :func:`gtdbtk_data_dir` instead.
    """
    if mode == "ani":
        return (("panel.sketch/sketches.db",), ("panel.sketch",))
    if mode == "mash":
        return (("mash.msh",), ("payload.bin",))
    raise ValueError(f"{mode} does not support named databases")


def _metadata_mapping(path: Path) -> dict[str, object]:
    metadata_path = path / "metadata.yaml"
    if not metadata_path.is_file():
        return {}
    try:
        loaded = yaml.safe_load(metadata_path.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        return {}
    return loaded if isinstance(loaded, dict) else {}


def _looks_like_gtdbtk_data(path: Path) -> bool:
    """True when *path* has the landmark directories of a GTDB-Tk release."""
    return (
        path.is_dir()
        and (path / "taxonomy").is_dir()
        and ((path / "markers").is_dir() or (path / "pplacer").is_dir())
    )


def gtdbtk_data_dir(path: str | Path) -> Path | None:
    """Resolve a ``D5_gtdbtk`` entry to its GTDB-Tk reference directory.

    A D5 database is deliberately a *pointer*: GTDB-Tk data is ~98GB and is
    installed with the official GTDB-Tk tooling, not copied by gside. The
    entry may be:

    * a directory with ``metadata.yaml`` declaring ``data_path`` (absolute or
      relative to the entry);
    * a symlink (or directory) that itself contains the GTDB-Tk landmarks
      ``taxonomy/`` plus ``markers/`` or ``pplacer/``.
    """
    entry = Path(path).expanduser()
    if not entry.is_dir():
        return None
    metadata = _metadata_mapping(entry)
    raw = str(metadata.get("data_path") or "").strip()
    if raw:
        candidate = Path(raw).expanduser()
        if not candidate.is_absolute():
            candidate = entry / candidate
        if _looks_like_gtdbtk_data(candidate):
            return candidate.resolve()
    if _looks_like_gtdbtk_data(entry):
        return entry.resolve()
    return None


def layout_valid(mode: str, path: Path) -> bool:
    """True when *path* holds a usable database of *mode*'s family."""
    if not path.is_dir():
        return False
    if mode == "marker":
        from gside.marker_db import MarkerDatabase

        try:
            MarkerDatabase.from_path(path)
        except ValueError:
            return False
        return True
    if mode == "gtdbtk":
        return gtdbtk_data_dir(path) is not None
    if mode == "sourmash":
        lineages = (path / "lineages.csv").is_file()
        rocksdb = (path / "gtdb-k31.rocksdb").is_dir()
        signature_zip = (path / "gtdb-reps-k31.zip").is_file()
        return lineages and (rocksdb or signature_zip)
    groups = _layout_requirements(mode)
    return any(all((path / rel).exists() for rel in group) for group in groups)


def validate_database(mode: str, path: str | Path) -> list[str]:
    """Human-readable validation errors for a *mode* database directory.

    Empty list means valid. Shared by ``gside db add`` and ``db check -t``;
    marker databases use the full ``MarkerDatabase`` contract, while the
    other layers check their required layout files/pointers.
    """
    mode = _FAMILY_ALIAS.get(mode, mode)
    if mode not in LAYER_MODES:
        return [f"unknown layer {mode!r}; expected one of: {', '.join(LAYER_MODES)}"]
    root = Path(path).expanduser()
    if not root.is_dir():
        return [f"database path is not a directory: {root}"]
    if mode == "marker":
        missing = [
            name for name in ("markers.fasta", "marker_rules.yaml") if not (root / name).is_file()
        ]
        if missing:
            return [
                f"marker database {root} must contain markers.fasta and"
                f" marker_rules.yaml (missing: {', '.join(missing)})"
            ]
        from gside.marker_db import MarkerDatabase

        try:
            database = MarkerDatabase.from_path(root)
        except ValueError as exc:
            return [str(exc)]
        return database.validate()
    if mode == "gtdbtk":
        if gtdbtk_data_dir(root) is not None:
            return []
        return [
            f"{root} is not GTDB-Tk reference data: expected taxonomy/ plus"
            " markers/ or pplacer/, or metadata.yaml with data_path"
        ]
    if mode == "sourmash":
        errors: list[str] = []
        if not (root / "lineages.csv").is_file():
            errors.append(f"missing lineages.csv under {root}")
        if not ((root / "gtdb-reps-k31.zip").is_file() or (root / "gtdb-k31.rocksdb").is_dir()):
            errors.append(f"missing gtdb-reps-k31.zip or gtdb-k31.rocksdb/ under {root}")
        return errors
    groups = _layout_requirements(mode)
    if any(all((root / rel).exists() for rel in group) for group in groups):
        return []
    expected = " or ".join("/".join(group) for group in groups)
    return [f"missing {mode} database files under {root}: expected {expected}"]


def parse_db_value(value: str) -> tuple[str | None, str]:
    """``MODE:NAME`` → (mode, name); a bare name or path → (None, value)."""
    raw = value.strip()
    if not raw or raw.endswith(":") or raw.startswith(":"):
        raise ValueError(f"empty database name in {value!r}")
    if ":" in raw:
        mode, _, name = raw.partition(":")
        return mode.strip(), name.strip()
    return None, raw


def _available_names(mode: str, root: Path) -> list[str]:
    tier = root / _TIER_DIR_BY_MODE[mode]
    if not tier.is_dir():
        return []
    return sorted(
        child.name
        for child in tier.iterdir()
        if child.is_dir()
        and layout_valid(mode, child)
        and child.name != DEFAULT_NAME
        and not child.name.startswith(".")
    )


def resolve_db(mode: str, value: str, root: str | Path | None = None) -> DbChoice:
    """Resolve one ``-d`` value for *mode* into a concrete database directory."""
    mode = _FAMILY_ALIAS.get(mode, mode)
    if mode not in FAMILY_BY_MODE:
        raise ValueError(
            f"{mode} does not support named databases; pick one of: {', '.join(LAYER_MODES)}"
        )
    base = _effective_root(root)
    tier = base / _TIER_DIR_BY_MODE[mode]
    raw = value.strip()

    candidate = Path(raw).expanduser()
    if candidate.is_dir():
        if not layout_valid(mode, candidate):
            raise ValueError(f"{candidate} is not a valid {mode} database")
        return DbChoice(mode=mode, name=candidate.name, path=candidate.resolve())

    if raw == DEFAULT_NAME:
        path = tier / DEFAULT_NAME
        return DbChoice(mode=mode, name=DEFAULT_NAME, path=path, ready=layout_valid(mode, path))

    named = tier / raw
    if named.is_dir() and not layout_valid(mode, named):
        raise ValueError(f"{named} is not a valid {mode} database")
    if not layout_valid(mode, named):
        available = _available_names(mode, base)
        hint = f"; available: {', '.join([DEFAULT_NAME, *available])}" if available else ""
        raise ValueError(f"no {mode} database named {raw!r} under {tier}{hint}")
    return DbChoice(mode=mode, name=raw, path=named)


def resolve_selections(
    values: list[str] | tuple[str, ...],
    modes: list[str] | tuple[str, ...],
    root: str | Path | None = None,
) -> dict[str, list[DbChoice]]:
    """Resolve every ``-d`` value against the invocation's mode list.

    Unqualified names need exactly one database-capable mode in the
    invocation; qualified names must name one of the invocation's modes.
    Duplicates collapse in first-seen order.
    """
    active_family_modes = [m for m in modes if m in FAMILY_BY_MODE]
    resolved: dict[str, list[DbChoice]] = {}
    seen: dict[str, list[Path]] = {}
    for value in values:
        mode, name = parse_db_value(value)
        if mode is not None:
            mode = _FAMILY_ALIAS.get(mode, mode)
        if mode is None and len(active_family_modes) == 1:
            mode = active_family_modes[0]
        if mode is None:
            if not active_family_modes:
                raise ValueError(
                    "no mode in this invocation supports named databases "
                    f"(supported: {', '.join(LAYER_MODES)})"
                )
            raise ValueError(
                "several database-capable modes in this invocation "
                f"({', '.join(active_family_modes)}); qualify the database: "
                "e.g. --db marker:food --db ani:lab2026"
            )
        if mode not in modes:
            raise ValueError(
                f"--db {value!r} names mode {mode!r}, which is not part of this invocation "
                f"({', '.join(modes)})"
            )
        choice = resolve_db(mode, name, root=root)
        known = seen.setdefault(mode, [])
        if choice.path not in known:
            known.append(choice.path)
            resolved.setdefault(mode, []).append(choice)
    return resolved


def enumerate_databases(root: str | Path | None = None) -> dict[str, list[DbChoice]]:
    """Default database + every valid named database, per layer."""
    base = _effective_root(root)
    databases: dict[str, list[DbChoice]] = {}
    for mode in LAYER_MODES:
        tier = base / _TIER_DIR_BY_MODE[mode]
        default = tier / DEFAULT_NAME
        entries = [
            DbChoice(mode=mode, name=DEFAULT_NAME, path=default, ready=layout_valid(mode, default))
        ]
        entries.extend(
            DbChoice(mode=mode, name=name, path=tier / name)
            for name in _available_names(mode, base)
        )
        databases[mode] = entries
    return databases
