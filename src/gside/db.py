"""Database management — download, build, and status for gside reference DBs.

Download paths (in priority order):
  1. GitHub Release: pre-built sketch (fast, ~130MB)
  2. Zenodo: community mash sketch (~179MB)
  3. Build from manifest: download genomes from NCBI + build skani sketch

Layers (D1..D5, matching the scan modes):
  marker    marker rules + sequences (ships with the package)
  ani       curated reference panel (skani sketch)
  mash      RefSeq MinHash sketch
  sourmash  GTDB gather database
  gtdbtk    external GTDB-Tk reference data (registered by symlink)
  all       ani + mash (convenience group for the sketch downloads)
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import tarfile
import urllib.request
from collections.abc import Callable
from enum import StrEnum
from pathlib import Path
from typing import Any

from rich import box
from rich.console import Console
from rich.table import Table

from .config import BUNDLED_DB_ROOT, GTDB_DB, SPECIES_DB_DIR, db_root_source, which

_MANIFEST_DIR = SPECIES_DB_DIR / "D2_ani" / "manifests"

PANEL_RELEASE_URL = (
    "https://github.com/indexofire/gside/releases/download/db-v0.2/panel.sketch.tar.gz"
)
MASH_ZENODO_URL = "https://zenodo.org/records/22664519/files/RefSeqSketches_237.msh.gz"
MASH_MD5 = "dee53b23af3ab120333f9eb1b95ae60f"
# Pinned SHA256 digests (hex) of downloaded artifacts. An empty string means
# no checksum is pinned yet; _verify_sha256 prints a warning and skips.
PANEL_SHA256 = "fa6091bcf94042710f8136fc2cbbb995ae1f6486b536d65a3f2d9578c78774a8"
# Upstream publishes no digest for the 3.9GB signature zip; this value was
# pinned after a locally verified download (2026-10-21): complete size, zip
# integrity, 143,385 k=31 DNA signatures, CC0. Override at runtime with
# GSIDE_SOURMASH_SIG_SHA256=<hex>.
SOURMASH_SIG_SHA256 = "6f3cc74f0bdcf6f84466ba91f87d6f2bf30081d5814bdf006cafd1e9cbbeada9"
SOURMASH_LINEAGES_SHA256 = "98bceab27a50f08b2f777ca7bdfb57c88aabe5ce1fa54cfb103dd0ad51b67624"
SOURMASH_FARM_BASE = "https://farm.cse.ucdavis.edu/~ctbrown/sourmash-db/gtdb-rs226"
SOURMASH_SIG_URL = f"{SOURMASH_FARM_BASE}/gtdb-rs226-reps.k31.sig.zip"
SOURMASH_LINEAGES_URL = f"{SOURMASH_FARM_BASE}/gtdb-rs226-reps.lineages.csv"
SOURMASH_ZIP_NAME = "gtdb-reps-k31.zip"
SOURMASH_ROCKSDB_NAME = "gtdb-k31.rocksdb"
SOURMASH_ROCKSDB_SIDECAR = "gtdb-k31.rocksdb.json"
_SOURMASH_INDEX_FORMATS = ("zip", "rocksdb")
_TIERS: dict[str, dict[str, Any]] = {
    "marker": {
        "description": "Marker rules + sequences (bundled)",
        "size": "~1MB",
        "items": ["D1_marker"],
    },
    "ani": {
        "description": "Curated reference panel for ANI (skani)",
        "size": "~130MB sketch / ~1GB genomes",
        "items": ["D2_ani"],
    },
    "mash": {
        "description": "RefSeq MinHash sketch",
        "size": "~179MB",
        "items": ["D3_mash"],
    },
    "sourmash": {
        "description": "GTDB gather database (sourmash, sketch k=31)",
        "size": "~3.9GB",
        "items": ["D4_sourmash"],
    },
    "gtdbtk": {
        "description": (
            "External GTDB-Tk reference data (register with --source or GTDBTK_DATA_PATH)"
        ),
        "size": "~98GB (external)",
        "items": ["D5_gtdbtk"],
        "help_url": "https://ecogenomics.github.io/GTDBTk/",
    },
    "all": {
        "description": "ani + mash (convenience group; excludes sourmash and gtdbtk)",
        "size": "~310MB sketches",
        "items": ["D2_ani", "D3_mash"],
    },
}

# Which query kinds each layer's engine accepts (documented in `db status`
# and `db list` so users can see FASTA-only layers before choosing a mode).
_TIER_INPUTS: dict[str, str] = {
    "marker": "FASTA/FASTQ",
    "ani": "FASTA",
    "mash": "FASTA/FASTQ",
    "sourmash": "FASTA/FASTQ",
    "gtdbtk": "FASTA",
    "all": "FASTA/FASTQ",
}

# Legacy setup spellings accepted by `db setup` and normalized to layers.
_LEGACY_TIER_NAMES: dict[str, str] = {
    "mini": "marker",
    "panel": "ani",
    "mash_refseq": "mash",
}


_DOWNLOAD_TIMEOUT = 3600
_CHUNK = 1024 * 1024


class DbReadiness(StrEnum):
    """Explicit readiness label rendered in database tables."""

    READY = "ready"
    MISSING = "missing"


def _is_setup_error(message: str) -> bool:
    """Single predicate distinguishing setup error messages from success."""
    return "ERROR" in message


_COMPONENTS: dict[str, tuple[str, str, list[list[tuple[str, Callable[[Path], bool]]]]]] = {
    "marker": ("marker", "D1_marker", [[("default/markers.fasta", Path.exists)]]),
    "ani": (
        "ani",
        "D2_ani",
        [
            # skani 0.4 renamed the database files (sketches.db2, index.db2).
            [("default/panel.sketch/sketches.db2", Path.exists)],
            [("default/panel.sketch/sketches.db", Path.exists)],
            [("default/panel.sketch", Path.is_file)],
        ],
    ),
    "mash": (
        "mash",
        "D3_mash",
        [[("default/mash.msh", Path.exists)], [("default/payload.bin", Path.exists)]],
    ),
    "sourmash": (
        "sourmash",
        "D4_sourmash",
        [
            [
                ("default/gtdb-k31.rocksdb", Path.is_dir),
                ("default/lineages.csv", Path.exists),
            ],
            [
                ("default/gtdb-reps-k31.zip", Path.exists),
                ("default/lineages.csv", Path.exists),
            ],
        ],
    ),
    # GTDB-Tk entries point at external reference data; readiness is decided
    # by the D5 layout validator instead of fixed files.
    "gtdbtk": ("gtdbtk", "D5_gtdbtk", []),
}


def ensure_db_root(root: Path | str | None = None) -> Path:
    """Create the database root when absent (private: 0o700, gspec recipe).

    Databases affect identification results, so a fresh root is owner-only
    by default; sharing it across users is an explicit chmod/ACL decision.
    """
    target = SPECIES_DB_DIR if root is None else Path(root)
    target.mkdir(mode=0o700, parents=True, exist_ok=True)
    return target


def ensure_marker_seed(root: Path | str | None = None) -> list[str]:
    """Copy the wheel-bundled ``D1_marker`` databases into *root* when missing.

    Fresh installs resolve the root to the user's XDG data dir, which starts
    empty; the wheel ships the marker tier as a seed so marker mode (and the
    gseek's first-use index build, which needs a writable cache directory) works before
    any ``gside db setup``. Returns the database names it copied. Best-effort:
    copy failures are swallowed — a read-only root only loses seeding, the
    command itself keeps reporting whatever is actually on disk.
    """
    target_root = (SPECIES_DB_DIR if root is None else Path(root)).expanduser()
    bundled = BUNDLED_DB_ROOT / "D1_marker"
    if not bundled.is_dir():
        return []
    materialized: list[str] = []
    for bundled_db in sorted(bundled.iterdir()):
        if not bundled_db.is_dir():
            continue
        target = target_root / "D1_marker" / bundled_db.name
        if target.exists():
            continue
        try:
            ensure_db_root(target_root)
            shutil.copytree(bundled_db, target)
        except OSError:
            continue
        materialized.append(bundled_db.name)
    return materialized


def _component_ready(component: str, *, bundled: bool = True) -> bool:
    _, dir_name, groups = _COMPONENTS[component]
    if component == "gtdbtk":
        from gside.db_registry import layout_valid

        return layout_valid("gtdbtk", SPECIES_DB_DIR / dir_name / "default")

    def any_group(base: Path) -> bool:
        return any(all(pred(base / rel) for rel, pred in group) for group in groups)

    if any_group(SPECIES_DB_DIR / dir_name):
        return True
    # The marker layer also ships inside the wheel: a fresh install whose root
    # has not been seeded yet can still serve it from the bundled copy.
    return bundled and component == "marker" and any_group(BUNDLED_DB_ROOT / dir_name)


def _check_ani() -> bool:
    return _component_ready("ani")


def _check_mash() -> bool:
    return _component_ready("mash")


def _check_sourmash() -> bool:
    return _component_ready("sourmash")


def _check_gtdbtk() -> bool:
    return _component_ready("gtdbtk")


def db_status() -> dict[str, dict[str, Any]]:
    return {
        component: {
            "ready": _component_ready(component),
            "path": str(SPECIES_DB_DIR / dir_name / "default"),
            "layer": tier,
            "inputs": _TIER_INPUTS[component],
        }
        for component, (tier, dir_name, _probes) in _COMPONENTS.items()
    }


def _canonical_tier(tier: str) -> str:
    """Normalize a setup target: legacy names → canonical layer names."""
    name = tier.strip()
    return _LEGACY_TIER_NAMES.get(name, name)


def db_setup(tier: str = "ani", source: str = "", index_format: str = "zip") -> dict[str, str]:
    """Install/register one layer's default database (legacy tier names normalize)."""
    tier = _canonical_tier(tier)
    if tier not in _TIERS:
        raise ValueError(f"unknown layer {tier!r}; expected one of {sorted(_TIERS)}")
    if index_format not in _SOURMASH_INDEX_FORMATS:
        raise ValueError(
            f"unknown index format {index_format!r}; expected"
            f" one of {list(_SOURMASH_INDEX_FORMATS)}"
        )
    if index_format == "rocksdb" and tier != "sourmash":
        raise ValueError("--index-format rocksdb is only available for sourmash")

    # Installers are resolved by name at call time on purpose: tests monkeypatch
    # the module-level downloaders, so they must not be captured in a table.
    results: dict[str, str] = {}
    if tier == "marker":
        # Always check for missing bundled marker entries (default + cpin),
        # even when the default is already present, so ``marker:cpin`` can
        # materialize its sibling on an existing root.
        seeded = ensure_marker_seed()
        if seeded:
            results["marker"] = f"materialized from bundled marker data: {', '.join(seeded)}"
        elif _component_ready("marker", bundled=False):
            results["marker"] = "already ready"
        else:
            results["marker"] = "ERROR: bundled marker database is not available"
    if tier in ("ani", "all"):
        results["ani"] = _setup_component("ani", _install_panel, source)
    if tier in ("mash", "all"):
        results["mash"] = _setup_component("mash", _download_mash_zenodo, source)
    if tier == "sourmash":
        results["sourmash"] = _setup_sourmash(source, index_format)
    if tier == "gtdbtk":
        results["gtdbtk"] = _setup_gtdbtk(source)
    return results


def _sourmash_default_dir() -> Path:
    return SPECIES_DB_DIR / "D4_sourmash" / "default"


def _sourmash_zip_ready(default_dir: Path) -> bool:
    return (default_dir / SOURMASH_ZIP_NAME).is_file() and (default_dir / "lineages.csv").is_file()


def _setup_sourmash(source: str, index_format: str) -> str:
    """Install the sourmash layer, optionally building its rocksdb index."""
    default_dir = _sourmash_default_dir()
    messages: list[str] = []
    if not _sourmash_zip_ready(default_dir) and not _component_ready("sourmash"):
        if source:
            message = _copy_from_source(source, "D4_sourmash")
        else:
            message = _setup_component("sourmash", _download_sourmash_farm, "")
        if _is_setup_error(message):
            return message
        messages.append(message)
    if index_format == "rocksdb":
        build = _build_sourmash_rocksdb(default_dir)
        if _is_setup_error(build):
            return build
        messages.append(build)
    return "; ".join(messages) if messages else "already ready"


def _write_rocksdb_sidecar(target: Path) -> tuple[int, str]:
    """Write gseek's size+tree hash next to a rocksdb index."""
    from gseek.provenance import directory_size, sha256_tree

    size = directory_size(target)
    digest = sha256_tree(target)
    payload = {"size": size, "sha256": digest, "algorithm": "gseek.tree/1"}
    target.with_name(f"{target.name}.json").write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )
    return size, digest


def _build_sourmash_rocksdb(default_dir: Path, *, force: bool = False) -> str:
    """Build ``gtdb-k31.rocksdb`` from the packaged signature zip."""
    target = default_dir / SOURMASH_ROCKSDB_NAME
    sidecar = default_dir / SOURMASH_ROCKSDB_SIDECAR
    if target.is_dir() and not force:
        if sidecar.is_file():
            return "already ready (rocksdb)"
        try:
            _write_rocksdb_sidecar(target)
        except Exception as exc:
            return f"ERROR: rocksdb sidecar failed: {exc}"
        return "rocksdb index already present (sidecar written)"
    zip_path = default_dir / SOURMASH_ZIP_NAME
    if not zip_path.is_file():
        return (
            f"ERROR: {zip_path} not found; run: gside db setup --tier sourmash"
            " (downloads gtdb-reps-k31.zip first)"
        )
    sourmash = which("sourmash")
    if not sourmash:
        return "ERROR: sourmash not found (install sourmash>=4.9 or point GSIDE_PIXI_BIN)"
    tmp = default_dir / f".{SOURMASH_ROCKSDB_NAME}.tmp"
    if tmp.exists():
        shutil.rmtree(tmp)
    print("  building sourmash rocksdb index (this can take several minutes)...")
    try:
        proc = subprocess.run(
            [sourmash, "index", "-F", "rocksdb", "-k", "31", str(tmp), str(zip_path)],
            timeout=_DOWNLOAD_TIMEOUT,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        shutil.rmtree(tmp, ignore_errors=True)
        return f"ERROR: sourmash index failed: {exc}"
    if proc.returncode != 0:
        shutil.rmtree(tmp, ignore_errors=True)
        return f"ERROR: sourmash index failed (exit {proc.returncode})"
    if target.exists():
        shutil.rmtree(target)
    tmp.rename(target)
    try:
        _write_rocksdb_sidecar(target)
    except Exception as exc:
        return f"ERROR: rocksdb built but sidecar failed: {exc}"
    return "built rocksdb index from gtdb-reps-k31.zip"


def db_index(
    tier: str = "sourmash", index_format: str = "rocksdb", *, force: bool = False
) -> dict[str, str]:
    """Build an auxiliary index for an existing database."""
    tier = _canonical_tier(tier)
    if index_format not in _SOURMASH_INDEX_FORMATS:
        raise ValueError(
            f"unknown index format {index_format!r}; expected"
            f" one of {list(_SOURMASH_INDEX_FORMATS)}"
        )
    if index_format != "rocksdb":
        raise ValueError("db index currently supports only: rocksdb")
    if tier != "sourmash":
        raise ValueError("db index currently supports only: sourmash")
    return {"sourmash": _build_sourmash_rocksdb(_sourmash_default_dir(), force=force)}


_DB_NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")


def _remove_db_path(path: Path) -> None:
    if path.is_symlink() or path.is_file():
        path.unlink()
    elif path.is_dir():
        shutil.rmtree(path)


def _swap_staged_database(staging: Path, target: Path, *, force: bool) -> None:
    """Move *staging* into *target*, keeping a backup until the swap succeeds."""
    backup: Path | None = None
    if target.exists() or target.is_symlink():
        if not force:
            raise ValueError(f"database already exists: {target} (pass --force to replace it)")
        backup = target.parent / f".{target.name}.old-{os.getpid()}"
        _remove_db_path(backup)
        target.rename(backup)
    try:
        staging.rename(target)
    except BaseException:
        if backup is not None and (backup.exists() or backup.is_symlink()):
            backup.rename(target)
        raise
    if backup is not None:
        _remove_db_path(backup)


def db_add(layer: str, source: str | Path, name: str, *, force: bool = False) -> Path:
    """Validate and import a custom database directory under its layer.

    The source directory is validated with
    :func:`gside.db_registry.validate_database` before anything is written;
    marker/ani/mash/sourmash are copied into ``<root>/D<layer>/<name>/`` and
    gtdbtk is registered as a symlink (its reference data is external).
    """
    layer = _canonical_tier(layer)
    if layer not in _COMPONENTS:
        raise ValueError(f"unknown layer {layer!r}; expected one of: {', '.join(_COMPONENTS)}")
    if not _DB_NAME_RE.fullmatch(name) or ".." in name:
        raise ValueError(
            f"invalid database name {name!r}: use letters, digits, '.', '_' or '-'"
            " (no path separators or '..')"
        )
    src = Path(source).expanduser().resolve()
    if not src.is_dir():
        raise ValueError(f"input must be a directory: {src}")

    from .db_registry import validate_database

    errors = validate_database(layer, src)
    if errors:
        details = "\n".join(f"  - {error}" for error in errors)
        raise ValueError(f"invalid {layer} database {src}:\n{details}")

    target = SPECIES_DB_DIR / _COMPONENTS[layer][1] / name
    if target.parent == src or target.parent.is_relative_to(src):
        raise ValueError(f"input directory must not contain the destination: {target}")
    if (target.exists() or target.is_symlink()) and not force:
        raise ValueError(f"database already exists: {target} (pass --force to replace it)")

    ensure_db_root()
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = target.parent / f".{name}.add-{os.getpid()}"
    _remove_db_path(staging)
    try:
        if layer == "gtdbtk":
            staging.symlink_to(src, target_is_directory=True)
        else:
            shutil.copytree(src, staging)
        _swap_staged_database(staging, target, force=force)
    except BaseException:
        _remove_db_path(staging)
        raise
    return target


def _setup_component(component: str, install: Callable[[Path], str], source: str = "") -> str:
    if _component_ready(component):
        return "already ready"

    dir_name = _COMPONENTS[component][1]
    if source:
        return _copy_from_source(source, dir_name)

    dst = SPECIES_DB_DIR / dir_name
    ensure_db_root()
    dst.mkdir(parents=True, exist_ok=True)
    return install(dst)


def _gtdbtk_source(source: str) -> Path | None:
    """Resolve a ``--source`` value to GTDB-Tk reference data or a D5 entry."""
    from gside.db_registry import gtdbtk_data_dir

    root = Path(source).expanduser()
    candidates = (
        root,
        root / "default",
        root / "D5_gtdbtk" / "default",
        root / "D5_gtdbtk",
    )
    for candidate in candidates:
        if candidate.is_dir() and gtdbtk_data_dir(candidate) is not None:
            return candidate.resolve()
    return None


def _setup_gtdbtk(source: str = "") -> str:
    """Register external GTDB-Tk data as ``D5_gtdbtk/default`` (symlink)."""
    if _component_ready("gtdbtk"):
        return "already ready"

    if source:
        resolved = _gtdbtk_source(source)
        if resolved is None:
            return (
                f"ERROR: {source} is not GTDB-Tk reference data"
                " (expected taxonomy/ plus markers/ or pplacer/, or a D5 entry)"
            )
    elif GTDB_DB is not None and Path(GTDB_DB).expanduser().is_dir():
        resolved = Path(GTDB_DB).expanduser().resolve()
    else:
        return (
            "ERROR: GTDB-Tk data is external; set GTDBTK_DATA_PATH (or GTDBDB),"
            " or pass --source <gtdbtk-data-dir>"
        )

    target = SPECIES_DB_DIR / "D5_gtdbtk" / "default"
    if target.exists() or target.is_symlink():
        return f"ERROR: {target} already exists but is not a valid gtdbtk database"
    ensure_db_root()
    target.parent.mkdir(parents=True, exist_ok=True)
    try:
        target.symlink_to(resolved, target_is_directory=True)
    except OSError as exc:
        return f"ERROR: could not link {target} -> {resolved}: {exc}"
    return f"linked {target} -> {resolved}"


def _install_panel(dst: Path) -> str:
    """Panel install chain: pre-built GitHub Release sketch, else manifest build."""
    result = _try_download_panel_release(dst)
    if result:
        if not _is_setup_error(result):
            _publish_taxa_map(dst)
        return result
    return _build_panel_from_manifest(dst)


def _publish_taxa_map(dst: Path) -> None:
    """Copy the tracked ``manifests/metadata.tsv`` into the default database.

    The panel taxa map is read from ``<D2_ani>/default/metadata.tsv`` at scan
    time; the manifest build publishes it, so the pre-built release download
    must do the same or every panel hit maps to ``Unknown``.
    """
    metadata = _MANIFEST_DIR / "metadata.tsv"
    target = dst / "default" / "metadata.tsv"
    if metadata.is_file() and not target.is_file():
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(metadata, target)


def _file_md5(path: Path) -> str:
    """Streaming MD5 of a local file (lowercase hex)."""
    digest = hashlib.md5()
    with path.open("rb") as fh:
        while chunk := fh.read(_CHUNK):
            digest.update(chunk)
    return digest.hexdigest()


def _flatten_if_nested(dst: Path, marker: str) -> None:
    """Move files up when an archive extracted into a single subdirectory."""
    if (dst / marker).exists():
        return
    nested = [p for p in dst.iterdir() if p.is_dir() and (p / marker).exists()]
    if len(nested) == 1:
        for child in nested[0].iterdir():
            shutil.move(str(child), str(dst / child.name))
        nested[0].rmdir()


def _download_sourmash_farm(dst: Path) -> str:
    # No checksum published upstream for the sig zip; the lineages csv is pinned.
    try:
        print("  downloading sourmash GTDB sketch (~3.9GB)...")
        default_dir = dst / "default"
        default_dir.mkdir(parents=True, exist_ok=True)
        sig_zip = default_dir / "gtdb-rs226-reps.k31.sig.zip"
        lineages_csv = default_dir / "gtdb-rs226-reps.lineages.csv"
        _download_file(SOURMASH_SIG_URL, sig_zip)
        print("  downloading GTDB lineages...")
        _download_file(SOURMASH_LINEAGES_URL, lineages_csv)
    except Exception as e:
        return f"ERROR: farm download failed: {e}"
    # Upstream publishes no digest for the 3.9GB signature zip; operators can
    # pin one out-of-band without editing the package.
    sig_expected = os.environ.get("GSIDE_SOURMASH_SIG_SHA256", SOURMASH_SIG_SHA256)
    for artifact, expected in (
        (sig_zip, sig_expected),
        (lineages_csv, SOURMASH_LINEAGES_SHA256),
    ):
        if not _verify_sha256(artifact, expected):
            sig_zip.unlink(missing_ok=True)
            lineages_csv.unlink(missing_ok=True)
            return f"ERROR: SHA256 mismatch for {artifact.name}"
    try:
        sig_zip.rename(default_dir / "gtdb-reps-k31.zip")
        lineages_csv.rename(default_dir / "lineages.csv")
    except OSError as e:
        return f"ERROR: {e}"
    if _check_sourmash():
        return "downloaded from farm.cse.ucdavis.edu (GTDB rs226 reps, renamed in place)"
    return "ERROR: download incomplete, expected gtdb-reps-k31.zip + lineages.csv"


def _normalize_default_dir(dst: Path) -> None:
    """Move a legacy flat layout into ``<dst>/default``.

    ``--source`` may point at a tier directory whose database files sit at
    the top level (pre-multi-database layout); the runtime expects them in
    ``default/``. Tier-level auxiliary dirs (``manifests``, ``genomes``) and
    an existing ``default/`` are left untouched.
    """
    keep_at_top = {"default", "manifests", "genomes"}
    if (dst / "default").is_dir():
        return
    entries = [child for child in dst.iterdir() if child.name not in keep_at_top]
    if not entries:
        return
    default_dir = dst / "default"
    default_dir.mkdir(parents=True, exist_ok=True)
    for child in entries:
        shutil.move(str(child), str(default_dir / child.name))


def _copy_from_source(source: str, name: str) -> str:
    src = Path(source)
    if src.name != name:
        src = src / name
    if not src.exists():
        return f"ERROR: source not found: {src}"
    dst = SPECIES_DB_DIR / name
    dst.mkdir(parents=True, exist_ok=True)
    shutil.copytree(src, dst, dirs_exist_ok=True)
    _normalize_default_dir(dst)
    return f"copied from {src}"


def _try_download_panel_release(dst: Path) -> str | None:
    try:
        print("  downloading panel sketch from GitHub Release...")
        default_dir = dst / "default"
        default_dir.mkdir(parents=True, exist_ok=True)
        archive = default_dir / "panel.sketch.tar.gz"
        _download_file(PANEL_RELEASE_URL, archive)
        if not _verify_sha256(archive, PANEL_SHA256):
            archive.unlink(missing_ok=True)
            return f"ERROR: SHA256 mismatch for {archive.name}"
        print("  extracting...")
        try:
            with tarfile.open(archive, "r:gz") as tf:
                tf.extractall(default_dir, filter="data")
        except tarfile.TarError as e:
            archive.unlink(missing_ok=True)
            return f"ERROR: unsafe or corrupt archive: {e}"
        archive.unlink(missing_ok=True)
        if _check_ani():
            return "downloaded from GitHub Release (pre-built sketch)"
        return "ERROR: downloaded archive did not contain valid panel.sketch"
    except Exception as e:
        print(f"  GitHub Release download failed: {e}")
        return None


def _download_mash_zenodo(dst: Path) -> str:
    try:
        print("  downloading mash sketch from Zenodo (~179MB)...")
        default_dir = dst / "default"
        default_dir.mkdir(parents=True, exist_ok=True)
        gz_path = default_dir / "mash.msh.gz"
        _download_file(MASH_ZENODO_URL, gz_path)

        digest = _file_md5(gz_path)
        if digest != MASH_MD5:
            gz_path.unlink(missing_ok=True)
            return f"ERROR: MD5 mismatch (got {digest}, expected {MASH_MD5})"

        print("  verifying MD5 ✓, decompressing...")
        with gzip.open(gz_path, "rb") as fin, open(default_dir / "mash.msh", "wb") as fout:
            shutil.copyfileobj(fin, fout)
        gz_path.unlink(missing_ok=True)
        return "downloaded from Zenodo (community sketch)"
    except Exception as e:
        return f"ERROR: Zenodo download failed: {e}"


def _manifest_accessions(manifest: Path) -> list[str]:
    """GCF accessions listed in the panel manifest (header row skipped)."""
    accessions = []
    for line in manifest.read_text().splitlines()[1:]:
        acc = line.split("\t")[0].strip()
        if acc and acc.startswith("GCF_"):
            accessions.append(acc)
    return accessions


def _download_panel_genomes(
    datasets_bin: str, accessions: list[str], dst: Path, genomes_dir: Path
) -> str | None:
    """Fetch any genomes missing from ``genomes_dir``; returns an error or None."""
    existing = {f.name.split("_ASM")[0] for f in genomes_dir.glob("*.fna")}
    to_download = [a for a in accessions if a not in existing]
    if not to_download:
        return None

    print(f"  downloading {len(to_download)} genomes from NCBI...")
    acc_file = dst / "_accessions.txt"
    acc_file.write_text("\n".join(to_download))
    result = subprocess.run(
        [
            datasets_bin,
            "download",
            "genome",
            "accession",
            "-f",
            str(acc_file),
            "--include",
            "genome",
            "--filename",
            str(dst / "_genomes.zip"),
        ],
        capture_output=True,
        text=True,
        timeout=_DOWNLOAD_TIMEOUT,
    )
    acc_file.unlink(missing_ok=True)
    if result.returncode != 0:
        return f"ERROR: NCBI datasets download failed: {result.stderr[:200]}"

    zip_path = dst / "_genomes.zip"
    if zip_path.exists():
        subprocess.run(
            ["unzip", "-oq", str(zip_path), "-d", str(dst / "_dl")],
            capture_output=True,
            timeout=300,
        )
        for fna in (dst / "_dl").rglob("*_genomic.fna"):
            shutil.copy2(fna, genomes_dir / fna.name)
        shutil.rmtree(dst / "_dl", ignore_errors=True)
        zip_path.unlink(missing_ok=True)
    return None


def _build_skani_sketch(skani_bin: str, fnas: list[Path], dst: Path) -> str | None:
    """Sketch every genome into ``panel.sketch``; returns an error or None.

    Runs inside ``genomes/`` with plain filenames: skani records the argument
    text it is given as the reference name, and the panel metadata is keyed by
    filename. Passing paths would put machine paths into every report.
    """
    print(f"  building skani sketch from {len(fnas)} genomes...")
    default_dir = dst / "default"
    default_dir.mkdir(parents=True, exist_ok=True)
    sketch_dir = (default_dir / "panel.sketch").resolve()
    if sketch_dir.exists():
        shutil.rmtree(sketch_dir)
    genomes_dir = fnas[0].parent if fnas else dst / "genomes"
    result = subprocess.run(
        [skani_bin, "sketch", *[f.name for f in fnas], "-o", str(sketch_dir)],
        cwd=str(genomes_dir),
        capture_output=True,
        text=True,
        timeout=_DOWNLOAD_TIMEOUT,
    )
    if result.returncode != 0:
        return f"ERROR: skani sketch failed: {result.stderr[:200]}"
    return None


def _build_panel_from_manifest(dst: Path) -> str:
    manifest = _MANIFEST_DIR / "panel_accessions.tsv"
    metadata = _MANIFEST_DIR / "metadata.tsv"
    if not manifest.exists() or not metadata.exists():
        return "ERROR: panel manifest not found — cannot build from source"

    datasets_bin = which("datasets")
    if not datasets_bin:
        return "ERROR: NCBI datasets CLI not found (pixi add ncbi-datasets-cli)"
    skani_bin = which("skani")
    if not skani_bin:
        return "ERROR: skani not found (pixi add skani)"

    genomes_dir = dst / "genomes"
    genomes_dir.mkdir(parents=True, exist_ok=True)
    error = _download_panel_genomes(datasets_bin, _manifest_accessions(manifest), dst, genomes_dir)
    if error:
        return error

    fnas = sorted(genomes_dir.glob("*.fna"))
    if not fnas:
        return "ERROR: no genome files after download"

    error = _build_skani_sketch(skani_bin, fnas, dst)
    if error:
        return error

    _publish_taxa_map(dst)
    return f"built from manifest: {len(fnas)} genomes → panel.sketch"


def _download_file(url: str, dst: Path) -> None:
    """Stream *url* to a ``.part`` staging file and atomically replace *dst*.

    Any network or write error removes the partial file so interrupted setups
    never leave corrupt artifacts at the target path.
    """
    req = urllib.request.Request(url, headers={"User-Agent": "gside-setup"})
    part = dst.with_name(f"{dst.name}.part")
    try:
        with urllib.request.urlopen(req, timeout=_DOWNLOAD_TIMEOUT) as resp:
            total = int(resp.headers.get("Content-Length", 0))
            downloaded = 0
            with open(part, "wb") as f:
                while True:
                    chunk = resp.read(_CHUNK)
                    if not chunk:
                        break
                    f.write(chunk)
                    downloaded += len(chunk)
                    if total > 0:
                        pct = downloaded * 100 // total
                        print(f"\r  {pct:3d}% ({downloaded // _CHUNK}MB)", end="", flush=True)
            print()
        part.replace(dst)
    except BaseException:
        part.unlink(missing_ok=True)
        raise


def _verify_sha256(path: Path, expected: str) -> bool:
    """Streaming SHA256 check; empty ``expected`` warns and skips verification."""
    if not expected:
        print(f"  WARNING: no pinned checksum for {path.name}; skipping integrity verification")
        return True
    digest = hashlib.sha256()
    try:
        with path.open("rb") as f:
            while chunk := f.read(_CHUNK):
                digest.update(chunk)
    except OSError:
        return False
    return digest.hexdigest() == expected.lower()


def _check_format(fmt: str) -> None:
    if fmt not in ("table", "tsv", "csv", "json"):
        raise ValueError(f"unknown format {fmt!r}; expected 'table', 'tsv', 'csv', or 'json'")


def _database_rows() -> list[tuple[str, str, str, str, str]]:
    """(mode, database, ready, inputs, path) rows — the view ``-d`` selects."""
    from gside.db_registry import enumerate_databases

    rows: list[tuple[str, str, str, str, str]] = []
    for mode, choices in enumerate_databases(root=SPECIES_DB_DIR).items():
        inputs = _TIER_INPUTS[mode]
        for choice in choices:
            rows.append(
                (
                    mode,
                    choice.name,
                    DbReadiness.READY if choice.ready else DbReadiness.MISSING,
                    inputs,
                    str(choice.path),
                )
            )
    return rows


def format_databases(fmt: str) -> str:
    """Render the mode → database view for ``db list``/``db status``.

    Every row is a database ``-d [MODE:]NAME`` can select: the default tier
    database plus the named databases under ``data/db/<family>/``. The JSON
    view additionally carries the installable ``layers`` (``db setup``) so
    machine consumers keep sizes and descriptions. Rendering also
    materializes the wheel-bundled marker seed so readiness is truthful on a
    fresh install.
    """
    _check_format(fmt)
    ensure_marker_seed()
    if fmt == "json":
        return json.dumps(_databases_payload(), indent=2, ensure_ascii=False)
    rows = _database_rows()
    if fmt == "tsv":
        lines = ["MODE\tDATABASE\tREADY\tINPUTS\tPATH"]
        lines += ["\t".join(row) for row in rows]
        return "\n".join(lines)
    if fmt == "csv":
        out = io.StringIO()
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["MODE", "DATABASE", "READY", "INPUTS", "PATH"])
        writer.writerows(rows)
        return out.getvalue().rstrip("\n")
    return _render_table(
        "gside databases",
        ("MODE", "DATABASE", "READY", "INPUTS", "PATH"),
        rows,
        caption=(
            "Select with: gside scan -d [MODE:]NAME · install default layers with:"
            " gside db setup --tier <layer>"
        ),
    )


def _databases_payload() -> dict[str, Any]:
    """The JSON document behind ``db list``/``db status`` (modes + layers)."""
    from gside.db_registry import DEFAULT_NAME, enumerate_databases

    modes: dict[str, list[dict[str, Any]]] = {}
    for mode, choices in enumerate_databases(root=SPECIES_DB_DIR).items():
        modes[mode] = [
            {
                "name": c.name,
                "default": c.name == DEFAULT_NAME,
                "ready": c.ready,
                "path": str(c.path),
            }
            for c in choices
        ]
    layers = {name: {**info, "inputs": _TIER_INPUTS[name]} for name, info in _TIERS.items()}
    return {"modes": modes, "layers": layers}


def format_status(fmt: str) -> str:
    """``db status``: the same database view plus the effective root.

    JSON adds ``root``/``root_source`` (env/xdg/custom); the table
    prepends a ``Database root:`` line; tsv/csv keep the machine schema
    unchanged (read the root from JSON when needed). ``db list`` renders the
    plain view without root reporting.
    """
    _check_format(fmt)
    if fmt == "json":
        ensure_marker_seed()
        payload: dict[str, Any] = _databases_payload()
        payload["root"] = str(SPECIES_DB_DIR)
        payload["root_source"] = db_root_source(SPECIES_DB_DIR)
        return json.dumps(payload, indent=2, ensure_ascii=False)
    if fmt in ("tsv", "csv"):
        return format_databases(fmt)
    table = format_databases("table")
    source = db_root_source(SPECIES_DB_DIR)
    return f"Database root: {SPECIES_DB_DIR} (source: {source})\n\n{table}"


def _render_table(
    title: str,
    columns: tuple[str, ...],
    rows: list[tuple[str, ...]],
    *,
    caption: str | None = None,
) -> str:
    table = Table(
        title=title,
        caption=caption,
        box=box.SQUARE,
        header_style="bold cyan",
        show_lines=False,
        padding=(0, 1),
    )
    for column in columns:
        table.add_column(column)
    for row in rows:
        table.add_row(*row)
    buffer = io.StringIO()
    Console(
        file=buffer,
        force_terminal=False,
        color_system=None,
        width=120,
    ).print(table)
    return buffer.getvalue().rstrip("\n")


def run_db_command(args: list[str]) -> int:
    if not args or args[0] == "status":
        _print_status()
        return 0

    sub = args[0]
    if sub == "setup":
        tier = "ani"
        source = ""
        index_format = "zip"
        i = 1
        while i < len(args):
            if args[i] == "--tier" and i + 1 < len(args):
                tier = args[i + 1]
                i += 2
            elif args[i] == "--source" and i + 1 < len(args):
                source = args[i + 1]
                i += 2
            elif args[i] == "--index-format" and i + 1 < len(args):
                index_format = args[i + 1]
                i += 2
            else:
                i += 1
        results = db_setup(tier, source, index_format)
        has_error = False
        for name, msg in results.items():
            print(f"  {name}: {msg}")
            if _is_setup_error(msg):
                has_error = True
        return 1 if has_error else 0
    elif sub == "index":
        tier = "sourmash"
        index_format = "rocksdb"
        force = False
        i = 1
        while i < len(args):
            if args[i] in ("--tier", "--db") and i + 1 < len(args):
                tier = args[i + 1]
                i += 2
            elif args[i] == "--index-format" and i + 1 < len(args):
                index_format = args[i + 1]
                i += 2
            elif args[i] == "--force":
                force = True
                i += 1
            else:
                i += 1
        results = db_index(tier, index_format, force=force)
        has_error = False
        for name, msg in results.items():
            print(f"  {name}: {msg}")
            if _is_setup_error(msg):
                has_error = True
        return 1 if has_error else 0
    elif sub == "list":
        _print_tiers()
        return 0
    else:
        print(f"unknown subcommand: {sub} (status|setup|index|list)")
        return 1


def _print_status() -> None:
    print(format_status("table"))


def _print_tiers() -> None:
    print(format_databases("table"))
