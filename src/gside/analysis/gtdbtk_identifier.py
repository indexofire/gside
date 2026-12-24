"""GTDB-Tk phylogenetic species identification (layer 3, most authoritative).

GTDB-Tk reference data is external (~98GB) and is registered under
``D5_gtdbtk`` as a symlink or a ``metadata.yaml`` pointer. When no D5 entry is
configured, the legacy ``GTDBTK_DATA_PATH`` / ``GTDBDB`` environment variable
is used directly. One run may select several D5 databases; the highest
confidence call wins while the provenance lists every database consulted.
"""

from __future__ import annotations

import os
import tempfile
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml

from gside.analysis._envelope import MethodEnvelope
from gside.analysis.species_name import apply_species_name, canonical_species
from gside.analysis.taxonomy_names import gtdb_release_from_version, gtdb_to_ncbi_species
from gside.config import GTDB_DB, which
from gside.db_registry import default_db_dir, gtdbtk_data_dir
from gside.engine._env import require_bin, run_checked

_UNAVAILABLE = (
    "GTDB-Tk not available — install gtdbtk and register D5_gtdbtk/default"
    " (run: gside db setup -d gtdbtk), or set GTDBTK_DATA_PATH"
    " (reference release must match the binary: R226 with 2.4.1-2.6.1,"
    " R232 with 2.7+; see https://ecogenomics.github.io/GTDBTk/)"
)
_CONF_RANK = {"high": 2, "medium": 1, "low": 0}
_NCBI_UNAVAILABLE = (
    "gtdb_to_ncbi_majority_vote not found; it ships with GTDB-Tk."
    " Install GTDB-Tk or point GSIDE_PIXI_BIN at its bin directory"
)


@dataclass
class GtdbkResult(MethodEnvelope):
    method: str = "gtdbtk"


def _species_from_classification(classification: str) -> str:
    """Return the species name from the last ``s__`` rank of a GTDB-Tk lineage."""
    for rank in reversed(classification.split(";")):
        name = rank.strip()
        if name.startswith("s__"):
            species = name[3:].strip()
            return species or "Unknown"
    return "Unknown"


def _read_classification(out_dir: Path) -> str:
    """Parse ``gtdbtk.bac120.summary.tsv`` (fallback ``ar122``) for the classification."""
    for summary_name in ("gtdbtk.bac120.summary.tsv", "gtdbtk.ar122.summary.tsv"):
        summary = out_dir / summary_name
        if not summary.is_file():
            continue
        lines = summary.read_text().strip().split("\n")
        if len(lines) < 2:
            continue
        header = lines[0].split("\t")
        data = lines[1].split("\t")
        row = dict(zip(header, data, strict=False))
        return row.get("classification", "")
    return ""


def _read_ncbi_classification(path: Path) -> str:
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 2:
        return ""
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t"), strict=False))
    return row.get("Majority vote NCBI classification", "")


def _run_ncbi_translation(out_dir: Path, metadata: str | Path, gtdbtk_binary: str) -> str:
    """Run GTDB-Tk's bundled GTDB→NCBI majority-vote translator."""
    candidate = Path(gtdbtk_binary).with_name("gtdb_to_ncbi_majority_vote")
    translator = (
        str(candidate)
        if candidate.is_file()
        else require_bin("gtdb_to_ncbi_majority_vote", hint=_NCBI_UNAVAILABLE, resolver=which)
    )
    metadata_path = Path(metadata)
    flag = (
        "--ar53_metadata_file" if "ar53" in metadata_path.name.lower() else "--bac120_metadata_file"
    )
    output = out_dir / "ncbi_classification.tsv"
    run_checked(
        [
            translator,
            "--gtdbtk_output_dir",
            str(out_dir),
            flag,
            str(metadata_path),
            "--output_file",
            str(output),
        ],
        timeout=3600,
        name="gtdb_to_ncbi_majority_vote",
        truncate=4000,
        env={
            **os.environ,
            "PATH": f"{Path(gtdbtk_binary).parent}:{os.environ.get('PATH', '')}",
        },
    )
    return _read_ncbi_classification(output)


def _run_classify(
    contigs: str | Path,
    database: Path,
    threads: int,
    ncbi_metadata: str | Path | None = None,
) -> dict[str, Any]:
    """Run one ``gtdbtk classify_wf`` against a concrete reference directory."""
    binary = require_bin("gtdbtk", hint=_UNAVAILABLE, resolver=which)
    with tempfile.TemporaryDirectory(prefix="gside-gtdbtk-") as tmp:
        genome_dir = Path(tmp) / "genomes"
        genome_dir.mkdir()
        (genome_dir / "query.fna").write_text(Path(contigs).read_text())
        out_dir = Path(tmp) / "output"
        # GTDB-Tk 2.4-2.6 selects the reference package with
        # GTDBTK_DATA_PATH; classify_wf has no --database option.
        run_checked(
            [
                binary,
                "classify_wf",
                "--genome_dir",
                str(genome_dir),
                "--out_dir",
                str(out_dir),
                "--cpus",
                str(threads),
            ],
            timeout=3600,
            name="gtdbtk",
            truncate=4000,
            env={
                **os.environ,
                "PATH": f"{Path(binary).parent}:{os.environ.get('PATH', '')}",
                "GTDBTK_DATA_PATH": str(database),
                "GTDBDB": str(database),
            },
        )
        classification = _read_classification(out_dir)
        ncbi_classification = ""
        ncbi_error = ""
        if ncbi_metadata is not None:
            try:
                ncbi_classification = _run_ncbi_translation(out_dir, ncbi_metadata, binary)
            except Exception as exc:  # noqa: BLE001 — optional enrichment
                ncbi_error = str(exc)[:300]
    gtdb_species = _species_from_classification(classification)
    release = gtdb_release_from_version(_data_version(database))
    species = gtdb_to_ncbi_species(gtdb_species, release=release)
    result = {
        "confidence": "high" if species != "Unknown" else "low",
        "classification": classification,
    }
    if ncbi_metadata is not None and not ncbi_error:
        result["ncbi_classification"] = ncbi_classification
        result["ncbi_species"] = canonical_species(ncbi_classification)
    if ncbi_error:
        result["ncbi_error"] = ncbi_error
    apply_species_name(result, species)
    if gtdb_species != "Unknown" and gtdb_species != result["species"]:
        result["species_raw"] = gtdb_species
    return result


def _data_version(data: Path | None) -> str | None:
    """Read ``metadata/metadata.txt`` (GTDB-Tk's own release marker)."""
    if data is None:
        return None
    metadata = data / "metadata" / "metadata.txt"
    if not metadata.is_file():
        return None
    try:
        lines = metadata.read_text(encoding="utf-8").splitlines()
    except OSError:
        return None
    for line in lines:
        key, separator, value = line.partition("=")
        if separator and key.strip() == "VERSION_DATA" and value.strip():
            return value.strip().upper()
    return None


def _db_version(base: Path | None, data: Path | None = None) -> str:
    """Version from the D5 entry metadata, else GTDB-Tk's data metadata."""
    if base is not None:
        metadata = base / "metadata.yaml"
        if metadata.is_file():
            try:
                loaded = yaml.safe_load(metadata.read_text(encoding="utf-8")) or {}
            except (OSError, yaml.YAMLError):
                loaded = {}
            if isinstance(loaded, dict) and loaded.get("version"):
                return str(loaded["version"])
        data = data or gtdbtk_data_dir(base)
    return _data_version(data) or ("env" if base is None else "unknown")


def _resolve_targets(
    dbs: Sequence[str | Path] | None,
    db_dir: str | Path | None,
) -> list[tuple[Path | None, Path]]:
    """Resolve selected D5 entries (or the default/env fallback) to data paths."""
    if dbs:
        targets: list[tuple[Path | None, Path]] = []
        for value in dbs:
            base = Path(value)
            data = gtdbtk_data_dir(base)
            if data is None:
                raise RuntimeError(
                    f"GTDB-Tk database {base} is not valid: expected taxonomy/"
                    " plus markers/ or pplacer/, or a metadata.yaml data_path"
                    " (run: gside db setup -d gtdbtk --source <data-dir>)"
                )
            targets.append((base, data))
        return targets

    if db_dir is not None:
        direct = gtdbtk_data_dir(Path(db_dir))
        if direct is not None:
            return [(Path(db_dir), direct)]

    default = default_db_dir("gtdbtk", db_dir)
    data = gtdbtk_data_dir(default)
    if data is not None:
        return [(default, data)]

    if GTDB_DB is not None:
        return [(None, Path(GTDB_DB).expanduser())]

    raise RuntimeError(_UNAVAILABLE)


def identify_by_gtdbtk(
    contigs: str | Path,
    threads: int = 4,
    db_dir: str | Path | None = None,
    dbs: Sequence[str | Path] | None = None,
    ncbi_metadata: str | Path | None = None,
) -> GtdbkResult:
    """Classify one assembly with GTDB-Tk ``classify_wf`` (minutes per genome).

    ``dbs`` selects one or more ``D5_gtdbtk`` entries; without it the layer's
    ``default`` database wins over the external ``GTDBTK_DATA_PATH``.
    """
    targets = _resolve_targets(dbs, db_dir)
    runs: list[tuple[Path | None, Path, dict[str, Any]]] = [
        (base, data, _run_classify(contigs, data, threads, ncbi_metadata)) for base, data in targets
    ]

    def name_of(base: Path | None) -> str:
        return base.name if base is not None else "default"

    if len(runs) == 1:
        base, data, result = runs[0]
        database = {
            "name": name_of(base),
            "version": _db_version(base, data),
            "data_path": str(data),
        }
        return GtdbkResult(method="gtdbtk", database=database, result=result)

    # Multiple GTDB-Tk releases: trust the highest-confidence call, first wins
    # ties. The databases array keeps every consulted reference visible.
    base, data, result = max(
        runs,
        key=lambda run: _CONF_RANK.get(str(run[2].get("confidence", "low")), 0),
    )
    databases = [
        {
            "name": name_of(item_base),
            "version": _db_version(item_base, item_data),
            "path": str(item_base) if item_base is not None else str(item_data),
            "data_path": str(item_data),
        }
        for item_base, item_data, _ in runs
    ]
    database = {
        "name": "+".join(item["name"] for item in databases),
        "version": "+".join(item["version"] for item in databases),
    }
    return GtdbkResult(
        method="gtdbtk",
        database=database,
        result=result,
        databases=databases,
    )
