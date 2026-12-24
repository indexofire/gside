"""sourmash gather-based species identification (species-id plan B)."""

from __future__ import annotations

import csv
import json
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from gside.analysis._envelope import MethodEnvelope
from gside.analysis._thresholds import ANI_MEDIUM, Confidence, ani_confidence
from gside.analysis.species_name import UNKNOWN, apply_species_name, canonical_species
from gside.analysis.taxonomy_names import gtdb_release_from_version, gtdb_to_ncbi_species

# Fallback bands for gather CSVs without the containment-ANI column
# (sourmash >= 4.x always emits it; older exports may not).
_FUW_HIGH = 0.90
_FUW_MEDIUM = 0.70
_MIXTURE_MEMBER = 0.10


@dataclass
class SourmashIdResult(MethodEnvelope):
    pass


def _float(row: dict[str, str], key: str) -> float:
    try:
        return float(row.get(key, "") or 0.0)
    except ValueError:
        return 0.0


def _confidence(ani: float, fuw: float) -> Confidence:
    """Containment ANI when available, hash-fraction bands otherwise."""
    if ani > 0:
        return ani_confidence(ani)
    if fuw >= _FUW_HIGH:
        return Confidence.HIGH
    if fuw >= _FUW_MEDIUM:
        return Confidence.MEDIUM
    return Confidence.LOW


def _sourmash_reference(db_dir: Path) -> Path:
    """Prefer a rocksdb index, then the signature zip."""
    rocksdb = db_dir / "gtdb-k31.rocksdb"
    if rocksdb.is_dir():
        return rocksdb
    db_zip = db_dir / "gtdb-reps-k31.zip"
    if db_zip.is_file():
        return db_zip
    raise RuntimeError(
        f"sourmash GTDB database not found in {db_dir}: expected gtdb-k31.rocksdb/"
        " or gtdb-reps-k31.zip (run: gside db setup -d sourmash); for a"
        " faster index run: gside db index -d sourmash --index-format rocksdb"
    )


def _gather_and_tax(
    contigs: str | Path | Sequence[str | Path], db_dir: Path
) -> list[dict[str, Any]]:
    from gside.engine.gseek_bridge import sourmash_gather

    reference = _sourmash_reference(db_dir)
    lineages = db_dir / "lineages.csv"
    if not lineages.exists():
        raise RuntimeError(
            f"sourmash lineages not found in {db_dir} (run: gside db setup -d sourmash)"
        )
    files = [contigs] if isinstance(contigs, (str, Path)) else list(contigs)
    rows = sourmash_gather(files, reference)

    lineage_map = _lineage_map(lineages)
    out: list[dict[str, Any]] = []
    for row in rows:
        name = row.get("name", "")
        # gather's `name` is the signature name ("GCF_... Species"); the
        # lineage table is keyed by accession.
        accession = name.split()[0] if name else ""
        species = lineage_map.get(accession) or lineage_map.get(name) or name
        ani = _float(row, "average_containment_ani") or _float(row, "match_containment_ani")
        out.append(
            {
                "species": species,
                "f_unique_weighted": _float(row, "f_unique_weighted"),
                "ani": round(ani * 100.0, 2),
            }
        )
    out.sort(key=lambda hit: hit["f_unique_weighted"], reverse=True)
    return out


def _lineage_map(path: Path) -> dict[str, str]:
    if not path.is_file():
        return {}
    mapping: dict[str, str] = {}
    with path.open() as fh:
        for row in csv.reader(fh):
            if len(row) >= 2:
                mapping[row[0]] = row[-1].split(";")[-1].strip()
    return mapping


def _db_version(db_dir: Path) -> str:
    manifest_name = "D4_sourmash" if db_dir.name == "default" else db_dir.name
    manifest = db_dir.parent / "manifests" / f"{manifest_name}.json"
    if manifest.is_file():
        try:
            checksum = json.loads(manifest.read_text()).get("checksum", "")
            return checksum[:8] if checksum else "RS226"
        except json.JSONDecodeError:
            return "RS226"
    return "RS226"


def identify_by_sourmash(
    contigs: str | Path | Sequence[str | Path],
    db_dir: str | Path | None = None,
    dbs: Sequence[str | Path] | None = None,
) -> SourmashIdResult:
    multi_dbs: list[Path] = [Path(d) for d in dbs] if dbs is not None else []
    if len(multi_dbs) > 1:
        bases = multi_dbs
        partition: list[dict[str, Any]] = []
        for base in bases:
            partition.extend(_gather_and_tax(contigs, base))
        partition.sort(key=lambda hit: hit["f_unique_weighted"], reverse=True)
        database = {
            "name": "+".join(base.name for base in bases),
            "version": "+".join(_db_version(base) for base in bases),
        }
        databases = [
            {"name": base.name, "version": _db_version(base), "path": str(base)} for base in bases
        ]
    else:
        if multi_dbs:
            base = multi_dbs[0]
        else:
            from gside.db_registry import default_db_dir

            base = default_db_dir("sourmash", root=db_dir)
            if db_dir is not None and not base.is_dir():
                base = Path(db_dir)
        partition = _gather_and_tax(contigs, base)
        database = {"name": base.name, "version": _db_version(base)}
        databases = []

    release = gtdb_release_from_version(str(database.get("version", "")))
    for hit in partition:
        source = str(hit.get("species", ""))
        hit["gtdb_species"] = source
        hit["species"] = gtdb_to_ncbi_species(source, release=release)

    best = partition[0] if partition else None
    best_fuw = best["f_unique_weighted"] if best else 0.0
    best_ani = best["ani"] if best else 0.0

    strong_members = [
        p
        for p in partition
        if p["f_unique_weighted"] >= _MIXTURE_MEMBER and (p["ani"] >= ANI_MEDIUM or p["ani"] == 0.0)
    ]
    # Several strains of one species are not a mixture; distinct species are.
    strong_species = {canonical_species(p["species"]) for p in strong_members} - {UNKNOWN}
    flags = ["possible_mixture"] if len(strong_species) >= 2 else []

    confidence = _confidence(best_ani, best_fuw)
    if flags and confidence is Confidence.HIGH:
        confidence = Confidence.MEDIUM
    species = (
        best["species"]
        if best is not None and confidence is not Confidence.LOW
        else "Mixed/Unknown"
    )

    result = {
        "confidence": confidence,
        "f_unique_weighted": best_fuw,
        "ani": best_ani if best_ani > 0 else None,
        "gather_partition": [
            {
                "species": p["species"],
                "f_unique_weighted": p["f_unique_weighted"],
                "ani": p["ani"] if p["ani"] > 0 else None,
            }
            for p in partition
        ],
        "flags": flags,
    }
    apply_species_name(result, species or "Mixed/Unknown")
    if best is not None:
        source = str(best.get("gtdb_species", ""))
        if source.strip() and source.strip() != result["species"]:
            result["species_raw"] = source
    return SourmashIdResult(
        method="sourmash", database=database, result=result, databases=databases
    )
