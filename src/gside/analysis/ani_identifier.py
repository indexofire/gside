"""ANI-based species identification (layer 2: ani / mash)."""

from __future__ import annotations

import json
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from gside.analysis._envelope import MethodEnvelope
from gside.analysis._thresholds import Confidence, ani_confidence
from gside.analysis.read_screening import is_fastq
from gside.analysis.species_name import apply_species_name
from gside.engine.types import AniHit

_TIER_BY_MODE = {
    "ani": "D2_ani",
    "mash": "D3_mash",
}

# Legacy mode spellings accepted at the API surface and normalized.
_MODE_ALIASES = {"panel": "ani", "mash_refseq": "mash"}

_AF_MIN = 0.65
_MASH_IDENTITY_HIGH = 0.97
_MASH_IDENTITY_MEDIUM = 0.90
_TOP_N = 10


@dataclass
class AniIdResult(MethodEnvelope):
    pass


def _skani_search(query: str | Path, db: Path, threads: int = 4) -> list[AniHit]:
    from gside.engine.gseek_bridge import skani_search

    return skani_search(query, db, threads=threads)


def _mash_dist(query: str | Path, msh: Path, threads: int = 4) -> list[tuple[str, float]]:
    from gside.engine.gseek_bridge import mash_distance

    return [
        (hit.reference_id, 1.0 - hit.distance)
        for hit in mash_distance(query, msh, threads=threads, max_distance=1.0)
    ]


def _mash_dist_reads(
    reads: str | Path | Sequence[str | Path], msh: Path, threads: int = 4
) -> list[tuple[str, float]]:
    from gside.engine.gseek_bridge import mash_distance_reads

    return [
        (hit.reference_id, 1.0 - hit.distance)
        for hit in mash_distance_reads(reads, msh, threads=threads, max_distance=1.0)
    ]


def _mash_species(ref_id: str) -> str:
    return ref_id


def _load_taxa_map(db_dir: Path) -> dict[str, str]:
    for candidate in ("metadata.tsv", "taxa_map.tsv"):
        path = db_dir / candidate
        if path.is_file():
            mapping: dict[str, str] = {}
            for ln in path.read_text(encoding="utf-8").splitlines()[1:]:
                cols = ln.split("\t")
                if len(cols) >= 2:
                    mapping[cols[0].strip()] = cols[1].strip()
            return mapping
    return {}


def _db_version(db_dir: Path, name: str) -> str:
    manifest = db_dir.parent / "manifests" / f"{name}.json"
    if manifest.is_file():
        try:
            checksum = json.loads(manifest.read_text()).get("checksum", "")
            return checksum[:8] if checksum else "unknown"
        except json.JSONDecodeError:
            return "unknown"
    return "unknown"


def _mash_rows(
    base: Path,
    contigs: str | Path | Sequence[str | Path],
    threads: int,
) -> list[tuple[str, float]]:
    """Unsorted ``(reference, identity)`` rows from one mash sketch DB."""
    msh = base / "mash.msh"
    if not msh.exists():
        msh = base / "payload.bin"
    if not msh.exists():
        raise RuntimeError(f"mash sketch DB not found in {base} (run: gside db setup --tier mash)")

    files = [contigs] if isinstance(contigs, (str, Path)) else list(contigs)
    if is_fastq(files[0]):
        return _mash_dist_reads(files, msh, threads)
    return _mash_dist(files[0], msh, threads)


def _mash_confidence(identity: float) -> Confidence:
    """Single source for Mash MinHash identity confidence bands."""
    if identity >= _MASH_IDENTITY_HIGH:
        return Confidence.HIGH
    if identity >= _MASH_IDENTITY_MEDIUM:
        return Confidence.MEDIUM
    return Confidence.LOW


def _mash_result_from_rows(rows: list[tuple[str, float]], taxa: dict[str, str]) -> dict[str, Any]:
    """Derive the mash verdict from (possibly multi-database) distance rows."""
    mash_top = sorted(rows, key=lambda r: (-r[1], r[0]))[:_TOP_N]
    best_ref, best_identity = mash_top[0] if mash_top else ("", 0.0)
    raw_species = taxa.get(best_ref, _mash_species(best_ref)) if best_ref else "Unknown"
    result = {
        "confidence": _mash_confidence(best_identity),
        "identity": best_identity,
        "top_hits": [{"genome": r, "identity": i} for r, i in mash_top],
    }
    return apply_species_name(result, raw_species or "Unknown")


def _mash_result(
    base: Path,
    contigs: str | Path | Sequence[str | Path],
    taxa: dict[str, str],
    threads: int,
) -> dict[str, Any]:
    """mash: nearest RefSeq sketch by MinHash identity."""
    return _mash_result_from_rows(_mash_rows(base, contigs, threads), taxa)


def _taxa_lookup(taxa: dict[str, str], ref: str) -> str:
    """Species string for a skani/mash reference id, tolerating key formats.

    Panel metadata is keyed by genome filename, but engines report either the
    basename, a full path, or the bare assembly accession; try each in turn.
    """
    name = Path(ref).name
    candidates = (ref, name, name.removesuffix("_genomic.fna"))
    for candidate in candidates:
        if candidate in taxa:
            return taxa[candidate]
    return ""


def _panel_hits(
    base: Path,
    contigs: str | Path | Sequence[str | Path],
    threads: int,
) -> list[AniHit]:
    """skani hits from one panel database (unsorted)."""
    query = contigs if isinstance(contigs, (str, Path)) else contigs[0]
    skani_db = base / "panel.sketch" if (base / "panel.sketch").exists() else base
    return _skani_search(query, skani_db, threads)


def _panel_result(
    base: Path,
    contigs: str | Path | Sequence[str | Path],
    taxa: dict[str, str],
    threads: int,
) -> dict[str, Any]:
    """ani: skani ANI against the curated reference panel."""
    return _panel_result_from_hits(_panel_hits(base, contigs, threads), taxa)


def _panel_result_from_hits(hits: list[AniHit], taxa: dict[str, str]) -> dict[str, Any]:
    """Derive the ani verdict from (possibly multi-database) skani hits."""
    skani_hits = sorted(hits, key=lambda h: (-h.ani, -h.aligned_fraction, h.ref))
    top = skani_hits[:_TOP_N]
    best = top[0] if top else None

    species, confidence = "Unknown", Confidence.LOW
    if best is not None and best.aligned_fraction >= _AF_MIN:
        band = ani_confidence(best.ani)
        if band is not Confidence.LOW:
            species, confidence = (_taxa_lookup(taxa, best.ref) or "Unknown"), band

    result = {
        "confidence": confidence,
        "ani": best.ani if best else None,
        "aligned_fraction": best.aligned_fraction if best else None,
        "top_hits": [
            {
                "genome": h.ref,
                "species": _taxa_lookup(taxa, h.ref) or "Unknown",
                "ani": h.ani,
                "af": h.aligned_fraction,
            }
            for h in top
        ],
    }
    return apply_species_name(result, species)


def identify_by_ani(
    contigs: str | Path | Sequence[str | Path],
    mode: str,
    db_dir: str | Path | None = None,
    threads: int = 4,
    dbs: Sequence[str | Path] | None = None,
) -> AniIdResult:
    mode = _MODE_ALIASES.get(mode, mode)
    if mode not in _TIER_BY_MODE:
        raise ValueError(f"unsupported ANI mode {mode!r}; expected one of {sorted(_TIER_BY_MODE)}")
    tier_name = _TIER_BY_MODE[mode]

    selected: list[Path] = [Path(d) for d in dbs] if dbs is not None else []
    if len(selected) > 1:
        return _identify_multi(contigs, mode, selected, threads)
    if selected:
        base = selected[0]
        name = base.name
    else:
        base = _default_base(db_dir, mode)
        name = base.name
    taxa = _load_taxa_map(base)
    # Version manifests are named after the tier for the default database and
    # after the directory for named databases.
    manifest_name = tier_name if name == "default" else name
    database = {"name": name, "version": _db_version(base, manifest_name)}

    if mode == "mash":
        result = _mash_result(base, contigs, taxa, threads)
    else:
        result = _panel_result(base, contigs, taxa, threads)
    return AniIdResult(method=mode, database=database, result=result)


def _default_base(db_dir: str | Path | None, mode: str) -> Path:
    """Default database dir: ``<root>/<tier>/default``.

    A ``db_dir`` (``-D``) is treated as the database root; when the tier
    default is absent the value itself is the base directory (legacy layout
    or a custom directory holding the files directly).
    """
    from gside.db_registry import default_db_dir

    if db_dir is None:
        return default_db_dir(mode)
    candidate = default_db_dir(mode, root=db_dir)
    if candidate.is_dir():
        return candidate
    return Path(db_dir)


def _identify_multi(
    contigs: str | Path | Sequence[str | Path],
    mode: str,
    bases: list[Path],
    threads: int,
) -> AniIdResult:
    """Run every selected database and merge: best hit wins, taxa first-wins."""
    taxa: dict[str, str] = {}
    for base in bases:
        for key, species in _load_taxa_map(base).items():
            taxa.setdefault(key, species)
    databases = [
        {
            "name": base.name,
            "version": _db_version(
                base, _TIER_BY_MODE[mode] if base.name == "default" else base.name
            ),
            "path": str(base),
        }
        for base in bases
    ]
    database = {
        "name": "+".join(d["name"] for d in databases),
        "version": "+".join(d["version"] for d in databases),
    }

    if mode == "mash":
        rows: list[tuple[str, float]] = []
        for base in bases:
            rows.extend(_mash_rows(base, contigs, threads))
        result = _mash_result_from_rows(rows, taxa)
    else:
        hits: list[AniHit] = []
        for base in bases:
            hits.extend(_panel_hits(base, contigs, threads))
        result = _panel_result_from_hits(hits, taxa)
    return AniIdResult(method=mode, database=database, result=result, databases=databases)


def main() -> None:
    import argparse

    parser = argparse.ArgumentParser(description="ANI species identifier")
    parser.add_argument("contigs")
    parser.add_argument("--mode", required=True, choices=sorted(_TIER_BY_MODE))
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()

    res = identify_by_ani(args.contigs, args.mode)
    if args.json:
        print(json.dumps(res.to_dict(), ensure_ascii=False, indent=2))
    else:
        r = res.result
        print(f"Species: {r['species']} ({r['confidence']}) via {res.method}")
        for h in r.get("top_hits", [])[:5]:
            print(f"  {h['genome']}: {h.get('ani', h.get('identity'))}")


if __name__ == "__main__":
    main()
