"""GTDB → NCBI taxon-name conversion for unified species labels.

The GTDB-only layers (sourmash and GTDB-Tk) emit GTDB species names. gside
uses NCBI taxon naming as its canonical nomenclature, so known GTDB↔NCBI
species-name differences are converted before the normal ``Genus_species``
canonicalization. The tables are compact difference maps derived from the
official GTDB R226 and R232 ``gtdb_vs_ncbi``/``gtdb_to_ncbi`` crosswalks:
only entries whose NCBI majority name differs after canonicalization are
stored. Unmapped taxa fall back to ordinary GTDB-label normalization.
"""

from __future__ import annotations

from functools import cache
from pathlib import Path

from gside.analysis.species_name import UNKNOWN, canonical_species

_DATA_DIR = Path(__file__).resolve().parent.parent / "data" / "taxonomy"
_RELEASE_FILES = {
    "r226": "gtdb_ncbi_r226_species.tsv",
    "r232": "gtdb_ncbi_r232_species.tsv",
}
_RELEASE_ORDER = ("r232", "r226")


def gtdb_release_from_version(version: str | None) -> str | None:
    """Map a GTDB/GTDB-Tk version label to a bundled crosswalk release."""
    text = (version or "").upper()
    if "226" in text:
        return "r226"
    if "232" in text:
        return "r232"
    return None


@cache
def _load_map(release: str) -> dict[str, str]:
    path = _DATA_DIR / _RELEASE_FILES[release]
    mapping: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line or "\t" not in line:
            continue
        gtdb, ncbi = line.split("\t", 1)
        mapping[gtdb.strip()] = ncbi.strip()
    return mapping


def _strip_gtdb_species(raw: str) -> str:
    text = (raw or "").strip()
    if ";" in text:
        for part in reversed(text.split(";")):
            candidate = part.strip()
            if candidate.startswith("s__"):
                text = candidate
                break
    if text.startswith("s__"):
        text = text[3:].strip()
    return text


def _lookup(text: str, release: str | None) -> str | None:
    order: list[str] = []
    if release in _RELEASE_FILES:
        order.append(release)
    order.extend(rel for rel in _RELEASE_ORDER if rel not in order)
    keys = (text, text.replace("_", " "))
    for rel in order:
        mapping = _load_map(rel)
        for key in keys:
            mapped = mapping.get(key)
            if mapped:
                return mapped
    return None


def gtdb_to_ncbi_species(raw: str, *, release: str | None = None) -> str:
    """Convert a GTDB species label to the canonical NCBI ``Genus_species``."""
    text = _strip_gtdb_species(raw)
    if not text:
        return UNKNOWN
    mapped = _lookup(text, release)
    return canonical_species(mapped or text)
