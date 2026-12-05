"""Small result types shared by the gseek bridge and analysis layers."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class AniHit:
    """One skani ANI hit (reference name, ANI %, query aligned fraction)."""

    ref: str
    ani: float
    aligned_fraction: float
    backend: str = "skani"


@dataclass
class KmerDistance:
    """One MinHash (mash) distance result."""

    query_id: str
    reference_id: str
    distance: float
    pvalue: float
    shared_hashes: int
    total_hashes: int
    backend: str = "mash"
