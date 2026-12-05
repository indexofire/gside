"""Shared alignment result types.

All alignment and distance work runs through :mod:`gside.engine.gseek_bridge`.
This package keeps only the BLAST :class:`~gside.engine.hits.Hit` row and the
small ``AniHit``/``KmerDistance`` result types in :mod:`gside.engine.types`.
Binary discovery and checked subprocess execution for tools without a gseek
adapter (GTDB-Tk) live in :mod:`gside.engine._env`.
"""

from __future__ import annotations

from .hits import Hit

__all__ = ["Hit"]
