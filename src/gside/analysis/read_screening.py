"""FASTQ marker screening via minimap2 (gspec reads-mode recipe).

Reads are mapped against the marker FASTA and per-gene breadth is the union
of reference intervals across all primary alignments divided by gene length
(the same aggregate-breadth math as gspec's reads mode). Identity is the
alignment-length-weighted mean of ``nmatch / alen`` from the PAF rows. The
multigene rule engine then runs unchanged, so a species needs the same
per-gene identity/breadth as it would from an assembly.

Preset: short reads (mean < 300 bp, averaged over mates) use ``-x sr``; longer reads use
``-x map-ont``. ``--secondary=no`` keeps only the primary alignment of each
read; identity/breadth thresholds live in the rule engine, not here.

Aligner: minimap2 by default. ``GSIDE_READ_ALIGNER`` (or the ``aligner``
argument) selects ``bwa-mem2`` or ``bowtie2``; all three run through gseek,
which builds and caches the marker index and yields the same per-gene
aggregates.
"""

from __future__ import annotations

import gzip
import os
from collections.abc import Sequence
from pathlib import Path
from typing import Any, TextIO

from gside.engine.gseek_bridge import SCREEN_ALIGNERS, screen_reads_gseek

_FASTQ_SUFFIXES = (".fq", ".fastq")
_SHORT_READ_CUTOFF = 300  # bp: below -> sr preset, at/above -> map-ont
_SAMPLE_READS = 500


def is_fastq(path: str | Path) -> bool:
    """True for ``.fq``/``.fastq`` (optionally ``.gz``)."""
    name = str(path).lower()
    for suffix in (".gz", ".bz2"):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
    return name.endswith(_FASTQ_SUFFIXES)


def _open_text(path: str | Path) -> TextIO:
    return gzip.open(path, "rt") if str(path).lower().endswith(".gz") else open(path)


def mean_read_length(path: str | Path, sample: int = _SAMPLE_READS) -> float:
    """Mean length of the first ``sample`` reads (0.0 for an empty FASTQ)."""
    total = 0
    count = 0
    with _open_text(path) as fh:
        while count < sample:
            header = fh.readline()
            if not header:
                break
            if not header.startswith("@"):
                continue
            seq = fh.readline().strip()
            fh.readline()  # plus line
            fh.readline()  # quality
            if seq:
                total += len(seq)
                count += 1
    return total / count if count else 0.0


_READ_ALIGNER_ENV = "GSIDE_READ_ALIGNER"


def read_aligner() -> str:
    """The configured read aligner: ``GSIDE_READ_ALIGNER``, minimap2 by default."""
    raw = os.environ.get(_READ_ALIGNER_ENV, "minimap2").strip().lower() or "minimap2"
    return _checked_aligner(raw, f"unknown {_READ_ALIGNER_ENV}")


def _checked_aligner(name: str, error: str) -> str:
    if name not in SCREEN_ALIGNERS:
        raise RuntimeError(f"{error}={name!r}; expected one of {list(SCREEN_ALIGNERS)}")
    return name


def screen_reads(
    reads: str | Path | Sequence[str | Path],
    markers_fasta: str | Path,
    threads: int = 4,
    min_mapq: int = 20,
    aligner: str | None = None,
) -> list[dict[str, Any]]:
    """Map one FASTQ file (or both mates) to the marker FASTA through gseek.

    Paired mates are processed in one aligner invocation, so per-gene
    breadth is the union of intervals from both files. ``aligner`` overrides
    ``GSIDE_READ_ALIGNER`` (minimap2 by default; bwa-mem2 and bowtie2 are
    gseek SAM backends).
    """
    chosen = _checked_aligner(aligner, "unknown read aligner") if aligner else read_aligner()
    files = [reads] if isinstance(reads, (str, Path)) else list(reads)
    lengths = [mean_read_length(f) for f in files] or [0.0]
    mean = sum(lengths) / len(lengths)
    preset = "sr" if mean < _SHORT_READ_CUTOFF else "map-ont"
    return screen_reads_gseek(
        files,
        markers_fasta,
        threads=threads,
        preset=preset,
        min_mapq=min_mapq,
        backend=chosen,
    )


__all__ = ["is_fastq", "mean_read_length", "read_aligner", "screen_reads"]
