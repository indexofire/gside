"""Marker screening with the gseek-only short-read aligners (real binaries).

``bwa-mem2`` and ``bowtie2`` have no gside legacy recipe; they run through
gseek and must produce the same per-gene aggregates as minimap2 on exact
reads.  Each aligner is skipped when its binary (or gseek) is missing.
"""

from __future__ import annotations

import random
import shutil

import pytest

from gside.analysis.read_screening import SCREEN_ALIGNERS, screen_reads
from gside.engine.gseek_bridge import gseek_available

READ_LEN = 150
COMP = str.maketrans("ACGT", "TGCA")
GENES = ("inva", "sopB", "unknown_gene")
GENE_LEN = 600


def _sequence(seed: int, length: int) -> str:
    """Random sequence from *one* RNG (re-seeding per base yields a homopolymer)."""
    rng = random.Random(seed)
    sequence = "".join(rng.choice("ACGT") for _ in range(length))
    assert len({sequence[i : i + 31] for i in range(length - 31)}) > 0.95 * (length - 31)
    return sequence


def _read(seq: str, start: int, name: str) -> str:
    return f"@{name}\n{seq[start : start + READ_LEN]}\n+\n{'I' * READ_LEN}\n"


@pytest.fixture(scope="module")
def panel(tmp_path_factory: pytest.TempPathFactory):
    """Three unrelated marker genes; reads only from the first two."""
    root = tmp_path_factory.mktemp("screen_panel")
    seqs = {gene: _sequence(seed, GENE_LEN) for seed, gene in enumerate(GENES, start=11)}
    markers = root / "markers.fasta"
    markers.write_text(
        "".join(
            f">gside|db=t|gene={gene}|acc={gene}.1|func=primary\n{seqs[gene]}\n" for gene in GENES
        )
    )
    # 16 reads tile inva end to end (stride 30); 10 reads cover sopB[0:420].
    single = "".join(
        _read(seqs["inva"], start, f"a{start}") for start in range(0, GENE_LEN - READ_LEN + 1, 30)
    ) + "".join(_read(seqs["sopB"], start, f"b{start}") for start in range(0, 271, 30))
    (root / "single.fq").write_text(single)
    # Paired: 300 bp fragments from inva, 150 bp mates.
    r1 = r2 = ""
    for start in range(0, GENE_LEN - 300 + 1, 30):
        fragment = seqs["inva"][start : start + 300]
        r1 += _read(fragment, 0, f"p{start}/1")
        r2 += f"@p{start}/2\n{fragment[-READ_LEN:].translate(COMP)[::-1]}\n+\n{'I' * READ_LEN}\n"
    (root / "R1.fq").write_text(r1)
    (root / "R2.fq").write_text(r2)
    return markers, root / "single.fq", (root / "R1.fq", root / "R2.fq")


def _hits_by_gene(reads, markers, aligner, tmp_path, monkeypatch):
    monkeypatch.setenv("GSEEK_CACHE_DIR", str(tmp_path / "gseek-cache"))
    monkeypatch.setenv("GSIDE_ENGINE", "gseek")
    return {hit["gene"]: hit for hit in screen_reads(reads, markers, aligner=aligner, min_mapq=20)}


@pytest.mark.parametrize("aligner", [a for a in SCREEN_ALIGNERS if a != "minimap2"])
@pytest.mark.skipif(not gseek_available(), reason="gseek not installed")
def test_short_read_aligner_matches_minimap2_on_exact_reads(aligner, panel, tmp_path, monkeypatch):
    if shutil.which(aligner) is None:
        pytest.skip(f"{aligner} not on PATH")
    markers, single, paired = panel

    hits = _hits_by_gene(single, markers, aligner, tmp_path, monkeypatch)
    reference = _hits_by_gene(single, markers, "minimap2", tmp_path / "mm2", monkeypatch)

    assert set(hits) == {"inva", "sopb"}, "unrelated gene must not attract reads"
    assert set(hits) == set(reference)
    expected = {"inva": (16, 100.0, 4.0), "sopb": (10, 70.0, 2.5)}  # reads, coverage, depth
    for gene, (reads, coverage, depth) in expected.items():
        assert hits[gene]["identity"] == pytest.approx(100.0, abs=1e-6)
        assert hits[gene]["coverage"] == pytest.approx(coverage, abs=0.1)
        assert hits[gene]["reads"] == reads
        assert hits[gene]["mean_depth"] == pytest.approx(depth)
        assert hits[gene]["mapq_mean"] >= 20.0
        # MAPQ scales differ between aligners; every other aggregate agrees.
        for field in ("identity", "coverage", "reads", "mean_depth", "aligned_bases", "ref_len"):
            assert hits[gene][field] == pytest.approx(reference[gene][field]), field


@pytest.mark.parametrize("aligner", SCREEN_ALIGNERS)
@pytest.mark.skipif(not gseek_available(), reason="gseek not installed")
def test_paired_end_counts_every_mate(aligner, panel, tmp_path, monkeypatch):
    if shutil.which(aligner) is None:
        pytest.skip(f"{aligner} not on PATH")
    markers, _, paired = panel

    hits = _hits_by_gene(paired, markers, aligner, tmp_path, monkeypatch)

    (hit,) = hits.values()
    assert hit["identity"] == pytest.approx(100.0, abs=1e-6)
    assert hit["coverage"] == pytest.approx(100.0, abs=0.1)
    # 11 fragments × 2 mates, every mate counted once.
    assert hit["reads"] == 22
    assert hit["mean_depth"] == pytest.approx(22 * READ_LEN / GENE_LEN)
