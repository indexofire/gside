"""Integration checks for the gseek-only alignment path.

These use the tracked marker/panel databases and real external binaries.
Cases skip when the required database file or binary is absent.
"""

from __future__ import annotations

import random
import subprocess
from pathlib import Path

import pytest

pytest.importorskip("gseek")

from gseek.io import read_fasta  # noqa: E402

from gside.analysis.ani_identifier import identify_by_ani  # noqa: E402
from gside.analysis.multigene_identifier import identify_multigene  # noqa: E402
from gside.analysis.read_screening import screen_reads  # noqa: E402
from gside.config import which  # noqa: E402
from gside.engine import gseek_bridge  # noqa: E402
from gside.marker_db import gene_from_seqid  # noqa: E402

_REPO = Path(__file__).resolve().parents[2]
_MARKERS = _REPO / "data" / "db" / "D1_marker" / "default" / "markers.fasta"
_GENOME = _REPO / "data" / "db" / "D2_ani" / "genomes" / "GCF_000006745.1_ASM674v1_genomic.fna"
_MASH_DB = _REPO / "data" / "db" / "D3_mash" / "mash.msh"
_K12 = _REPO / "data" / "db" / "D2_ani" / "genomes" / "GCF_000005845.2_ASM584v2_genomic.fna"
_PANEL_DB = _REPO / "data" / "db" / "D2_ani" / "panel.sketch"

_READY = (
    _MARKERS.is_file()
    and _GENOME.is_file()
    and which("blastn") is not None
    and which("minimap2") is not None
)


@pytest.mark.skipif(not _READY, reason="marker DB or aligners missing")
class TestMarkerMode:
    def test_tracked_vibrio_genome_is_identified(self, tmp_path, monkeypatch):
        monkeypatch.setenv("GSEEK_CACHE_DIR", str(tmp_path / "gseek-cache"))
        result = identify_multigene(str(_GENOME))
        assert result.species == "Vibrio_cholerae"
        assert result.confidence in {"high", "medium"}
        assert result.detected_markers

    def test_synthetic_reads_are_screened(self, tmp_path, monkeypatch):
        marker = read_fasta(_MARKERS)[0]
        sequence = marker.sequence[100:250]
        reads = tmp_path / "reads.fq"
        reads.write_text(
            f"@r1\n{sequence}\n+\n{'I' * len(sequence)}\n@r2\n{sequence[20:150]}\n+\n{'I' * 130}\n",
            encoding="utf-8",
        )
        monkeypatch.setenv("GSEEK_CACHE_DIR", str(tmp_path / "gseek-cache"))

        hits = screen_reads(reads, _MARKERS, threads=2, min_mapq=0)
        by_gene = {hit["gene"]: hit for hit in hits}
        expected = gene_from_seqid(marker.sequence_id).lower()
        assert expected in by_gene
        assert by_gene[expected]["coverage"] > 0


@pytest.mark.skipif(
    not (_MASH_DB.is_file() and _K12.is_file()) or which("mash") is None,
    reason="mash DB or binary missing",
)
class TestMashMode:
    def test_assembly_hit(self, tmp_path, monkeypatch):
        monkeypatch.setenv("GSEEK_CACHE_DIR", str(tmp_path / "gseek-cache"))
        result = identify_by_ani(str(_K12), mode="mash").result
        assert result["species"] == "Escherichia_coli"
        assert result["confidence"] == "high"
        assert result["identity"] == pytest.approx(1.0, abs=1e-3)

    def test_reads_hit(self, tmp_path, monkeypatch):
        genome = "".join(
            line.strip() for line in _K12.read_text().splitlines() if not line.startswith(">")
        )
        rng = random.Random(20261033)
        reads = tmp_path / "reads.fq"
        with reads.open("w", encoding="utf-8") as handle:
            for index in range(5000):
                start = rng.randrange(0, len(genome) - 150)
                sequence = genome[start : start + 150]
                handle.write(f"@r{index}\n{sequence}\n+\n{'I' * 150}\n")

        monkeypatch.setenv("GSEEK_CACHE_DIR", str(tmp_path / "gseek-cache"))
        result = identify_by_ani(str(reads), mode="mash").result
        assert result["species"] == "Escherichia_coli"
        assert result["identity"] > 0.5


@pytest.mark.skipif(
    not _PANEL_DB.is_dir() or which("skani") is None,
    reason="panel sketched DB or skani missing",
)
def test_panel_ani_hit(tmp_path, monkeypatch):
    monkeypatch.setenv("GSEEK_CACHE_DIR", str(tmp_path / "gseek-cache"))
    result = identify_by_ani(str(_K12), mode="ani").result
    assert result["species"] == "Escherichia_coli"
    assert result["confidence"] == "high"
    assert result["ani"] >= 95.0


@pytest.mark.skipif(which("sourmash") is None, reason="sourmash not available")
def test_sourmash_external_signature_gather(tmp_path, monkeypatch):
    random.seed(20261032)
    sequence = "".join(random.choice("ACGT") for _ in range(200_000))
    target = tmp_path / "target.fa"
    target.write_text(f">target\n{sequence}\n", encoding="utf-8")
    query = tmp_path / "query.fa"
    query.write_text(f">query\n{sequence[500:95_500]}\n", encoding="utf-8")
    query2 = tmp_path / "query2.fa"
    query2.write_text(f">query2\n{sequence[100_000:195_000]}\n", encoding="utf-8")
    reference = tmp_path / "refs.sig"
    subprocess.run(
        [
            "sourmash",
            "sketch",
            "dna",
            "-p",
            "k=31,scaled=1000",
            "-o",
            str(reference),
            str(target),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    monkeypatch.setenv("GSEEK_CACHE_DIR", str(tmp_path / "gseek-cache"))
    rows = gseek_bridge.sourmash_gather([query, query2], reference)
    assert rows
    assert 0.0 <= float(rows[0]["f_unique_weighted"]) <= 1.0
