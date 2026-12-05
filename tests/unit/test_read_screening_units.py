"""Unit tests for FASTQ screening (gseek delegation + read-length presets)."""

from __future__ import annotations

import gzip

import pytest

from gside.analysis import read_screening as rs


class TestIsFastq:
    @pytest.mark.parametrize(
        "name,expected",
        [
            ("r.fq", True),
            ("r.fastq", True),
            ("r.fq.gz", True),
            ("r.FASTQ.GZ", True),
            ("r.fq.bz2", True),
            ("g.fna", False),
            ("g.fasta", False),
            ("notes.txt", False),
        ],
    )
    def test_suffixes(self, name, expected):
        assert rs.is_fastq(name) is expected


class TestMeanReadLength:
    def test_plain_fastq(self, tmp_path):
        fq = tmp_path / "r.fq"
        fq.write_text("@a\nACGT\n+\nIIII\n@b\nACGTACGT\n+\nIIIIIIII\n")
        assert rs.mean_read_length(fq) == pytest.approx(6.0)

    def test_gzip_fastq(self, tmp_path):
        fq = tmp_path / "r.fq.gz"
        with gzip.open(fq, "wt") as fh:
            fh.write("@a\nACGTACGTAC\n+\nIIIIIIIIII\n")
        assert rs.mean_read_length(fq) == pytest.approx(10.0)

    def test_empty_is_zero(self, tmp_path):
        fq = tmp_path / "r.fq"
        fq.write_text("")
        assert rs.mean_read_length(fq) == 0.0

    def test_non_at_header_is_skipped(self, tmp_path):
        fq = tmp_path / "r.fq"
        fq.write_text("junk line\n@a\nACGT\n+\nIIII\n")
        assert rs.mean_read_length(fq) == pytest.approx(4.0)


class TestReadAligner:
    def test_default_is_minimap2(self, monkeypatch):
        monkeypatch.delenv("GSIDE_READ_ALIGNER", raising=False)
        assert rs.read_aligner() == "minimap2"

    @pytest.mark.parametrize("raw", ["bwa-mem2", "BOWTIE2", " bowtie2 "])
    def test_env_selects_aligner(self, monkeypatch, raw):
        monkeypatch.setenv("GSIDE_READ_ALIGNER", raw)
        assert rs.read_aligner() == raw.strip().lower()

    def test_unknown_is_actionable(self, monkeypatch):
        monkeypatch.setenv("GSIDE_READ_ALIGNER", "bwa-mem")
        with pytest.raises(RuntimeError, match="unknown GSIDE_READ_ALIGNER"):
            rs.read_aligner()


class TestScreenReads:
    def _fake_gseek(self, monkeypatch, seen, hits=None):
        monkeypatch.setattr(rs, "mean_read_length", lambda path: 150.0)

        def fake_screen(files, markers, *, threads, preset, min_mapq, backend):
            seen.update(
                files=files,
                markers=markers,
                threads=threads,
                preset=preset,
                min_mapq=min_mapq,
                backend=backend,
            )
            return hits or []

        monkeypatch.setattr(rs, "screen_reads_gseek", fake_screen)

    def test_short_reads_use_sr_preset_and_delegate(self, monkeypatch):
        monkeypatch.delenv("GSIDE_READ_ALIGNER", raising=False)
        seen: dict[str, object] = {}
        self._fake_gseek(monkeypatch, seen, [{"gene": "inva"}])
        hits = rs.screen_reads("r.fq", "markers.fasta", threads=2, min_mapq=30)
        assert hits == [{"gene": "inva"}]
        assert seen == {
            "files": ["r.fq"],
            "markers": "markers.fasta",
            "threads": 2,
            "preset": "sr",
            "min_mapq": 30,
            "backend": "minimap2",
        }

    def test_long_reads_use_map_ont_preset(self, monkeypatch, tmp_path):
        seen: dict[str, object] = {}
        self._fake_gseek(monkeypatch, seen)
        monkeypatch.setattr(rs, "mean_read_length", lambda path: 1000.0)
        rs.screen_reads("r.fq", "markers.fasta")
        assert seen["preset"] == "map-ont"

    def test_paired_mates_are_one_invocation(self, monkeypatch):
        monkeypatch.setattr(rs, "mean_read_length", lambda path: 150.0)
        seen: dict[str, object] = {}
        self._fake_gseek(monkeypatch, seen)
        rs.screen_reads(["r1.fq", "r2.fq"], "markers.fasta")
        assert seen["files"] == ["r1.fq", "r2.fq"]

    def test_explicit_aligner_wins_over_env(self, monkeypatch, tmp_path):
        monkeypatch.setenv("GSIDE_READ_ALIGNER", "bowtie2")
        seen: dict[str, object] = {}
        self._fake_gseek(monkeypatch, seen)
        rs.screen_reads("r.fq", "markers.fasta", aligner="bwa-mem2")
        assert seen["backend"] == "bwa-mem2"

    def test_unknown_aligner_argument_is_actionable(self, tmp_path):
        with pytest.raises(RuntimeError, match="unknown read aligner"):
            rs.screen_reads("r.fq", "markers.fasta", aligner="bwa")

    def test_env_aligner_is_forwarded(self, monkeypatch):
        monkeypatch.setenv("GSIDE_READ_ALIGNER", "bowtie2")
        seen: dict[str, object] = {}
        self._fake_gseek(monkeypatch, seen)
        rs.screen_reads("r.fq", "markers.fasta")
        assert seen["backend"] == "bowtie2"

    def test_empty_read_file_uses_short_preset(self, monkeypatch, tmp_path):
        seen: dict[str, object] = {}
        self._fake_gseek(monkeypatch, seen)
        fq = tmp_path / "empty.fq"
        fq.write_text("")
        rs.screen_reads(fq, "markers.fasta")
        assert seen["preset"] == "sr"
