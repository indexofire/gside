"""Unit tests for minimap2 read screening (PAF parsing + breadth aggregation)."""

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


class TestPafParsing:
    def test_primary_row(self):
        row = rs._parse_paf_line(
            "r1\t150\t0\t150\t+\tgside|db=t|gene=inva|acc=M90846.1\t900\t10\t160\t148\t150\t60\ttp:A:P"
        )
        assert row == {
            "qname": "r1",
            "tname": "gside|db=t|gene=inva|acc=M90846.1",
            "tlen": 900,
            "tstart": 10,
            "tend": 160,
            "nmatch": 148,
            "alen": 150,
            "mapq": 60,
        }

    def test_secondary_row_skipped(self):
        assert (
            rs._parse_paf_line(
                "r1\t150\t0\t150\t+\tgside|db=t|gene=inva|acc=x\t900\t10\t160\t148\t150\t0\ttp:A:S"
            )
            is None
        )

    def test_short_row_skipped(self):
        assert rs._parse_paf_line("r1\t150\t0") is None

    def test_non_numeric_row_skipped(self):
        assert rs._parse_paf_line("a\tb\tc\td\te\tf\tg\th\ti\tj\tk") is None


class TestAggregate:
    def _row(
        self,
        tstart,
        tend,
        nmatch=145,
        alen=150,
        tlen=300,
        tname="gside|db=test|gene=inva|acc=t|func=primary",
        mapq=60,
        qname="r",
    ):
        return {
            "qname": qname,
            "tname": tname,
            "tlen": tlen,
            "tstart": tstart,
            "tend": tend,
            "nmatch": nmatch,
            "alen": alen,
            "mapq": mapq,
        }

    def test_depth_fields_are_reported(self):
        hits = rs._aggregate([self._row(0, 150, qname="r1"), self._row(150, 300, qname="r2")])
        assert hits[0]["mean_depth"] == pytest.approx(1.0)
        assert hits[0]["reads"] == 2
        assert hits[0]["aligned_bases"] == 300
        assert hits[0]["mapq_mean"] == 60.0

    def test_min_mapq_drops_low_quality_rows(self):
        hits = rs._aggregate(
            [self._row(0, 150, mapq=5), self._row(0, 150, qname="r2", mapq=60)],
            min_mapq=20,
        )
        assert len(hits) == 1
        assert hits[0]["reads"] == 1

    def test_breadth_is_union_of_intervals(self):
        hits = rs._aggregate([self._row(0, 150), self._row(100, 250)])
        assert hits[0]["coverage"] == pytest.approx(83.3)
        assert hits[0]["ref_len"] == 300
        assert hits[0]["gene"] == "inva"

    def test_identity_is_alignment_weighted(self):
        hits = rs._aggregate(
            [
                self._row(0, 100, nmatch=100, alen=100),
                self._row(100, 200, nmatch=80, alen=100),
            ]
        )
        assert hits[0]["identity"] == pytest.approx(90.0)

    def test_multiple_targets(self):
        hits = rs._aggregate(
            [
                self._row(0, 150, tname="gside|db=test|gene=inva|acc=t|func=primary"),
                self._row(0, 60, tname="gside|db=test|gene=mapa|acc=t|func=primary", tlen=120),
            ]
        )
        by_gene = {hit["gene"]: hit for hit in hits}
        assert by_gene["inva"]["coverage"] == pytest.approx(50.0)
        assert by_gene["mapa"]["coverage"] == pytest.approx(50.0)

    def test_zero_length_alignment_skipped(self):
        assert rs._aggregate([self._row(0, 0, alen=0)]) == []


class TestScreenReads:
    def _stub(self, monkeypatch, stdout, mean=150.0):
        seen = {}

        def fake_run(cmd, **kwargs):
            seen["cmd"] = cmd
            return type("P", (), {"stdout": stdout})()

        monkeypatch.setattr(rs, "require_bin", lambda *a, **k: "/bin/minimap2")
        monkeypatch.setattr(rs, "run_checked", fake_run)
        monkeypatch.setattr(rs, "mean_read_length", lambda path: mean)
        return seen

    def test_short_reads_use_sr_preset(self, monkeypatch, tmp_path):
        seen = self._stub(monkeypatch, "")
        rs.screen_reads("r.fq", "markers.fasta", threads=8)
        cmd = seen["cmd"]
        assert cmd[1] == "-x" and cmd[2] == "sr"
        assert "--secondary=no" in cmd
        assert cmd[cmd.index("-t") + 1] == "8"
        assert cmd[-2:] == ["markers.fasta", "r.fq"]

    def test_long_reads_use_map_ont(self, monkeypatch, tmp_path):
        seen = self._stub(monkeypatch, "", mean=5000.0)
        rs.screen_reads("r.fq", "markers.fasta")
        assert seen["cmd"][2] == "map-ont"

    def test_rows_are_aggregated(self, monkeypatch):
        paf = (
            "r1\t150\t0\t150\t+\tgside|db=t|gene=inva|acc=x\t300\t0\t150\t145\t150\t60\ttp:A:P\n"
            "r2\t150\t0\t150\t+\tgside|db=t|gene=inva|acc=x\t300\t150\t300\t145\t150\t60\ttp:A:P\n"
        )
        self._stub(monkeypatch, paf)
        hits = rs.screen_reads("r.fq", "markers.fasta")
        assert hits[0]["gene"] == "inva"
        assert hits[0]["coverage"] == pytest.approx(100.0)

    def test_no_alignments_is_empty(self, monkeypatch):
        self._stub(monkeypatch, "")
        assert rs.screen_reads("r.fq", "markers.fasta") == []


class TestEngineSelection:
    def test_gseek_delegates_to_bridge(self, monkeypatch):
        monkeypatch.setenv("GSIDE_ENGINE", "gseek")
        monkeypatch.setattr(rs, "mean_read_length", lambda path: 150.0)
        seen = {}

        def fake_screen(files, markers, *, threads, preset, min_mapq):
            seen.update(
                files=files, markers=markers, threads=threads, preset=preset, min_mapq=min_mapq
            )
            return [{"gene": "inva"}]

        monkeypatch.setattr(rs, "screen_reads_gseek", fake_screen)
        assert rs.screen_reads("r.fq", "markers.fasta", threads=2) == [{"gene": "inva"}]
        assert seen == {
            "files": ["r.fq"],
            "markers": "markers.fasta",
            "threads": 2,
            "preset": "sr",
            "min_mapq": 20,
        }

    def test_shadow_runs_both_and_returns_legacy(self, monkeypatch):
        monkeypatch.setenv("GSIDE_ENGINE", "shadow")
        monkeypatch.setattr(rs, "mean_read_length", lambda path: 150.0)
        monkeypatch.setattr(
            rs,
            "_screen_reads_legacy",
            lambda files, markers, threads, preset, min_mapq=20: [{"gene": "old"}],
        )
        monkeypatch.setattr(
            rs,
            "screen_reads_gseek",
            lambda files, markers, *, threads, preset, min_mapq=20: [{"gene": "new"}],
        )
        seen = {}
        monkeypatch.setattr(rs, "log_screen_shadow", lambda old, new: seen.update(old=old, new=new))
        assert rs.screen_reads("r.fq", "markers.fasta") == [{"gene": "old"}]
        assert seen == {"old": [{"gene": "old"}], "new": [{"gene": "new"}]}

    def test_invalid_engine_mode_fails_before_tool_discovery(self, monkeypatch):
        monkeypatch.setenv("GSIDE_ENGINE", "fastest")
        monkeypatch.setattr(rs, "mean_read_length", lambda path: 150.0)
        with pytest.raises(RuntimeError, match="unknown GSIDE_ENGINE"):
            rs.screen_reads("r.fq", "markers.fasta")


class TestMalformedInputs:
    def test_non_at_header_is_skipped(self, tmp_path):
        fq = tmp_path / "r.fq"
        fq.write_text("junk line\n@a\nACGT\n+\nIIII\n")
        assert rs.mean_read_length(fq) == pytest.approx(4.0)

    def test_paf_non_numeric_field_skipped(self):
        row = "r1\t150\t0\t150\t+\tt\tnotanint\t0\t150\t145\t150\t60\ttp:A:P"
        assert rs._parse_paf_line(row) is None

    def test_contained_interval_is_ignored(self):
        row = {
            "qname": "r",
            "tname": "gside|db=test|gene=x|acc=t|func=primary",
            "tlen": 300,
            "tstart": 0,
            "tend": 300,
            "nmatch": 300,
            "alen": 300,
        }
        inner = dict(row, tstart=10, tend=50, nmatch=40, alen=40)
        hits = rs._aggregate([row, inner])
        assert hits[0]["coverage"] == pytest.approx(100.0)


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


def _hit(gene="inva"):
    return {
        "gene": gene,
        "identity": 100.0,
        "coverage": 100.0,
        "mean_depth": 1.0,
        "reads": 1,
        "aligned_bases": 150,
        "mapq_mean": 60.0,
        "ref_len": 150,
        "seqid": "gside|db=t|gene=inva|acc=x",
    }


class TestScreenReadsAlignerDispatch:
    def _reads(self, tmp_path):
        fq = tmp_path / "reads.fq"
        fq.write_text("@r1\n" + "ACGT" * 37 + "AC\n+\n" + "I" * 150 + "\n")
        return fq

    def test_short_read_aligner_needs_gseek_engine(self, monkeypatch, tmp_path):
        monkeypatch.setenv("GSIDE_ENGINE", "legacy")
        monkeypatch.setenv("GSIDE_READ_ALIGNER", "bwa-mem2")
        with pytest.raises(RuntimeError, match="requires GSIDE_ENGINE=gseek"):
            rs.screen_reads(self._reads(tmp_path), tmp_path / "markers.fasta")

    def test_unknown_aligner_argument_is_actionable(self, tmp_path):
        with pytest.raises(RuntimeError, match="unknown read aligner"):
            rs.screen_reads(self._reads(tmp_path), tmp_path / "markers.fasta", aligner="bwa")

    @pytest.mark.parametrize("mode", ["gseek", "shadow"])
    def test_short_read_aligner_runs_gseek_only(self, monkeypatch, tmp_path, mode):
        monkeypatch.setenv("GSIDE_ENGINE", mode)
        monkeypatch.setenv("GSIDE_READ_ALIGNER", "bowtie2")
        calls = []

        def fake_gseek(files, markers_fasta, **kwargs):
            calls.append(kwargs)
            return [_hit()]

        def legacy_boom(*args, **kwargs):
            raise AssertionError("legacy minimap2 ran for a gseek-only aligner")

        monkeypatch.setattr(rs, "screen_reads_gseek", fake_gseek)
        monkeypatch.setattr(rs, "_screen_reads_legacy", legacy_boom)

        hits = rs.screen_reads(self._reads(tmp_path), tmp_path / "markers.fasta", min_mapq=30)
        assert hits[0]["gene"] == "inva"
        # Read length 150 < 300 selects the short-read preset; the SAM backends
        # receive it too but plan their own defaults.
        assert calls[0]["backend"] == "bowtie2"
        assert calls[0]["preset"] == "sr"
        assert calls[0]["min_mapq"] == 30

    def test_explicit_aligner_wins_over_env(self, monkeypatch, tmp_path):
        monkeypatch.setenv("GSIDE_ENGINE", "gseek")
        monkeypatch.setenv("GSIDE_READ_ALIGNER", "bowtie2")
        calls = []
        monkeypatch.setattr(
            rs, "screen_reads_gseek", lambda *a, backend, **k: calls.append(backend) or [_hit()]
        )
        rs.screen_reads(self._reads(tmp_path), tmp_path / "markers.fasta", aligner="bwa-mem2")
        assert calls == ["bwa-mem2"]

    def test_minimap2_default_keeps_the_engine_switch(self, monkeypatch, tmp_path):
        monkeypatch.delenv("GSIDE_READ_ALIGNER", raising=False)
        monkeypatch.setenv("GSIDE_ENGINE", "legacy")
        seen = {}
        monkeypatch.setattr(
            rs,
            "_screen_reads_legacy",
            lambda files, markers, threads, preset, min_mapq=20: (
                seen.__setitem__("preset", preset),
                [_hit()],
            )[1],
        )
        hits = rs.screen_reads(self._reads(tmp_path), tmp_path / "markers.fasta")
        assert hits[0]["gene"] == "inva"
        assert seen["preset"] == "sr"
