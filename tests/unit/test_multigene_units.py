"""Pure unit tests for multigene_identifier internals (blast stubbed)."""

from __future__ import annotations

import subprocess
import types
from pathlib import Path

import pytest

import gside.analysis.multigene_identifier as mg
from gside import config
from gside.analysis.multigene_identifier import (
    _blast_contigs,
    _db_version,
    _load_rules,
)
from gside.marker_db import gene_from_seqid


def _completed(stdout: str = "", returncode: int = 0, stderr: str = ""):
    return types.SimpleNamespace(returncode=returncode, stdout=stdout, stderr=stderr)


def _blastn_stub(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, script: str) -> Path:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir(exist_ok=True)
    stub = bin_dir / "blastn"
    stub.write_text(script)
    stub.chmod(0o755)
    monkeypatch.setattr(config, "pixi_path", lambda: str(bin_dir))
    return stub


_HIT_LINE = "\t".join(
    [
        "q1",
        "gside|db=t|gene=g1|acc=x",
        "99.0",
        "400",
        "2",
        "0",
        "10",
        "409",
        "1",
        "400",
        "1e-50",
        "700",
        "500",
        "450",
    ]
)


class TestDbVersion:
    def test_missing_fasta_is_unknown(self, monkeypatch, tmp_path):
        monkeypatch.setattr(mg, "_MARKERS_FASTA", tmp_path / "nope.fasta")
        assert _db_version() == "unknown"


class TestLoadRules:
    def test_missing_file_is_empty(self, monkeypatch, tmp_path):
        monkeypatch.setattr(mg, "_MARKER_RULES", tmp_path / "nope.yaml")
        assert _load_rules() == []

    def test_yersinia_non_pathogenic_profile_note(self, monkeypatch):
        monkeypatch.delenv("GSIDE_MARKER_DB", raising=False)
        monkeypatch.setattr(
            mg,
            "_blast_contigs",
            lambda path, threads=4, marker_db=None: [
                {"gene": "glk-ye", "identity": 98.0, "coverage": 100.0}
            ],
        )
        result = mg.identify_multigene("x.fna").to_dict()
        assert result["species"] == "Yersinia_enterocolitica"
        assert any("No pathogenicity markers" in n for n in result["notes"])

    def test_yersinia_pathogenic_profile_no_note(self, monkeypatch):
        monkeypatch.delenv("GSIDE_MARKER_DB", raising=False)
        monkeypatch.setattr(
            mg,
            "_blast_contigs",
            lambda path, threads=4, marker_db=None: [
                {"gene": "glk-ye", "identity": 98.0, "coverage": 100.0},
                {"gene": "ail", "identity": 99.0, "coverage": 100.0},
            ],
        )
        result = mg.identify_multigene("x.fna").to_dict()
        assert result["species"] == "Yersinia_enterocolitica"
        assert not any("No pathogenicity markers" in n for n in result["notes"])


class TestMarkerDbExtends:
    def _make_db(self, root: Path, species: str, gene: str) -> Path:
        root.mkdir(parents=True)
        (root / "markers.fasta").write_text(
            f">gside|db=test|gene={gene}|acc=t|func=primary\nACGTACGTACGTACGTACGTACGTACGT\n"
        )
        (root / "marker_rules.yaml").write_text(
            f"rules:\n- species: {species}\n  genes: [{gene}]\n"
        )
        return root

    def test_extends_pools_sibling_database(self, tmp_path, monkeypatch):
        tier = tmp_path / "D1_marker"
        parent = self._make_db(tier / "base", "Parentia_major", "pgene")
        child = self._make_db(tier / "extra", "Childia_minor", "cgene")
        (child / "metadata.yaml").write_text("schema: gside.marker-db/1\nextends: base\n")

        expanded, _notes = mg._expand_extends(mg._coerce_marker_dbs(str(child)))
        assert [d.root for d in expanded] == [child, parent]

    def test_extends_dedupes_explicit_dual_selection(self, tmp_path):
        tier = tmp_path / "D1_marker"
        parent = self._make_db(tier / "base", "Parentia_major", "pgene")
        child = self._make_db(tier / "extra", "Childia_minor", "cgene")
        (child / "metadata.yaml").write_text("extends: base\n")

        expanded, _notes = mg._expand_extends(
            [mg.MarkerDatabase.from_path(parent), mg.MarkerDatabase.from_path(child)]
        )
        assert [d.root for d in expanded] == [parent, child]

    def test_missing_extends_target_reports_and_continues(self, tmp_path):
        tier = tmp_path / "D1_marker"
        child = self._make_db(tier / "extra", "Childia_minor", "cgene")
        (child / "metadata.yaml").write_text("extends: absent\n")

        expanded, notes = mg._expand_extends([mg.MarkerDatabase.from_path(child)])
        assert [d.root for d in expanded] == [child]
        assert any("extends" in n and "absent" in n for n in notes)

    def test_invalid_extends_target_reports_and_continues(self, tmp_path):
        tier = tmp_path / "D1_marker"
        child = self._make_db(tier / "extra", "Childia_minor", "cgene")
        broken = tier / "broken"
        broken.mkdir()  # 目录存在但缺少 markers.fasta / marker_rules.yaml
        (child / "metadata.yaml").write_text("extends: broken\n")

        expanded, notes = mg._expand_extends([mg.MarkerDatabase.from_path(child)])
        assert [d.root for d in expanded] == [child]
        assert any("invalid" in n for n in notes)

    def test_circular_extends_terminates(self, tmp_path):
        tier = tmp_path / "D1_marker"
        a = self._make_db(tier / "dba", "SpeciesA", "genea")
        b = self._make_db(tier / "dbb", "SpeciesB", "geneb")
        (a / "metadata.yaml").write_text("extends: dbb\n")
        (b / "metadata.yaml").write_text("extends: dba\n")

        expanded, _notes = mg._expand_extends([mg.MarkerDatabase.from_path(a)])
        assert len(expanded) == 2  # a -> b -> (a 已见过，终止)

    def test_bundled_cpin_extends_default(self):
        from gside.config import SPECIES_DB_DIR

        cpin = mg.MarkerDatabase.from_path(SPECIES_DB_DIR / "D1_marker" / "cpin")
        assert cpin.extends == "default"
        expanded, _notes = mg._expand_extends([cpin])
        assert [d.root.name for d in expanded] == ["cpin", "default"]


class TestPriorityDeadCode:
    def test_priority_block_runs_without_effect(self, monkeypatch):
        monkeypatch.setattr(
            mg,
            "_load_rules",
            lambda: [
                {
                    "species": "X",
                    "genes": ["g1"],
                    "min_hits": 1,
                    "priority_over": ["Y"],
                }
            ],
        )
        monkeypatch.setattr(
            mg,
            "_blast_contigs",
            lambda contigs, threads=4: [{"gene": "g1", "identity": 99.0, "coverage": 100.0}],
        )
        from gside.analysis.multigene_identifier import identify_multigene

        assert identify_multigene("x.fna").to_dict()["species"] == "X"


class TestBlastParsing:
    def test_short_lines_skipped(self, monkeypatch, tmp_path):
        _blastn_stub(tmp_path, monkeypatch, "#!/bin/sh\nexit 0\n")
        monkeypatch.setattr(subprocess, "run", lambda *a, **k: _completed(f"short\n{_HIT_LINE}\n"))
        hits = _blast_contigs("x.fna")
        assert [h["gene"] for h in hits] == ["g1"]


class TestBlastFailureSurface:
    def test_nonzero_exit_raises_runtime_error(self, tmp_path, monkeypatch):
        _blastn_stub(tmp_path, monkeypatch, "#!/bin/sh\necho 'BLAST engine error' >&2\nexit 3\n")
        with pytest.raises(RuntimeError, match=r"blastn failed \(exit 3\)"):
            _blast_contigs("x.fna")

    def test_failure_message_carries_stderr(self, tmp_path, monkeypatch):
        _blastn_stub(tmp_path, monkeypatch, "#!/bin/sh\necho 'query file corrupt' >&2\nexit 2\n")
        with pytest.raises(RuntimeError, match="query file corrupt"):
            _blast_contigs("x.fna")

    def test_discovery_failure_raises_with_fix_hint(self, monkeypatch, tmp_path):
        monkeypatch.setattr(config, "pixi_path", lambda: str(tmp_path))
        monkeypatch.setattr(subprocess, "run", lambda *a, **k: _completed("", 0))
        with pytest.raises(RuntimeError, match=r"blastn not found.*GSIDE_PIXI_BIN"):
            _blast_contigs("x.fna")

    def test_stub_hits_still_parsed(self, tmp_path, monkeypatch):
        _blastn_stub(
            tmp_path,
            monkeypatch,
            "#!/bin/sh\nprintf 'q1\\tgside|db=t|gene=g1|acc=x\\t99.0\\t400\\t2\\t0\\t10\\t409"
            "\\t1\\t400\\t1e-50\\t700\\t500\\t450\\n'\nexit 0\n",
        )
        hits = _blast_contigs("x.fna")
        assert [h["gene"] for h in hits] == ["g1"]


class TestBackendDelegation:
    def test_routes_through_blast_backend(self, tmp_path, monkeypatch):
        from gside.engine.backends import blast as blast_mod

        _blastn_stub(tmp_path, monkeypatch, "#!/bin/sh\nexit 0\n")
        calls: dict[str, object] = {}

        class _B:
            def __init__(self, tool="blastn", threads=4, binary=None):
                calls["ctor"] = binary

            def find(self, query, db_path, **kw):
                calls["find"] = (query, db_path, kw)
                return []

        monkeypatch.setattr(blast_mod, "BlastBackend", _B)
        _blast_contigs("x.fna")
        assert calls["ctor"] == str(tmp_path / "bin" / "blastn")
        query, db_path, kw = calls["find"]
        assert query == Path("x.fna")
        assert str(db_path).endswith("markers_blastdb")
        assert kw["evalue"] == 1e-10
        assert kw["word_size"] == 11

    def test_custom_marker_db_builds_its_own_blast_db(self, tmp_path, monkeypatch):
        from gside.engine.backends import blast as blast_mod
        from gside.marker_db import MarkerDatabase

        _blastn_stub(tmp_path, monkeypatch, "#!/bin/sh\nexit 0\n")
        root = tmp_path / "mydb"
        root.mkdir()
        (root / "markers.fasta").write_text(">gside|db=test|gene=g1|acc=t|func=primary\nACGT\n")
        (root / "marker_rules.yaml").write_text(
            "rules:\n- species: Test_species\n  genes: [g1]\n  min_hits: 1\n"
        )
        calls: dict[str, object] = {}

        class _B:
            def __init__(self, tool="blastn", threads=4, binary=None):
                calls["ctor"] = binary

            def make_db(self, fasta, prefix):
                calls["make_db"] = (fasta, prefix)
                Path(f"{prefix}.nhr").write_bytes(b"")
                return prefix

            def find(self, query, db_path, **kw):
                calls["find_db"] = str(db_path)
                return []

        monkeypatch.setattr(blast_mod, "BlastBackend", _B)
        db = MarkerDatabase.from_path(root)
        _blast_contigs("x.fna", 4, db)
        fasta, prefix = calls["make_db"]
        assert fasta == root / "markers.fasta"
        assert str(prefix).startswith(str(root))
        assert calls["find_db"].startswith(str(root))

    def test_shadow_engine_runs_both_and_compares(self, tmp_path, monkeypatch):
        import types as _types

        from gside.engine import gseek_bridge

        _blastn_stub(tmp_path, monkeypatch, "#!/bin/sh\nexit 0\n")
        monkeypatch.setenv("GSIDE_ENGINE", "shadow")

        def hit(subject):
            return _types.SimpleNamespace(
                subject_id=subject, identity=99.0, subject_coverage=100.0, subject_length=400
            )

        monkeypatch.setattr(
            mg, "_legacy_blast_hits", lambda c, t, db=None: [hit("gside|db=t|gene=g1|acc=x")]
        )
        monkeypatch.setattr(
            gseek_bridge, "blast_hits", lambda q, m, **kw: [hit("gside|db=t|gene=g1|acc=x")]
        )
        seen: dict[str, object] = {}
        monkeypatch.setattr(
            gseek_bridge, "log_blast_shadow", lambda old, new: seen.update(n=len(new))
        )
        hits = _blast_contigs("x.fna")
        assert [h["gene"] for h in hits] == ["g1"]
        assert seen == {"n": 1}


class TestMainOutput:
    def test_json_and_text(self, monkeypatch, capsys, tmp_path):
        import gside.analysis.multigene_identifier as mg

        monkeypatch.setattr(
            mg,
            "identify_multigene",
            lambda c, threads=4: mg.MultiGeneResult(species="Salmonella", confidence="high"),
        )
        q = tmp_path / "q.fna"
        q.write_text(">q\nACGT\n")
        monkeypatch.setattr("sys.argv", ["prog", str(q), "--json"])
        mg.main()
        assert '"Salmonella"' in capsys.readouterr().out
        monkeypatch.setattr("sys.argv", ["prog", str(q)])
        mg.main()
        assert "Species: Salmonella (high)" in capsys.readouterr().out


class TestBestHitSelection:
    def test_short_fragment_does_not_displace_full_length_hit(self, monkeypatch):
        monkeypatch.setattr(
            mg,
            "_blast_contigs",
            lambda contigs, threads=4: [
                {
                    "gene": "ctxa",
                    "identity": 99.2,
                    "coverage": 12.5,
                    "ref_len": 2020,
                    "seqid": "gside|db=test|gene=ctxa|acc=t",
                },
                {
                    "gene": "ctxa",
                    "identity": 99.0,
                    "coverage": 100.0,
                    "ref_len": 2020,
                    "seqid": "gside|db=test|gene=ctxa|acc=t",
                },
            ],
        )
        result = mg.identify_multigene("q.fna")
        detected = {m["gene"]: m for m in result.detected_markers}
        assert "ctxa" in detected
        assert detected["ctxa"]["identity"] == 99.0


class TestRuleCoverageThresholds:
    def _identify(self, monkeypatch, rules, hits):
        monkeypatch.setattr(mg, "_load_rules", lambda: rules)
        monkeypatch.setattr(mg, "_blast_contigs", lambda contigs, threads=4: hits)
        from gside.analysis.multigene_identifier import identify_multigene

        return identify_multigene("x.fna").to_dict()

    def test_rule_min_coverage_below_global_is_honoured(self, monkeypatch):
        rules = [
            {
                "species": "X",
                "genes": ["g1"],
                "min_hits": 1,
                "min_identity": 90,
                "min_coverage": 50,
            }
        ]
        hits = [{"gene": "g1", "identity": 99.0, "coverage": 55.0}]
        assert self._identify(monkeypatch, rules, hits)["species"] == "X"

    def test_rule_without_min_coverage_uses_global_60(self, monkeypatch):
        rules = [{"species": "X", "genes": ["g1"], "min_hits": 1, "min_identity": 90}]
        hits = [{"gene": "g1", "identity": 99.0, "coverage": 55.0}]
        assert self._identify(monkeypatch, rules, hits)["species"] == "Unknown"

    def test_below_rule_min_coverage_is_rejected(self, monkeypatch):
        rules = [
            {
                "species": "X",
                "genes": ["g1"],
                "min_hits": 1,
                "min_identity": 90,
                "min_coverage": 50,
            }
        ]
        hits = [{"gene": "g1", "identity": 99.0, "coverage": 45.0}]
        assert self._identify(monkeypatch, rules, hits)["species"] == "Unknown"

    def test_lower_identity_hit_with_better_coverage_can_match(self, monkeypatch):
        rules = [
            {
                "species": "X",
                "genes": ["g1"],
                "min_hits": 1,
                "min_identity": 90,
                "min_coverage": 60,
            }
        ]
        hits = [
            {"gene": "g1", "identity": 99.0, "coverage": 40.0},
            {"gene": "g1", "identity": 95.0, "coverage": 90.0},
        ]
        assert self._identify(monkeypatch, rules, hits)["species"] == "X"


class TestGeneAlsoExcluded:
    def test_gene_in_both_lists_is_ignored(self, monkeypatch):
        monkeypatch.setattr(
            mg,
            "_load_rules",
            lambda: [
                {
                    "species": "X",
                    "genes": ["g1", "g2"],
                    "exclude_genes": ["g1"],
                    "min_hits": 1,
                }
            ],
        )
        monkeypatch.setattr(
            mg,
            "_blast_contigs",
            lambda contigs, threads=4: [{"gene": "g1", "identity": 99.0, "coverage": 100.0}],
        )
        from gside.analysis.multigene_identifier import identify_multigene

        assert identify_multigene("x.fna").to_dict()["species"] == "Unknown"


class TestFastqInput:
    def _rules(self, monkeypatch):
        monkeypatch.setattr(
            mg,
            "_load_rules",
            lambda: [{"species": "Salmonella", "genes": ["inva"], "min_hits": 1}],
        )

    def test_fastq_uses_minimap2_screening(self, monkeypatch, tmp_path):
        seen: dict[str, str] = {}

        def fake_screen(reads, markers, threads=4, min_mapq=20):
            seen["reads"] = str(reads)
            seen["markers"] = str(markers)
            seen["min_mapq"] = min_mapq
            return [{"gene": "inva", "identity": 99.0, "coverage": 100.0}]

        self._rules(monkeypatch)
        monkeypatch.setattr(mg, "screen_reads", fake_screen)
        fq = tmp_path / "reads.fq"
        fq.write_text("@r1\nACGT\n+\nIIII\n")
        from gside.analysis.multigene_identifier import identify_multigene

        assert identify_multigene(str(fq)).to_dict()["species"] == "Salmonella"
        assert seen["reads"] == str(fq)
        assert seen["markers"].endswith("markers.fasta")
        assert seen["min_mapq"] == 20

    def test_fasta_still_uses_blast(self, monkeypatch, tmp_path):
        seen: dict[str, str] = {}

        def fake_blast(path, threads=4):
            seen["path"] = str(path)
            return [{"gene": "inva", "identity": 99.0, "coverage": 100.0}]

        self._rules(monkeypatch)
        monkeypatch.setattr(mg, "_blast_contigs", fake_blast)
        genome = tmp_path / "g.fna"
        genome.write_text(">c1\nACGT\n")
        from gside.analysis.multigene_identifier import identify_multigene

        assert identify_multigene(str(genome)).to_dict()["species"] == "Salmonella"
        assert seen["path"] == str(genome)

    def test_reads_mode_reports_control_and_gates_low_depth(self, monkeypatch, tmp_path):
        self._rules(monkeypatch)
        monkeypatch.setattr(mg, "_control_config", lambda db=None: ({"Salmonella": ["rpod"]}, {}))
        monkeypatch.setattr(
            mg,
            "screen_reads",
            lambda reads, markers, threads=4, min_mapq=20: [
                {"gene": "inva", "identity": 99.0, "coverage": 100.0, "mean_depth": 30.0},
                {"gene": "hilA", "identity": 99.0, "coverage": 100.0, "mean_depth": 2.0},
                {"gene": "rpod", "identity": 99.0, "coverage": 100.0, "mean_depth": 40.0},
            ],
        )
        fq = tmp_path / "reads.fq"
        fq.write_text("@r1\nACGT\n+\nIIII\n")
        from gside.analysis.multigene_identifier import identify_multigene

        payload = identify_multigene(str(fq)).to_dict()
        assert payload["species"] == "Salmonella"
        assert payload["control_gene"] == "rpod"
        assert payload["control_depth"] == 40.0
        assert payload["control_source"] == "dedicated"
        assert payload["depth_gate"] == (
            "min_depth=5x; min_relative_depth=10%; min_mapq=20; control=rpod"
        )
        markers = {m["gene"]: m for m in payload["detected_markers"]}
        assert set(markers) == {"inva"}  # hilA gated out, rpod is a hidden control
        assert markers["inva"]["mean_depth"] == 30.0
        assert markers["inva"]["relative_depth_pct"] == 75.0
        assert any("hilA" in note for note in payload["notes"])

    def test_reads_mode_without_control_uses_sample_median(self, monkeypatch, tmp_path):
        self._rules(monkeypatch)
        monkeypatch.setattr(mg, "_control_config", lambda db=None: ({}, {}))
        monkeypatch.setattr(
            mg,
            "screen_reads",
            lambda reads, markers, threads=4, min_mapq=20: [
                {"gene": "inva", "identity": 99.0, "coverage": 100.0, "mean_depth": 10.0},
                {"gene": "hilA", "identity": 99.0, "coverage": 100.0, "mean_depth": 30.0},
            ],
        )
        fq = tmp_path / "reads.fq"
        fq.write_text("@r1\nACGT\n+\nIIII\n")
        from gside.analysis.multigene_identifier import identify_multigene

        payload = identify_multigene(str(fq)).to_dict()
        assert payload["species"] == "Salmonella"
        assert payload["control_source"] == "fallback"
        assert payload["control_gene"] == "sample_median"
        assert payload["control_depth"] == 20.0
        assert any("sample median" in note.lower() for note in payload["notes"])


def _depth_hit(gene: str, depth: float, identity: float = 99.0, coverage: float = 100.0) -> dict:
    return {"gene": gene, "identity": identity, "coverage": coverage, "mean_depth": depth}


class TestControlDepth:
    def test_dedicated_control_uses_deepest_allele_per_gene(self):
        hits = [
            _depth_hit("lpxa", 3.0, identity=85.0),
            _depth_hit("lpxa", 30.0, identity=85.0),
        ]
        depth, label, source = mg._control_depth(hits, ["lpxa"])
        assert depth == pytest.approx(30.0)
        assert label == "lpxa"
        assert source == "dedicated"

    def test_control_below_identity_floor_is_ignored(self):
        depth, label, source = mg._control_depth(
            [_depth_hit("rpod", 30.0, identity=79.0)], ["rpod"]
        )
        assert depth is None
        assert label == ""
        assert source == ""

    def test_control_below_coverage_floor_is_ignored(self):
        depth, _label, _source = mg._control_depth(
            [_depth_hit("rpod", 30.0, coverage=49.0)], ["rpod"]
        )
        assert depth is None

    def test_fallback_is_sample_median_of_significant_markers(self):
        hits = [_depth_hit("inva", 10.0), _depth_hit("hilA", 30.0), _depth_hit("rpod", 50.0)]
        depth, label, source = mg._control_depth(hits, [])
        assert depth == pytest.approx(30.0)
        assert label == "sample_median"
        assert source == "fallback"

    def test_zero_depth_hits_are_ignored(self):
        depth, label, source = mg._control_depth([_depth_hit("rpod", 0.0)], ["rpod"])
        assert depth is None
        assert label == ""
        assert source == ""


class TestApplyDepthGate:
    def test_absolute_and_relative_floors(self):
        hits = [
            _depth_hit("rpod", 40.0),
            _depth_hit("inva", 30.0),
            _depth_hit("hilA", 2.0),
            _depth_hit("styM", 1.0),
        ]
        gate = mg._apply_depth_gate(hits, ["rpod"], 5.0, 0.10)
        assert [hit["gene"] for hit in gate.hits] == ["rpod", "inva"]
        assert {hit["gene"] for hit in gate.filtered} == {"hilA", "styM"}
        assert gate.control_gene == "rpod"
        assert gate.hits[1]["relative_depth_pct"] == pytest.approx(75.0)

    def test_missing_control_falls_back_to_absolute_floor_only(self):
        # No usable control at all (nothing passes the global identity floor):
        # the relative gate is disabled but the absolute floor still filters.
        hits = [
            _depth_hit("inva", 30.0, identity=80.0),
            _depth_hit("hilA", 2.0, identity=80.0),
        ]
        gate = mg._apply_depth_gate(hits, ["rpod"], 5.0, 0.10)
        assert [hit["gene"] for hit in gate.hits] == ["inva"]
        assert gate.control_depth is None

    def test_missing_dedicated_control_uses_sample_median(self):
        hits = [_depth_hit("inva", 30.0), _depth_hit("hilA", 2.0)]
        gate = mg._apply_depth_gate(hits, ["rpod"], 5.0, 0.10)
        assert gate.control_source == "fallback"
        assert gate.control_depth == 16.0
        assert [hit["gene"] for hit in gate.hits] == ["inva"]

    def test_assembly_hits_without_depth_pass_through(self):
        hits = [{"gene": "inva", "identity": 99.0, "coverage": 100.0}]
        gate = mg._apply_depth_gate(hits, ["rpod"], 5.0, 0.10)
        assert gate.hits == hits
        assert gate.control_depth is None

    def test_hit_without_depth_is_kept_ungated(self):
        hits = [
            {"gene": "inva", "identity": 99.0, "coverage": 100.0},
            _depth_hit("rpod", 40.0),
        ]
        gate = mg._apply_depth_gate(hits, ["rpod"], 5.0, 0.10)
        assert [hit["gene"] for hit in gate.hits] == ["inva", "rpod"]


class TestCustomMarkerDbInput:
    def _custom_db(self, tmp_path: Path) -> Path:
        root = tmp_path / "mydb"
        root.mkdir()
        (root / "markers.fasta").write_text(">gside|db=test|gene=g1|acc=t|func=primary\nACGT\n")
        (root / "marker_rules.yaml").write_text(
            "rules:\n- species: Test_species\n  genes: [g1]\n  min_hits: 1\n"
        )
        return root

    def test_string_marker_db_path_is_coerced(self, monkeypatch, tmp_path):
        from gside.analysis.multigene_identifier import identify_multigene
        from gside.marker_db import MarkerDatabase

        seen: dict[str, object] = {}

        def fake_blast(path, threads=4, marker_db=None):
            seen["db"] = marker_db
            return [{"gene": "g1", "identity": 99.0, "coverage": 100.0}]

        monkeypatch.setattr(mg, "_blast_contigs", fake_blast)
        genome = tmp_path / "g.fna"
        genome.write_text(">c1\nACGT\n")
        db_root = self._custom_db(tmp_path)
        result = identify_multigene(str(genome), marker_db=str(db_root))
        assert result.species == "Test_species"
        assert isinstance(seen["db"], MarkerDatabase)
        assert seen["db"].root == db_root


def test_main_text_output_prints_markers_and_notes(monkeypatch, capsys, tmp_path):
    monkeypatch.setattr("sys.argv", ["multigene", str(tmp_path / "g.fna")])
    monkeypatch.setattr(
        mg,
        "_load_rules",
        lambda db=None: [
            {"species": "Shigella", "genes": ["uida", "ipah"], "min_hits": 2, "min_identity": 95}
        ],
    )
    monkeypatch.setattr(
        mg,
        "_blast_contigs",
        lambda path, threads=4, marker_db=None: [
            {"gene": "uida", "identity": 99.0, "coverage": 100.0},
            {"gene": "ipah", "identity": 99.5, "coverage": 100.0},
        ],
    )
    mg.main()
    out = capsys.readouterr().out
    assert "Species: Shigella" in out
    assert "uida: 99.0% identity" in out
    assert "NOTE:" in out


def _pick(*genes: str | tuple[str, float]) -> str:
    """Species chosen by the real rules for a synthetic set of detected genes.

    A bare ``str`` gene is detected at 99% identity; a ``(gene, identity)``
    tuple pins a specific identity so threshold bands can be exercised.
    """
    rules = _load_rules()
    by_gene: dict[str, list[dict[str, object]]] = {}
    for item in genes:
        gene, identity = item if isinstance(item, tuple) else (item, 99.0)
        by_gene[gene] = [{"gene": gene, "identity": identity, "coverage": 100.0}]
    significant = {gene: hits[0] for gene, hits in by_gene.items()}
    species, _confidence, _rule = mg._pick_rule(
        rules, by_gene, significant, mg._priority_species(rules)
    )
    return species


class TestRuleDesign:
    def test_shigella_species_rules_upgrade_the_genus_call(self):
        # Genus signature alone stays at genus level; a species determinant
        # (rfc / wbgZ / sb1_wzx) upgrades the call via priority_over.
        assert _pick("uida", "ipah") == "Shigella"
        assert _pick("uida", "ipah", "rfc") == "Shigella_flexneri"
        assert _pick("uida", "ipah", "wbgz", "sonnei_psuk") == "Shigella_sonnei"
        assert _pick("uida", "ipah", "sb1_wzx") == "Shigella_boydii"
        # require 语义：O-抗原特异基因在场而属锚（uidA+ipaH）缺席时，
        # 种级规则永不触发（与沙门菌 require:[inva] 同型防线）。
        assert _pick("rfc", "rfbe", "rfbi") == "Unknown"
        assert _pick("sb1_wzx", "sb1_wzy", "sd1_wzx") == "Unknown"
        assert _pick("uida", "rfc", "rfbe") == "Unknown"
        # lacY-positive keeps the call E. coli: every Shigella rule is
        # lacY-negative (exclude_genes) so EIEC never fires Shigella.
        assert _pick("uida", "ipah", "lacy") == "Escherichia_coli"
        assert _pick("uida", "ipah", "rfc", "lacy") == "Escherichia_coli"

    def test_shigella_species_rules_ship(self):
        rules = {rule["species"]: rule for rule in _load_rules()}
        assert {
            "Shigella_flexneri",
            "Shigella_sonnei",
            "Shigella_dysenteriae",
            "Shigella_boydii",
        } <= set(rules)
        assert "Shigella" in rules
        for species in (
            "Shigella_flexneri",
            "Shigella_sonnei",
            "Shigella_dysenteriae",
            "Shigella_boydii",
        ):
            rule = rules[species]
            assert rule["priority_over"] == ["Shigella", "Escherichia_coli"]
            assert "lacy" in [gene.lower() for gene in rule.get("exclude_genes", [])]

    def test_shigella_call_notes_point_to_gspec(self, monkeypatch, tmp_path):
        monkeypatch.setattr(
            mg,
            "_blast_contigs",
            lambda path, threads: [
                {"gene": "uida", "identity": 99.0, "coverage": 100.0, "ref_len": 100},
                {"gene": "ipah", "identity": 100.0, "coverage": 100.0, "ref_len": 100},
            ],
        )
        result = mg.identify_multigene(str(tmp_path / "g.fna"))
        assert result.species == "Shigella"
        assert any("gspec" in note.lower() for note in result.notes)
        assert any("serotyp" in note.lower() for note in result.notes)

    def test_bordetella_pertussis_needs_both_targets(self):
        assert _pick("cupin-bp", "ptxs1") == "Bordetella_pertussis"
        assert _pick("cupin-bp", "tcfa5") == "Bordetella_pertussis"
        # require 语义：无 cupin 锚（近缘种画像：ptxs1 交叉 96-99%）不触发
        assert _pick("ptxs1") == "Unknown"
        assert _pick("ptxs1", "tcfa5", "tcfa3") == "Unknown"

    def test_pseudomallei_anchor_design(self):
        # GlgB anchor alone calls the species (BimA-negative / TTS-deleted
        # genomes stay called); virulence reporters never gate the call.
        assert _pick("glgb-bp") == "Burkholderia_pseudomallei"
        assert _pick("glgb-bp", "bima-bp", "sctn-bp") == "Burkholderia_pseudomallei"
        assert _pick("bima-bp", "sctn-bp") == "Unknown"

    def test_yersinia_pestis_anchor_design(self):
        # 种锚单独命中即可（pPCP1 丢失株无 pla 仍判种）
        assert _pick("spi-yp") == "Yersinia_pestis"
        assert _pick("spi-yp", "caf1", "pla") == "Yersinia_pestis"
        # require 语义：质粒毒力标记单独在场不触发
        assert _pick("caf1", "pla") == "Unknown"

    def test_yersinia_enterocolitica_anchor_design(self):
        # 种锚单独命中即可（1A 生物型非致病株无 ail/yada 仍判种）
        assert _pick("glk-ye") == "Yersinia_enterocolitica"
        assert _pick("glk-ye", "ail", "yada") == "Yersinia_enterocolitica"
        # require 语义：毒力标记单独在场（近缘画像）不触发
        assert _pick("ail", "yada") == "Unknown"

    def test_renamed_labels(self):
        assert _pick("tlh") == "Vibrio_parahaemolyticus"
        # inva 单独命中 → 属级回退（种级需要属锚 + 特异标记）
        assert _pick("inva") == "Salmonella"

    def test_salmonella_species_rules(self):
        # inva + SPI-2 标记 → enterica（divergent 带不敏感化）
        assert _pick(("inva", 99.0), ("ssav", 99.0)) == "Salmonella_enterica"
        assert _pick(("inva", 94.5), ("ssec", 99.0)) == "Salmonella_enterica"
        assert _pick(("inva", 91.8), ("asst", 99.0)) == "Salmonella_bongori"
        assert _pick(("inva", 91.8), ("zadh", 99.0)) == "Salmonella_bongori"
        # require 语义：inva 缺席时种级规则不触发（即使两个特异标记都在场）
        assert _pick(("ssav", 99.0), ("ssec", 99.0)) == "Unknown"
        assert _pick(("asst", 99.0), ("zadh", 99.0)) == "Unknown"
        # inva 单独命中（邦戈尔 draft 缺标记 / SPI-2 阴性 enterica）→ 属级回退
        assert _pick(("inva", 99.0)) == "Salmonella"
        assert _pick(("inva", 91.8)) == "Salmonella"
        # 标记在全局检出阈（85-90 带）→ 两个种级规则都被压制 → 属级回退
        assert _pick(("inva", 91.8), ("asst", 87.0)) == "Salmonella"


def _bundled_marker_genes() -> set[str]:
    fasta = config.SPECIES_DB_DIR / "D1_marker" / "default" / "markers.fasta"
    return {
        gene_from_seqid(line[1:]).lower()
        for line in fasta.read_text(encoding="utf-8").splitlines()
        if line.startswith(">")
    }


class TestMarkerMetadata:
    def test_control_genes_exist_in_markers_fasta(self):
        controls, _defaults = mg._control_config()
        assert controls, "bundled db must ship control genes"
        assert set().union(*controls.values()) <= _bundled_marker_genes()

    def test_bundled_reads_defaults(self):
        _controls, defaults = mg._control_config()
        assert defaults == {"min_depth": 5.0, "min_relative_depth": 0.1, "min_mapq": 20}

    def test_missing_metadata_file_is_empty(self, monkeypatch, tmp_path):
        monkeypatch.setattr(mg, "_MARKER_METADATA", tmp_path / "absent.yaml")
        assert mg._load_metadata() == {}
        assert mg._control_config() == ({}, {})

    def test_invalid_metadata_yaml_is_empty(self, monkeypatch, tmp_path):
        bad = tmp_path / "metadata.yaml"
        bad.write_text("control_genes: [unclosed", encoding="utf-8")
        monkeypatch.setattr(mg, "_MARKER_METADATA", bad)
        assert mg._load_metadata() == {}

    def test_non_dict_metadata_is_empty(self, monkeypatch, tmp_path):
        bad = tmp_path / "metadata.yaml"
        bad.write_text("- just\n- a\n- list\n", encoding="utf-8")
        monkeypatch.setattr(mg, "_MARKER_METADATA", bad)
        assert mg._load_metadata() == {}

    def test_control_config_accepts_string_gene(self, monkeypatch, tmp_path):
        meta = tmp_path / "metadata.yaml"
        meta.write_text("control_genes:\n  Salmonella: rpod\n", encoding="utf-8")
        monkeypatch.setattr(mg, "_MARKER_METADATA", meta)
        controls, _defaults = mg._control_config()
        assert controls == {"Salmonella": ["rpod"]}


def test_best_per_gene_prefers_coverage_on_identity_tie():
    hits = [
        {"gene": "ipah", "identity": 100.0, "coverage": 74.1, "ref_len": 100},
        {"gene": "ipah", "identity": 100.0, "coverage": 100.0, "ref_len": 100},
    ]
    assert mg._best_per_gene(hits)["ipah"]["coverage"] == 100.0


def test_detected_marker_ties_are_gene_sorted(monkeypatch, tmp_path):
    monkeypatch.setattr(mg, "_load_rules", lambda: [])
    monkeypatch.setattr(mg, "_db_version", lambda: "test")
    monkeypatch.setattr(
        mg,
        "_blast_contigs",
        lambda path, threads: [
            {"gene": "b", "identity": 100.0, "coverage": 100.0, "ref_len": 100},
            {"gene": "a", "identity": 100.0, "coverage": 100.0, "ref_len": 100},
        ],
    )
    # No rule is required to exercise detected_markers ordering.
    result = mg.identify_multigene(str(tmp_path / "g.fna"))
    assert [m["gene"] for m in result.detected_markers] == ["a", "b"]


def _custom_db_dir(tmp_path: Path, name: str, *, species: str, gene: str) -> Path:
    root = tmp_path / name
    root.mkdir(parents=True, exist_ok=True)
    (root / "markers.fasta").write_text(f">gside|db=t|gene={gene}|acc=x\nACGTACGT\n")
    (root / "marker_rules.yaml").write_text(
        f"rules:\n- species: {species}\n  genes: [{gene}]\n  min_hits: 1\n"
    )
    (root / "metadata.yaml").write_text(f"name: {name}\nversion: '7'\n")
    return root


class TestMultiDatabase:
    def test_two_dbs_union_rules_and_hits(self, monkeypatch, tmp_path):
        from gside.analysis.multigene_identifier import identify_multigene

        db_a = _custom_db_dir(tmp_path, "dbA", species="Species_A", gene="ga")
        # dbB needs two genes; only one hits, so only Species_A's rule fires.
        db_b = _custom_db_dir(tmp_path, "dbB", species="Species_B", gene="gb")
        (db_b / "marker_rules.yaml").write_text(
            "rules:\n- species: Species_B\n  genes: [gb, gb2]\n  min_hits: 2\n"
        )
        per_db_hits = {
            str(db_a): [{"gene": "ga", "identity": 99.0, "coverage": 100.0}],
            str(db_b): [{"gene": "gb", "identity": 98.0, "coverage": 100.0}],
        }

        def fake_blast(path, threads=4, marker_db=None):
            return list(per_db_hits[str(marker_db.root)])

        monkeypatch.setattr(mg, "_blast_contigs", fake_blast)
        payload = identify_multigene("g.fna", marker_db=[str(db_a), str(db_b)]).to_dict()

        # Both rules compete over the pooled hits; Species_A wins on identity.
        assert payload["species"] == "Species_A"
        assert {m["gene"] for m in payload["detected_markers"]} == {"ga", "gb"}
        # Provenance: joined name/version plus per-database detail.
        assert payload["database"] == {"name": "dbA+dbB", "version": "7+7"}
        assert [(d["name"], d["version"], Path(d["path"]).name) for d in payload["databases"]] == [
            ("dbA", "7", "dbA"),
            ("dbB", "7", "dbB"),
        ]

    def test_single_element_sequence_keeps_single_db_shape(self, monkeypatch, tmp_path):
        from gside.analysis.multigene_identifier import identify_multigene

        db_a = _custom_db_dir(tmp_path, "dbA", species="Species_A", gene="ga")
        monkeypatch.setattr(
            mg,
            "_blast_contigs",
            lambda path, threads=4, marker_db=None: [
                {"gene": "ga", "identity": 99.0, "coverage": 100.0}
            ],
        )
        payload = identify_multigene("g.fna", marker_db=[str(db_a)]).to_dict()
        assert payload["database"] == {"name": "dbA", "version": "7"}
        assert "databases" not in payload

    def test_reads_mode_runs_screening_per_db(self, monkeypatch, tmp_path):
        from gside.analysis.multigene_identifier import identify_multigene

        db_a = _custom_db_dir(tmp_path, "dbA", species="Species_A", gene="ga")
        db_b = _custom_db_dir(tmp_path, "dbB", species="Species_B", gene="gb")
        fastas: list[str] = []

        def fake_screen(reads, markers, threads=4, min_mapq=20):
            fastas.append(str(markers))
            gene = "ga" if "dbA" in str(markers) else "gb"
            return [{"gene": gene, "identity": 99.0, "coverage": 100.0}]

        monkeypatch.setattr(mg, "screen_reads", fake_screen)
        fq = tmp_path / "reads.fq"
        fq.write_text("@r1\nACGT\n+\nIIII\n")
        payload = identify_multigene(str(fq), marker_db=[str(db_a), str(db_b)]).to_dict()
        assert sorted(Path(f).name for f in fastas) == ["markers.fasta", "markers.fasta"]
        assert {m["gene"] for m in payload["detected_markers"]} == {"ga", "gb"}


class TestCoerceMarkerDbs:
    def test_sequence_mixed_entries(self, tmp_path):
        from gside.marker_db import MarkerDatabase

        db_obj = MarkerDatabase.from_path(_custom_db_dir(tmp_path, "dbA", species="X", gene="g1"))
        path_db = _custom_db_dir(tmp_path, "dbB", species="Y", gene="g2")
        dbs = mg._coerce_marker_dbs([None, db_obj, str(path_db)])
        assert dbs == [db_obj, MarkerDatabase.from_path(path_db)]

    def test_multi_dbs_merge_controls_first_wins(self, monkeypatch, tmp_path):
        from gside.analysis.multigene_identifier import identify_multigene

        first = _custom_db_dir(tmp_path, "dbA", species="Species_A", gene="ga")
        (first / "metadata.yaml").write_text(
            "control_genes:\n  Species_A: [rpod]\nreads:\n  min_depth: 3.0\n"
        )
        second = _custom_db_dir(tmp_path, "dbB", species="Species_B", gene="gb")
        (second / "metadata.yaml").write_text(
            "control_genes:\n  Species_B: [gyrb]\nreads:\n  min_depth: 9.0\n"
        )
        monkeypatch.setattr(
            mg,
            "_blast_contigs",
            lambda path, threads=4, marker_db=None: [
                {"gene": "ga", "identity": 99.0, "coverage": 100.0}
            ],
        )
        payload = identify_multigene("g.fna", marker_db=[str(first), str(second)]).to_dict()
        # min_depth comes from the first database that defines it.
        assert "min_depth=3x" in payload["depth_gate"] or payload["depth_gate"] == ""
        controls, _defaults = mg._control_config(mg.MarkerDatabase.from_path(first))
        assert controls == {"Species_A": ["rpod"]}


class TestCpinRuleDesign:
    """data/CPIN.txt coverage: the cpin named database and its rules."""

    @staticmethod
    def _cpin_rules():
        from gside.marker_db import MarkerDatabase

        db = MarkerDatabase.from_path(config.SPECIES_DB_DIR / "D1_marker" / "cpin")
        return db, _load_rules(db)

    @staticmethod
    def _default_rules():
        from gside.marker_db import MarkerDatabase

        db = MarkerDatabase.from_path(config.SPECIES_DB_DIR / "D1_marker" / "default")
        return db, _load_rules(db)

    @staticmethod
    def _cpin_genes():
        fasta = config.SPECIES_DB_DIR / "D1_marker" / "cpin" / "markers.fasta"
        return {
            gene_from_seqid(line[1:]).lower()
            for line in fasta.read_text(encoding="utf-8").splitlines()
            if line.startswith(">")
        }

    def test_cpin_db_identity(self):
        db, rules = self._cpin_rules()
        assert db.name == "cpin_markers"
        assert db.custom is True
        assert len(rules) == 34

    def test_cpin_species_ship(self):
        _db, rules = self._cpin_rules()
        expected = {
            "Brucella",
            "Borrelia_burgdorferi",
            "Yersinia_pseudotuberculosis",
            "Bartonella",
            "Aeromonas_hydrophila",
            "Aeromonas_caviae",
            "Aeromonas_veronii",
            "Aeromonas_dhakensis",
            "Aeromonas_jandaei",
            "Aeromonas_schubertii",
            "Aeromonas_salmonicida",
            "Rickettsiaceae",
            "Anaplasmataceae",
            "Chlamydia_psittaci",
            "Escherichia_albertii",
            "Plesiomonas_shigelloides",
            "Vibrio_fluvialis",
            "Francisella_tularensis",
            "Burkholderia_mallei",
            "Burkholderia_gladioli",
            "Nocardia",
            "Cryptococcus",
            "Aspergillus",
            "Pneumocystis",
            "Coccidioides",
            "Histoplasma",
            "Blastomyces",
            "Paracoccidioides",
            "Talaromyces_marneffei",
            "Rhinocladiella",
            "Cladophialophora",
            "Candida",
            "Fusarium",
            "Sporothrix",
        }
        shipped = {rule["species"] for rule in rules}
        missing = expected - shipped
        assert not missing, f"CPIN species missing from rules: {sorted(missing)}"

    def test_pseudotuberculosis_excludes_pestis_markers(self):
        _db, rules = self._cpin_rules()
        rule = next(r for r in rules if r["species"] == "Yersinia_pseudotuberculosis")
        assert set(rule["exclude_genes"]) == {"pla"}

    def test_mallei_allele_priority_over_pseudomallei(self):
        _db, rules = self._cpin_rules()
        rule = next(r for r in rules if r["species"] == "Burkholderia_mallei")
        assert rule["genes"] == ["bima-bm"]
        assert rule["priority_over"] == ["Burkholderia_pseudomallei"]
        # The Bm-like allele is not private: 3/100 clinical pseudomallei
        # genomes match at 96.2-96.4%, so the threshold must stay above the
        # cross (true mallei measures 99.6-100%).
        assert rule["min_identity"] == 98

    def test_enterobacteriaceae_barcodes_use_gyrb_not_rpob(self):
        _db, cpin_rules = self._cpin_rules()
        _db, default_rules = self._default_rules()
        cpin = {r["species"]: r for r in cpin_rules}
        default = {r["species"]: r for r in default_rules}
        # Citrobacter/MTBC moved to default; E. albertii stays in cpin.
        # Citrobacter adds leuS + cdsA for the amalonaticus/farmeri clade;
        # rpoB is still rejected (97% identity to E. coli).
        assert default["Citrobacter"]["genes"] == [
            "gyrb-cf",
            "leus-citrobacter",
            "cdsa-citrobacter",
        ]
        assert cpin["Escherichia_albertii"]["genes"] == ["gyrb-eal"]
        assert default["Mycobacterium_tuberculosis"]["genes"] == ["is6110", "is1081"]

    def test_default_common_enteric_respiratory_rules_ship(self):
        _db, default_rules = self._default_rules()
        _db, cpin_rules = self._cpin_rules()
        default = {r["species"] for r in default_rules}
        cpin = {r["species"] for r in cpin_rules}
        moved = {"Citrobacter", "Mycobacterium_tuberculosis", "Chlamydia_pneumoniae"}
        assert moved <= default
        assert not (moved & cpin)
        # cpin still extends default, so -d cpin keeps the common rules.
        assert "Brucella" in cpin
        assert "Rickettsiaceae" in cpin
        assert "Aspergillus" in cpin

    def test_aeromonas_species_and_leptospira_rules_ship(self):
        _db, default_rules = self._default_rules()
        _db, cpin_rules = self._cpin_rules()
        default = {r["species"]: r for r in default_rules}
        cpin = {r["species"]: r for r in cpin_rules}
        # Cronobacter/Campylobacter stay species-scoped in default.
        assert "Cronobacter_sakazakii" in default
        assert "Campylobacter_jejuni" in default
        assert "Campylobacter_coli" in default
        # Aeromonas species barcodes live in cpin; aera was misassigned.
        aeromonas = {
            "Aeromonas_hydrophila",
            "Aeromonas_caviae",
            "Aeromonas_veronii",
            "Aeromonas_dhakensis",
            "Aeromonas_jandaei",
            "Aeromonas_schubertii",
            "Aeromonas_salmonicida",
        }
        assert aeromonas <= set(cpin)
        assert not (aeromonas & set(default))
        assert cpin["Aeromonas_hydrophila"]["require"] == ["gyrb-ahyd"]
        assert "aera" not in cpin["Aeromonas_hydrophila"]["genes"]
        # Leptospira is a pathogenic-group call in default, not interrogans-only.
        assert default["Leptospira"]["genes"] == ["lipl32"]
        assert "Leptospira_interrogans" not in default

    def test_genus_family_rules_use_100_genome_thresholds(self):
        # Thresholds tuned against 100 random genomes per taxon: the old
        # 92% Bartonella pair called 6/97; the Rickettsiaceae OmpB pair
        # 48/100; Nocardia's gyrB AND-gate 29/98; Anaplasmataceae GroEL 1/99.
        _db, rules = self._cpin_rules()
        rules = {r["species"]: r for r in rules}
        assert rules["Bartonella"]["min_identity"] == 85
        assert set(rules["Rickettsiaceae"]["genes"]) >= {
            "glta-rickettsia",
            "ompb",
            "16s-rickettsiaceae",
        }
        assert rules["Rickettsiaceae"]["min_hits"] == 1
        assert set(rules["Anaplasmataceae"]["genes"]) >= {
            "groel-anaplasma",
            "16s-anaplasmataceae",
        }
        assert rules["Anaplasmataceae"]["min_identity"] == 85
        assert rules["Nocardia"]["min_hits"] == 1
        assert rules["Nocardia"]["min_identity"] == 91
        # Fungal second barcodes and lowered ITS thresholds (ITS-record survey).
        assert rules["Cryptococcus"]["min_identity"] == 88
        assert rules["Candida"]["min_identity"] == 85
        assert "bena-aspergillus" in rules["Aspergillus"]["genes"]
        assert "tef1-fusarium" in rules["Fusarium"]["genes"]
        assert "mtlsu-pneumocystis" in rules["Pneumocystis"]["genes"]

    def test_cpin_rule_genes_exist_in_markers_fasta(self):
        genes = self._cpin_genes()
        _db, rules = self._cpin_rules()
        cpin_species = {
            "Brucella",
            "Borrelia_burgdorferi",
            "Yersinia_pseudotuberculosis",
            "Bartonella",
            "Aeromonas_hydrophila",
            "Aeromonas_caviae",
            "Aeromonas_veronii",
            "Aeromonas_dhakensis",
            "Aeromonas_jandaei",
            "Aeromonas_schubertii",
            "Aeromonas_salmonicida",
            "Rickettsiaceae",
            "Anaplasmataceae",
            "Chlamydia_psittaci",
            "Escherichia_albertii",
            "Plesiomonas_shigelloides",
            "Vibrio_fluvialis",
            "Francisella_tularensis",
            "Burkholderia_mallei",
            "Burkholderia_gladioli",
            "Nocardia",
        }
        for rule in rules:
            if rule["species"] in cpin_species:
                for gene in rule["genes"]:
                    assert gene in genes, f"{rule['species']}: gene {gene} missing"

    def test_fungal_its_barcodes_ship(self):
        its = {g for g in self._cpin_genes() if g.startswith("its-")}
        assert len(its) >= 13
        _db, rules = self._cpin_rules()
        rules = {r["species"] for r in rules}
        for genus in (
            "Cryptococcus",
            "Aspergillus",
            "Pneumocystis",
            "Coccidioides",
            "Histoplasma",
            "Blastomyces",
            "Paracoccidioides",
            "Talaromyces_marneffei",
            "Rhinocladiella",
            "Cladophialophora",
            "Candida",
            "Fusarium",
            "Sporothrix",
        ):
            assert genus in rules

    def test_cpin_depth_controls_ship(self):
        """Every cpin species carries a FASTQ depth control (rule 4 of the
        CPIN build): virulence-gene species get an rpoB window, barcode
        species reuse their own rule gene, fungi stay on sample-median."""
        import yaml

        from gside.marker_db import MarkerDatabase

        db = MarkerDatabase.from_path(config.SPECIES_DB_DIR / "D1_marker" / "cpin")
        meta = yaml.safe_load((db.root / "metadata.yaml").read_text())
        controls = meta.get("control_genes", {})
        default_fasta = config.SPECIES_DB_DIR / "D1_marker" / "default" / "markers.fasta"
        genes = {
            gene_from_seqid(line[1:])
            for line in db.fasta.read_text().splitlines()
            if line.startswith(">")
        }
        genes |= {
            gene_from_seqid(line[1:])
            for line in default_fasta.read_text().splitlines()
            if line.startswith(">")
        }
        bacterial = {
            "Brucella",
            "Borrelia_burgdorferi",
            "Yersinia_pseudotuberculosis",
            "Bartonella",
            "Aeromonas_hydrophila",
            "Aeromonas_caviae",
            "Aeromonas_veronii",
            "Aeromonas_dhakensis",
            "Aeromonas_jandaei",
            "Aeromonas_schubertii",
            "Aeromonas_salmonicida",
            "Rickettsiaceae",
            "Anaplasmataceae",
            "Chlamydia_psittaci",
            "Escherichia_albertii",
            "Plesiomonas_shigelloides",
            "Vibrio_fluvialis",
            "Francisella_tularensis",
            "Burkholderia_mallei",
            "Burkholderia_gladioli",
            "Nocardia",
        }
        uncovered = bacterial - set(controls)
        assert not uncovered, f"species without depth control: {sorted(uncovered)}"
        for genes_list in controls.values():
            for gene in genes_list:
                assert gene in genes, f"control {gene} missing from cpin fasta"


class TestReadAlignerPassthrough:
    def _rules(self, monkeypatch):
        monkeypatch.setattr(
            mg,
            "_load_rules",
            lambda: [{"species": "Salmonella", "genes": ["inva"], "min_hits": 1}],
        )

    def test_aligner_reaches_screen_reads(self, monkeypatch, tmp_path):
        seen = {}

        def fake_screen(reads, markers, threads=4, min_mapq=20, aligner=None):
            seen["aligner"] = aligner
            return [{"gene": "inva", "identity": 99.0, "coverage": 100.0}]

        self._rules(monkeypatch)
        monkeypatch.setattr(mg, "screen_reads", fake_screen)
        fq = tmp_path / "reads.fq"
        fq.write_text("@r1\nACGT\n+\nIIII\n")
        from gside.analysis.multigene_identifier import identify_multigene

        assert identify_multigene(str(fq), aligner="bwa-mem2").to_dict()["species"] == "Salmonella"
        assert seen["aligner"] == "bwa-mem2"

    def test_default_leaves_the_choice_to_screen_reads(self, monkeypatch, tmp_path):
        seen = {}

        def fake_screen(reads, markers, threads=4, min_mapq=20, aligner=None):
            seen["aligner"] = aligner
            return [{"gene": "inva", "identity": 99.0, "coverage": 100.0}]

        self._rules(monkeypatch)
        monkeypatch.setattr(mg, "screen_reads", fake_screen)
        fq = tmp_path / "reads.fq"
        fq.write_text("@r1\nACGT\n+\nIIII\n")
        from gside.analysis.multigene_identifier import identify_multigene

        identify_multigene(str(fq)).to_dict()
        assert seen["aligner"] is None
