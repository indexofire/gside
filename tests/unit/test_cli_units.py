"""Pure unit tests for cli.py (no binaries, no databases, milliseconds)."""

from __future__ import annotations

import json
import logging
from pathlib import Path

import pytest
from click.testing import CliRunner

from gside import __version__, cli
from gside.cli import (
    TABLE_COLUMNS,
    _identify_one,
    _method_cell,
    _render_table,
    _run_species,
    main,
    setup_logging,
)


def _payload(contigs="a.fna", species="Salmonella", conf="high", rule="inva (1/1 required)"):
    return {
        "contigs": contigs,
        "methods": {
            "marker": {"species": species, "confidence": conf, "matched_rule": rule},
        },
        "verdict": {"species": species, "confidence": conf, "basis": ["marker"]},
    }


def _method_payload(contigs="a.fna", method="sourmash", species="S", conf="high"):
    return {
        "contigs": contigs,
        "methods": {method: {"result": {"species": species, "confidence": conf}}},
        "verdict": {"species": species, "confidence": conf, "basis": [method]},
    }


def _missing_db_payload(contigs="q.fna", method="sourmash", tier=None, size="~3.9GB"):
    tier = method if tier is None else tier
    return {
        "contigs": contigs,
        "methods": {
            method: {
                "method": method,
                "error": f"{tier} database not found in /x (run: gside db setup -d {tier})",
                "missing_tier": tier,
                "suggested_command": f"gside db setup -d {tier}",
                "estimated_size": size,
            }
        },
        "verdict": {"species": "Unknown", "confidence": "low", "basis": [method]},
    }


class TestSetupLogging:
    def test_conflict_raises(self):
        with pytest.raises(ValueError, match="verbose and quiet"):
            setup_logging(verbose=True, quiet=True)

    def test_levels(self, monkeypatch):
        calls = {}
        monkeypatch.setattr(logging, "basicConfig", lambda **kw: calls.update(kw))
        setup_logging(verbose=True)
        assert calls["level"] == logging.DEBUG
        setup_logging(quiet=True)
        assert calls["level"] == logging.ERROR
        setup_logging()
        assert calls["level"] == logging.WARNING


class TestMethodCell:
    def test_missing_mode(self):
        assert _method_cell({}, "ani", "species") == ""

    def test_nested_result(self):
        methods = {"ani": {"result": {"species": "X", "confidence": "high"}}}
        assert _method_cell(methods, "ani", "species") == "X"

    def test_none_becomes_empty(self):
        assert _method_cell({"m": {"species": None}}, "m", "species") == ""


class TestRenderTable:
    def test_multi_row_and_sanitize(self):
        evil = _payload(contigs="a|b\nc.fna")
        rows = _render_table([self._payload_row(), evil], markdown=False).splitlines()
        assert rows[0].split("\t") == TABLE_COLUMNS
        assert len(rows) == 3
        assert "|" not in rows[2] and "\n" not in rows[2]

    def test_md_column_count(self):
        out = _render_table([self._payload_row()], markdown=True).splitlines()
        assert out[1].count("---") == len(TABLE_COLUMNS)

    def test_tab_and_cr_in_cells_do_not_add_columns(self):
        evil = _payload(contigs="a\tb\rc.fna")
        row = _render_table([evil], markdown=False).splitlines()[1].split("\t")
        assert len(row) == len(TABLE_COLUMNS)
        assert "\r" not in row[0]

    def test_empty_methods(self):
        payload = {"contigs": "x.fna", "methods": {}, "verdict": {}}
        row = _render_table([payload], markdown=False).splitlines()[1].split("\t")
        assert len(row) == len(TABLE_COLUMNS)
        assert row[1] == ""

    @staticmethod
    def _payload_row():
        return _payload()


class TestRunSpeciesBatch:
    def test_json_single_is_object(self, monkeypatch, capsys):
        def _identify_stub(c, m, d, threads=4, marker_db=None, db_selections=None):
            return _payload(c)

        monkeypatch.setattr(cli, "_identify_one", _identify_stub)
        assert _run_species(["a.fna"], "marker", None) == 0
        assert json.loads(capsys.readouterr().out)["contigs"] == "a.fna"

    def test_json_multi_is_array(self, monkeypatch, capsys):
        def _identify_stub(c, m, d, threads=4, marker_db=None, db_selections=None):
            return _payload(c)

        monkeypatch.setattr(cli, "_identify_one", _identify_stub)
        assert _run_species(["a.fna", "b.fna"], "marker", None) == 0
        docs = json.loads(capsys.readouterr().out)
        assert [d["contigs"] for d in docs] == ["a.fna", "b.fna"]

    def test_tsv_and_md(self, monkeypatch, capsys):
        def _identify_stub(c, m, d, threads=4, marker_db=None, db_selections=None):
            return _payload(c)

        monkeypatch.setattr(cli, "_identify_one", _identify_stub)
        assert _run_species(["a.fna"], "marker", None, "tsv") == 0
        assert capsys.readouterr().out.startswith("contigs\t")
        assert _run_species(["a.fna"], "marker", None, "md") == 0
        assert capsys.readouterr().out.startswith("| contigs |")

    def test_identify_one_missing_file_surfaces_error(self, tmp_path, capsys):
        missing = str(tmp_path / "nope.fna")
        assert _run_species([missing], "marker", None) == 0
        payload = json.loads(capsys.readouterr().out)
        assert "error" in payload["methods"]["marker"]
        assert payload["verdict"]["species"] == "Unknown"
        assert payload["verdict"]["confidence"] == "low"

    def test_identify_one_mash_missing_db_surfaces_error(self, tmp_path):
        payload = _identify_one("q.fna", "mash", db_dir=str(tmp_path))
        assert "gside db setup -d mash" in payload["methods"]["mash"]["error"]
        assert payload["verdict"]["species"] == "Unknown"
        assert payload["verdict"]["confidence"] == "low"


class TestMainGroup:
    def test_verbose_quiet_conflict(self):
        result = CliRunner().invoke(main, ["--verbose", "--quiet"])
        assert result.exit_code == 2
        assert "cannot be used together" in result.output

    def test_verbose_quiet_short_flags_conflict(self):
        result = CliRunner().invoke(main, ["-v", "-q"])
        assert result.exit_code == 2
        assert "cannot be used together" in result.output

    def test_bare_help_exits_2(self):
        result = CliRunner().invoke(main, [])
        assert result.exit_code == 2
        assert "Usage" in result.output

    def test_verbose_only_no_subcommand_shows_help(self):
        result = CliRunner().invoke(main, ["-v"])
        assert result.exit_code == 0
        assert "Usage" in result.output


class TestMultigeneBranches:
    def test_near_threshold_note(self, monkeypatch):
        import gside.analysis.multigene_identifier as mg

        monkeypatch.setattr(
            mg,
            "_blast_contigs",
            lambda contigs, threads=4: [
                {"gene": "inva", "identity": 80.0, "coverage": 50.0},
            ],
        )
        r = mg.identify_multigene("dummy.fna").to_dict()
        assert r["species"] == "Unknown"
        assert any("Near-threshold" in n for n in r["notes"])

    def test_no_hits_no_notes(self, monkeypatch):
        import gside.analysis.multigene_identifier as mg

        monkeypatch.setattr(mg, "_blast_contigs", lambda contigs, threads=4: [])
        r = mg.identify_multigene("dummy.fna").to_dict()
        assert r["species"] == "Unknown"
        assert r["notes"] == []


class TestDbCommands:
    def _db(self, tmp_path, monkeypatch):
        import gside.db as dbmod

        monkeypatch.setattr(dbmod, "SPECIES_DB_DIR", tmp_path / "db")
        return dbmod

    def test_status(self, tmp_path, monkeypatch, capsys):
        from click.testing import CliRunner

        self._db(tmp_path, monkeypatch)
        result = CliRunner().invoke(main, ["db", "status"])
        assert result.exit_code == 2
        assert "No such command" in result.output

    def test_list(self, tmp_path, monkeypatch, capsys):
        from click.testing import CliRunner

        self._db(tmp_path, monkeypatch)
        result = CliRunner().invoke(main, ["db", "list"])
        assert result.exit_code == 0
        assert "sourmash" in result.output

    def test_bare_db_shows_help(self):
        from click.testing import CliRunner

        result = CliRunner().invoke(main, ["db"])
        assert result.exit_code == 0
        assert "Usage:" in result.output
        assert "Commands:" in result.output
        assert "database status" not in result.output

        explicit = CliRunner().invoke(main, ["db", "-h"])
        assert explicit.exit_code == 0
        assert explicit.output == result.output

    def test_setup_ok_and_error(self, tmp_path, monkeypatch):
        from click.testing import CliRunner

        import gside.db as dbmod

        self._db(tmp_path, monkeypatch)
        # 当前布局：<root>/D2_ani/default/panel.sketch/（旧版无 default/ 层级，
        # 会让就绪探测失败并走进真实网络下载路径——测试必须无网络）
        (tmp_path / "db" / "D2_ani" / "default" / "panel.sketch").mkdir(parents=True)
        (tmp_path / "db" / "D2_ani" / "default" / "panel.sketch" / "sketches.db").write_bytes(b"x")
        assert CliRunner().invoke(main, ["db", "setup", "-d", "ani"]).exit_code == 0
        monkeypatch.setattr(
            dbmod, "db_setup", lambda tier, source="", index_format="zip": {"x": "ERROR: boom"}
        )
        assert CliRunner().invoke(main, ["db", "setup", "-d", "ani"]).exit_code == 1


class TestIdentifyModes:
    def test_all_branches(self, monkeypatch):
        import gside.analysis.ani_identifier as ani
        import gside.analysis.gtdbtk_identifier as gmod
        import gside.analysis.multigene_identifier as mg
        import gside.analysis.sourmash_identifier as smod
        import gside.cli as climod

        monkeypatch.setattr(mg, "identify_multigene", lambda c, threads=4: _FakeResult("M", "high"))
        monkeypatch.setattr(
            ani,
            "identify_by_ani",
            lambda c, mode, db_dir=None, threads=4, dbs=None: _FakeResult("A", "high"),
        )
        monkeypatch.setattr(
            smod, "identify_by_sourmash", lambda c, db_dir=None: _FakeResult("S", "high")
        )
        monkeypatch.setattr(
            gmod,
            "identify_by_gtdbtk",
            lambda c, threads=4, db_dir=None, dbs=None: _FakeResult("G", "high"),
        )
        payload = climod._identify_one("x.fna", "all", None)
        assert set(payload["methods"]) == {"marker", "ani", "mash", "sourmash", "gtdbtk"}
        assert payload["verdict"]["basis"] == ["gtdbtk"]

    def test_branch_error_entry(self, monkeypatch):
        import gside.analysis.multigene_identifier as mg
        import gside.cli as climod

        def boom(c, threads=4):
            raise OSError("blast exploded")

        monkeypatch.setattr(mg, "identify_multigene", boom)
        payload = climod._identify_one("x.fna", "marker", None)
        assert payload["methods"]["marker"]["error"] == "blast exploded"
        assert payload["verdict"]["species"] == "Unknown"


class _FakeResult:
    def __init__(self, species, confidence):
        self._d = {"species": species, "confidence": confidence}

    def to_dict(self):
        return dict(self._d)


class TestCommandsEndToEnd:
    def test_species_command(self, monkeypatch):
        from click.testing import CliRunner

        import gside.cli as climod

        monkeypatch.setattr(climod, "_run_species", lambda *a, **k: 0)
        assert CliRunner().invoke(main, ["scan", "x.fna"]).exit_code == 0

    def test_validate_command(self, monkeypatch, tmp_path):
        from click.testing import CliRunner

        import gside.analysis.taxonomic_validator as tv

        seen: dict[str, object] = {}

        def fake(contigs, output_dir, threads=4):
            seen.update(contigs=contigs, output_dir=output_dir, threads=threads)
            return tv.ValidateResult(status="ok", quality={"verdict": "PASS"})

        monkeypatch.setattr(tv, "validate_genome", fake)
        source = tmp_path / "x.fna"
        source.write_text(">c\nACGT\n")
        result = CliRunner().invoke(
            main, ["validate", str(source), "-o", str(tmp_path / "tax"), "-t", "8"]
        )
        assert result.exit_code == 0, result.output
        assert seen["threads"] == 8
        assert str(seen["output_dir"]).endswith("tax")
        assert '"verdict": "PASS"' in result.output


class TestSpeciesShortFlags:
    def test_short_flags_parse_like_long(self, monkeypatch):
        seen = []
        monkeypatch.setattr(cli, "_run_species", lambda *a, **k: seen.append(a) or 0)
        short = CliRunner().invoke(
            main, ["scan", "-m", "marker", "-f", "tsv", "-D", "/db", "x.fna"]
        )
        long = CliRunner().invoke(
            main,
            ["scan", "--mode", "marker", "--format", "tsv", "--db-dir", "/db", "x.fna"],
        )
        assert short.exit_code == 0
        assert long.exit_code == 0
        assert seen[0] == seen[1]


class TestSpeciesOutputOption:
    def test_output_writes_file_stdout_clean_stderr_notice(self, monkeypatch, tmp_path):
        def _identify_stub(c, m, d, threads=4, marker_db=None, db_selections=None):
            return _payload(c)

        monkeypatch.setattr(cli, "_identify_one", _identify_stub)
        out = tmp_path / "out.json"
        result = CliRunner().invoke(main, ["scan", "--output", str(out), "a.fna"])
        assert result.exit_code == 0
        assert json.loads(out.read_text())["contigs"] == "a.fna"
        assert result.stdout == ""
        assert f"Results written to {out}" in result.stderr

    def test_output_short_flag_multi_file_array(self, monkeypatch, tmp_path):
        def _identify_stub(c, m, d, threads=4, marker_db=None, db_selections=None):
            return _payload(c)

        monkeypatch.setattr(cli, "_identify_one", _identify_stub)
        out = tmp_path / "o.json"
        result = CliRunner().invoke(main, ["scan", "-o", str(out), "a.fna", "b.fna"])
        assert result.exit_code == 0
        assert [d["contigs"] for d in json.loads(out.read_text())] == ["a.fna", "b.fna"]
        assert "Results written to" in result.stderr

    def test_output_tsv_payload(self, monkeypatch, tmp_path):
        def _identify_stub(c, m, d, threads=4, marker_db=None, db_selections=None):
            return _payload(c)

        monkeypatch.setattr(cli, "_identify_one", _identify_stub)
        out = tmp_path / "o.tsv"
        result = CliRunner().invoke(main, ["scan", "-f", "tsv", "-o", str(out), "a.fna"])
        assert result.exit_code == 0
        assert out.read_text().startswith("contigs\t")
        assert result.stdout == ""


class TestDbOutputFormats:
    def _root(self, tmp_path, monkeypatch):
        import gside.db as dbmod

        root = tmp_path / "db"
        root.mkdir()
        marker = root / "D1_marker" / "default"
        marker.mkdir(parents=True)
        (marker / "markers.fasta").write_text(">gside|db=test|gene=g1|acc=t|func=primary")
        (marker / "marker_rules.yaml").write_text("rules:\n- species: X\n  genes: [g1]\n")
        named = root / "D1_marker" / "food"
        named.mkdir(parents=True)
        (named / "markers.fasta").write_text(">gside|db=test|gene=g2|acc=t|func=primary")
        (named / "marker_rules.yaml").write_text("rules:\n- species: Y\n  genes: [g2]\n")
        monkeypatch.setattr(dbmod, "SPECIES_DB_DIR", root)
        monkeypatch.setattr(dbmod, "BUNDLED_DB_ROOT", tmp_path / "no-bundle")
        return root

    def test_list_tsv_machine_readable(self, tmp_path, monkeypatch):
        self._root(tmp_path, monkeypatch)
        result = CliRunner().invoke(main, ["db", "list", "--format", "tsv"])
        assert result.exit_code == 0
        lines = result.output.splitlines()
        assert lines[0] == "MODE\tDATABASE\tREADY\tINPUTS\tPATH"
        assert "marker\tdefault\tready\tFASTA/FASTQ" in result.output
        assert "marker\tfood\tready\tFASTA/FASTQ" in result.output
        assert "ani\tdefault\tmissing\tFASTA" in result.output
        assert "✅" not in result.output

    def test_list_tsv_short_flag(self, tmp_path, monkeypatch):
        self._root(tmp_path, monkeypatch)
        result = CliRunner().invoke(main, ["db", "list", "-f", "tsv"])
        assert result.exit_code == 0
        assert result.output.splitlines()[0] == "MODE\tDATABASE\tREADY\tINPUTS\tPATH"

    def test_list_json_roundtrip(self, tmp_path, monkeypatch):
        self._root(tmp_path, monkeypatch)
        result = CliRunner().invoke(main, ["db", "list", "--format", "json"])
        assert result.exit_code == 0
        payload = json.loads(result.output)
        assert set(payload) == {"modes", "layers"}
        assert [d["name"] for d in payload["modes"]["marker"]] == ["default", "food"]
        assert payload["modes"]["marker"][0]["ready"] is True
        assert payload["modes"]["ani"][0]["ready"] is False
        assert payload["layers"]["ani"]["items"] == ["D2_ani"]

    def test_list_table_default_has_borders_and_hint(self, tmp_path, monkeypatch):
        self._root(tmp_path, monkeypatch)
        result = CliRunner().invoke(main, ["db", "list"])
        assert result.exit_code == 0
        assert "gside databases" in result.output
        assert "│ MODE" in result.output
        assert "┌" in result.output and "└" in result.output
        assert "ready" in result.output and "missing" in result.output
        assert "gside db setup -d <layer>" in result.output

    def test_list_tsv(self, tmp_path, monkeypatch):
        self._root(tmp_path, monkeypatch)
        result = CliRunner().invoke(main, ["db", "list", "--format", "tsv"])
        assert result.exit_code == 0
        assert result.output.splitlines()[0] == "MODE\tDATABASE\tREADY\tINPUTS\tPATH"
        assert any(line.startswith("sourmash\tdefault\t") for line in result.output.splitlines())

    def test_list_json_carries_tiers(self, tmp_path, monkeypatch):
        self._root(tmp_path, monkeypatch)
        result = CliRunner().invoke(main, ["db", "list", "-f", "json"])
        assert result.exit_code == 0
        payload = json.loads(result.output)
        assert payload["layers"]["marker"]["items"] == ["D1_marker"]
        assert payload["layers"]["marker"]["inputs"] == "FASTA/FASTQ"
        assert payload["modes"]["marker"][1]["name"] == "food"


class TestDbSetupShortFlags:
    def test_short_tier_and_source(self, tmp_path, monkeypatch):
        import gside.db as dbmod

        seen = {}
        monkeypatch.setattr(dbmod, "SPECIES_DB_DIR", tmp_path / "db")
        monkeypatch.setattr(
            dbmod,
            "db_setup",
            lambda tier, source="", index_format="zip": seen.update(tier=tier, source=source) or {},
        )
        result = CliRunner().invoke(main, ["db", "setup", "-t", "mash", "-s", str(tmp_path)])
        assert result.exit_code == 2
        assert "No such option" in result.output

    def test_legacy_tier_option_is_gone(self, tmp_path, monkeypatch):
        import gside.db as dbmod

        called = []
        monkeypatch.setattr(dbmod, "SPECIES_DB_DIR", tmp_path / "db")
        monkeypatch.setattr(dbmod, "db_setup", lambda *a, **k: called.append(1) or {})
        result = CliRunner().invoke(main, ["db", "setup", "--tier", "ani"])
        assert result.exit_code == 2
        assert "No such option" in result.output
        assert called == []

    def test_db_option_and_source(self, tmp_path, monkeypatch):
        import gside.db as dbmod

        seen = {}
        monkeypatch.setattr(dbmod, "SPECIES_DB_DIR", tmp_path / "db")
        monkeypatch.setattr(
            dbmod,
            "db_setup",
            lambda tier, source="", index_format="zip": seen.update(tier=tier, source=source) or {},
        )
        result = CliRunner().invoke(main, ["db", "setup", "-d", "mash", "-s", str(tmp_path)])
        assert result.exit_code == 0
        assert seen == {"tier": "mash", "source": str(tmp_path)}


class TestHelpSurface:
    def test_main_help_lists_global_flags(self):
        result = CliRunner().invoke(main, ["--help"])
        assert result.exit_code == 0
        for token in ("-v, --verbose", "-q, --quiet", "-V, --version"):
            assert token in result.output

    def test_species_help_lists_short_flags(self):
        result = CliRunner().invoke(main, ["scan", "-h"])
        assert result.exit_code == 0
        for token in ("-m, --mode", "-f, --format", "-D, --db-dir", "-o, --output"):
            assert token in result.output

    def test_db_list_help_show_format(self):
        result = CliRunner().invoke(main, ["db", "list", "-h"])
        assert result.exit_code == 0
        assert "-f, --format" in result.output
        assert "[default: table]" in result.output

    def test_db_setup_help_lists_short_flags(self):
        result = CliRunner().invoke(main, ["db", "setup", "-h"])
        assert result.exit_code == 0
        assert "-d, --db" in result.output
        assert "-s, --source" in result.output
        assert "--tier" not in result.output

    def test_validate_inherits_h(self):
        result = CliRunner().invoke(main, ["validate", "-h"])
        assert result.exit_code == 0
        assert "-h, --help" in result.output


class TestRemainingBranches:
    def test_arbitrate_all_errors(self):
        from gside.cli import _arbitrate

        v = _arbitrate({"a": {"error": "x"}, "b": {"error": "y"}})
        assert v == {
            "species": "Unknown",
            "display_name": "Unknown",
            "strain": None,
            "confidence": "low",
            "basis": ["a", "b"],
            "supporting": [],
            "agreement": "0/0",
            "scope": "unknown",
            "alternatives": [],
            "ambiguity_reason": None,
        }

    def test_setup_with_source(self, tmp_path, monkeypatch):
        from click.testing import CliRunner

        import gside.db as dbmod
        from gside.cli import main

        monkeypatch.setattr(dbmod, "SPECIES_DB_DIR", tmp_path / "db")
        result = CliRunner().invoke(main, ["db", "setup", "-d", "ani", "--source", str(tmp_path)])
        assert result.exit_code in (0, 1)


class TestVersionJson:
    def test_version_is_a_root_flag_not_a_subcommand(self):
        result = CliRunner().invoke(main, ["version"])
        assert result.exit_code == 2

    def test_version_text_unchanged(self):
        result = CliRunner().invoke(main, ["-V"])
        assert result.exit_code == 0
        assert result.output.strip() == f"gside, version {__version__}"

    def test_version_json_flag(self):
        result = CliRunner().invoke(main, ["-V", "-J"])
        assert result.exit_code == 0
        assert json.loads(result.output) == {"tool": "gside", "version": __version__}


class TestDbSetupJsonFormat:
    def test_json_mode_stdout_purity(self, monkeypatch):
        import gside.db as dbmod

        def fake_setup(tier, source="", index_format="zip"):
            print("  downloading fake tier...")
            return {"D2_ani": "downloaded (fake)"}

        monkeypatch.setattr(dbmod, "db_setup", fake_setup)
        result = CliRunner().invoke(main, ["db", "setup", "-d", "ani", "-f", "json"])
        assert result.exit_code == 0
        assert json.loads(result.stdout) == {"D2_ani": "downloaded (fake)"}
        assert "downloading fake tier" in result.stderr
        assert "downloading fake tier" not in result.stdout

    def test_json_mode_error_still_exits_one(self, monkeypatch):
        import gside.db as dbmod

        monkeypatch.setattr(
            dbmod, "db_setup", lambda tier, source="", index_format="zip": {"D2_ani": "ERROR: boom"}
        )
        result = CliRunner().invoke(main, ["db", "setup", "-d", "ani", "-f", "json"])
        assert result.exit_code == 1
        assert json.loads(result.stdout) == {"D2_ani": "ERROR: boom"}


class TestStreamingOutput:
    def test_output_tsv_rows_appear_as_files_complete(self, monkeypatch, tmp_path):
        seen_during_run = {}

        def fake_identify(contigs, mode, db_dir, threads=4, marker_db=None, db_selections=None):
            if contigs == "b.fna":
                seen_during_run["mid"] = (tmp_path / "out.tsv").read_text()
            return _payload(contigs)

        monkeypatch.setattr(cli, "_identify_one", fake_identify)
        cli._run_species(["a.fna", "b.fna"], "marker", None, "tsv", str(tmp_path / "out.tsv"))
        assert "a.fna" in seen_during_run["mid"].splitlines()[-1]
        assert "\t".join(TABLE_COLUMNS) in seen_during_run["mid"]

    def test_output_md_rows_stream(self, monkeypatch, tmp_path):
        seen_during_run = {}

        def fake_identify(contigs, mode, db_dir, threads=4, marker_db=None, db_selections=None):
            if contigs == "b.fna":
                seen_during_run["mid"] = (tmp_path / "out.md").read_text()
            return _payload(contigs)

        monkeypatch.setattr(cli, "_identify_one", fake_identify)
        cli._run_species(["a.fna", "b.fna"], "marker", None, "md", str(tmp_path / "out.md"))
        assert "a.fna" in seen_during_run["mid"]
        assert "---" in seen_during_run["mid"]

    def test_stdout_rows_stream(self, monkeypatch, capsys):
        seen = {}

        def fake_identify(contigs, mode, db_dir, threads=4, marker_db=None, db_selections=None):
            if contigs == "b.fna":
                seen["mid"] = capsys.readouterr().out
            return _payload(contigs)

        monkeypatch.setattr(cli, "_identify_one", fake_identify)
        cli._run_species(["a.fna", "b.fna"], "marker", None, "tsv", None)
        assert "a.fna" in seen["mid"]
        assert "b.fna" not in seen["mid"]

    def test_output_json_streams_per_input(self, monkeypatch, tmp_path):
        seen_during_run = {}

        def fake_identify(contigs, mode, db_dir, threads=4, marker_db=None, db_selections=None):
            if contigs == "b.fna":
                seen_during_run["mid"] = (tmp_path / "out.json").read_text()
            return _payload(contigs)

        monkeypatch.setattr(cli, "_identify_one", fake_identify)
        cli._run_species(["a.fna", "b.fna"], "marker", None, "json", str(tmp_path / "out.json"))
        assert seen_during_run["mid"].lstrip().startswith("[")
        assert "a.fna" in seen_during_run["mid"]
        assert not seen_during_run["mid"].rstrip().endswith("]")
        report = json.loads((tmp_path / "out.json").read_text())
        assert [payload["contigs"] for payload in report] == ["a.fna", "b.fna"]

    def test_output_json_single_input_is_one_object(self, monkeypatch, tmp_path):
        def _identify_stub(c, m, d, threads=4, marker_db=None, db_selections=None):
            return _payload(c)

        monkeypatch.setattr(cli, "_identify_one", _identify_stub)
        cli._run_species(["a.fna"], "marker", None, "json", str(tmp_path / "out.json"))
        report = json.loads((tmp_path / "out.json").read_text())
        assert isinstance(report, dict)
        assert report["contigs"] == "a.fna"

    def test_midbatch_failure_persists_prefix(self, monkeypatch, tmp_path):
        def fake_identify(contigs, mode, db_dir, threads=4, marker_db=None, db_selections=None):
            if contigs == "b.fna":
                raise RuntimeError("boom mid-batch")
            return _payload(contigs)

        monkeypatch.setattr(cli, "_identify_one", fake_identify)
        with pytest.raises(RuntimeError):
            cli._run_species(["a.fna", "b.fna"], "marker", None, "tsv", str(tmp_path / "out.tsv"))
        persisted = (tmp_path / "out.tsv").read_text().splitlines()
        assert persisted[0].startswith("contigs")
        assert "a.fna" in persisted[1]
        assert len(persisted) == 2


class TestAutoBatchTuning:
    def test_single_sample_uses_eight_threads(self, monkeypatch):
        seen = {}
        monkeypatch.setattr(cli, "_run_species", lambda *a, **k: seen.update(args=a) or 0)
        result = CliRunner().invoke(main, ["scan", "x.fna", "-m", "marker"])
        assert result.exit_code == 0
        assert seen["args"][5:7] == (1, 8)

    def test_multi_file_uses_two_threads_and_auto_jobs(self, monkeypatch):
        seen = {}
        monkeypatch.setattr(cli.os, "cpu_count", lambda: 16)
        monkeypatch.setattr(cli, "_run_species", lambda *a, **k: seen.update(args=a) or 0)
        files = [f"{i}.fna" for i in range(10)]
        result = CliRunner().invoke(main, ["scan", *files, "-m", "marker"])
        assert result.exit_code == 0
        assert seen["args"][5:7] == (8, 2)

    def test_mash_batch_caps_jobs_at_four(self, monkeypatch):
        seen = {}
        monkeypatch.setattr(cli.os, "cpu_count", lambda: 16)
        monkeypatch.setattr(cli, "_run_species", lambda *a, **k: seen.update(args=a) or 0)
        files = [f"{i}.fna" for i in range(20)]
        result = CliRunner().invoke(main, ["scan", *files, "-m", "mash"])
        assert result.exit_code == 0
        assert seen["args"][5:7] == (4, 2)

    def test_gtdbtk_single_uses_four_threads(self, monkeypatch):
        seen = {}
        monkeypatch.setattr(cli, "_run_species", lambda *a, **k: seen.update(args=a) or 0)
        result = CliRunner().invoke(main, ["scan", "x.fna", "-m", "gtdbtk"])
        assert result.exit_code == 0
        assert seen["args"][5:7] == (1, 4)

    def test_gtdbtk_batch_is_memory_aware(self, monkeypatch):
        seen = {}
        monkeypatch.setattr(cli.os, "cpu_count", lambda: 16)
        monkeypatch.setattr(cli, "_available_memory_gb", lambda: 48.0)
        monkeypatch.setattr(cli, "_run_species", lambda *a, **k: seen.update(args=a) or 0)
        files = [f"{i}.fna" for i in range(10)]
        result = CliRunner().invoke(main, ["scan", *files, "-m", "gtdbtk"])
        assert result.exit_code == 0
        assert seen["args"][5:7] == (2, 4)

    def test_gtdbtk_batch_falls_back_to_one_job_without_meminfo(self, monkeypatch):
        seen = {}
        monkeypatch.setattr(cli.os, "cpu_count", lambda: 16)
        monkeypatch.setattr(cli, "_available_memory_gb", lambda: None)
        monkeypatch.setattr(cli, "_run_species", lambda *a, **k: seen.update(args=a) or 0)
        result = CliRunner().invoke(main, ["scan", "a.fna", "b.fna", "-m", "gtdbtk"])
        assert result.exit_code == 0
        assert seen["args"][5:7] == (1, 4)

    def test_gtdbtk_explicit_jobs_and_threads_win(self, monkeypatch):
        seen = {}
        monkeypatch.setattr(cli, "_run_species", lambda *a, **k: seen.update(args=a) or 0)
        result = CliRunner().invoke(
            main, ["scan", "a.fna", "b.fna", "-m", "gtdbtk", "-j", "1", "-t", "2"]
        )
        assert result.exit_code == 0
        assert seen["args"][5:7] == (1, 2)

    def test_explicit_jobs_and_threads_are_honoured(self, monkeypatch):
        seen = {}
        monkeypatch.setattr(cli, "_run_species", lambda *a, **k: seen.update(args=a) or 0)
        result = CliRunner().invoke(main, ["scan", "x.fna", "-m", "marker", "-j", "3", "-t", "5"])
        assert result.exit_code == 0
        assert seen["args"][5:7] == (3, 5)

    def test_auto_tune_outside_click_context(self):
        assert cli._auto_tune_scan(("x.fna",), "marker", 1, 4) == (1, 8)


class TestSpeciesParallelism:
    def test_jobs_and_threads_options_parse(self, monkeypatch):
        seen = {}

        def fake_run(*a, **k):
            seen.update(args=a, kwargs=k)
            return 0

        monkeypatch.setattr(cli, "_run_species", fake_run)
        result = CliRunner().invoke(main, ["scan", "-j", "3", "-t", "8", "x.fna"])
        assert result.exit_code == 0
        assert seen["args"][5:] == (3, 8, False, False)

    def test_parallel_run_preserves_input_order(self, monkeypatch, tmp_path):
        import time

        done = []

        def fake_identify(contigs, mode, db_dir, threads=4, marker_db=None, db_selections=None):
            if contigs == "a.fna":
                time.sleep(0.25)
            done.append(contigs)
            return _payload(contigs)

        monkeypatch.setattr(cli, "_identify_one", fake_identify)
        out = tmp_path / "o.tsv"
        cli._run_species(["a.fna", "b.fna", "c.fna"], "marker", None, "tsv", str(out), jobs=3)
        rows = out.read_text().splitlines()
        assert [r.split("\t")[0] for r in rows[1:]] == ["a.fna", "b.fna", "c.fna"]
        assert done[0] != "a.fna"

    def test_parallel_stream_holds_rows_until_input_turn(self, monkeypatch, tmp_path):
        import time

        seen = {}

        def fake_identify(contigs, mode, db_dir, threads=4, marker_db=None, db_selections=None):
            if contigs == "a.fna":
                time.sleep(0.25)
            if contigs == "c.fna":
                seen["mid"] = (tmp_path / "o.tsv").read_text()
            return _payload(contigs)

        monkeypatch.setattr(cli, "_identify_one", fake_identify)
        cli._run_species(
            ["a.fna", "b.fna", "c.fna"], "marker", None, "tsv", str(tmp_path / "o.tsv"), jobs=3
        )
        assert "a.fna" not in seen["mid"]
        assert "b.fna" not in seen["mid"]

    def test_threads_flow_to_identifiers(self, monkeypatch):
        cap = {}

        class _Stub:
            def to_dict(self):
                return {}

        import gside.analysis.ani_identifier as ani
        import gside.analysis.multigene_identifier as mg

        monkeypatch.setattr(
            mg, "identify_multigene", lambda c, threads=4: cap.setdefault("mg", threads) or _Stub()
        )
        monkeypatch.setattr(
            ani,
            "identify_by_ani",
            lambda c, mode, db_dir=None, threads=4, dbs=None: (
                cap.setdefault("ani", threads) or _Stub()
            ),
        )
        cli._identify_one("q.fna", "marker", None, threads=8)
        cli._identify_one("q.fna", "ani", None, threads=8)
        assert cap["mg"] == 8 and cap["ani"] == 8


class TestSpeciesProgress:
    def test_progress_bar_module_exists(self):
        from gside.progress import IdleBatch, make_progress, species_progress

        assert callable(make_progress)
        assert callable(species_progress)
        idle = IdleBatch()
        idle.describe("x")
        idle.advance()

    def test_multi_file_not_quiet_not_tty_yields_idle(self, monkeypatch, tmp_path):
        from gside.progress import STATUS_CONSOLE, species_progress

        monkeypatch.setattr(type(STATUS_CONSOLE), "is_terminal", property(lambda self: False))
        with species_progress(["a", "b"], quiet=False) as (bar, tid):
            assert tid is None
            assert bar.advance() is None

    def test_quiet_yields_idle(self, monkeypatch):
        from gside.progress import species_progress

        with species_progress(["a", "b"], quiet=True) as (bar, tid):
            assert tid is None
            assert bar.describe("x") is None

    def test_single_file_yields_idle(self, monkeypatch):
        from gside.progress import species_progress

        with species_progress(["a"], quiet=False) as (bar, tid):
            assert tid is None

    def test_multi_file_tty_yields_live(self, monkeypatch):
        from gside.progress import STATUS_CONSOLE, species_progress

        monkeypatch.setattr(type(STATUS_CONSOLE), "is_terminal", property(lambda self: True))
        with species_progress(["a", "b", "c"], quiet=False) as (bar, tid):
            assert tid is not None
            bar.advance()


class TestNoHeaderOption:
    def test_no_header_flag_parses(self, monkeypatch):
        seen = {}
        monkeypatch.setattr(cli, "_run_species", lambda *a, **k: seen.update(args=a) or 0)
        result = CliRunner().invoke(main, ["scan", "--no-header", "x.fna"])
        assert result.exit_code == 0
        assert seen["args"][7] is True

    def test_tsv_no_header_omits_header_row(self, monkeypatch, tmp_path):
        def _identify_stub(c, m, d, threads=4, marker_db=None, db_selections=None):
            return _payload(c)

        monkeypatch.setattr(cli, "_identify_one", _identify_stub)
        cli._run_species(["a.fna"], "marker", None, "tsv", None, no_header=True)
        # stdout was consumed by capsys in _run_species; verify via file
        cli._run_species(["a.fna"], "marker", None, "tsv", str(tmp_path / "o.tsv"), no_header=True)
        lines = (tmp_path / "o.tsv").read_text().strip().splitlines()
        assert not lines[0].startswith("contigs")
        assert "a.fna" in lines[0]

    def test_tsv_with_header_default(self, monkeypatch, tmp_path):
        def _identify_stub(c, m, d, threads=4, marker_db=None, db_selections=None):
            return _payload(c)

        monkeypatch.setattr(cli, "_identify_one", _identify_stub)
        cli._run_species(["a.fna"], "marker", None, "tsv", str(tmp_path / "o.tsv"))
        lines = (tmp_path / "o.tsv").read_text().strip().splitlines()
        assert lines[0].split("\t")[0] == "contigs"

    def test_md_no_header_still_has_header(self, monkeypatch, tmp_path):
        def _identify_stub(c, m, d, threads=4, marker_db=None, db_selections=None):
            return _payload(c)

        monkeypatch.setattr(cli, "_identify_one", _identify_stub)
        cli._run_species(["a.fna"], "marker", None, "md", str(tmp_path / "o.md"), no_header=True)
        lines = (tmp_path / "o.md").read_text().strip().splitlines()
        assert lines[0].startswith("| contigs")


class TestStructuredErrorFields:
    def test_sourmash_missing_db_gets_structured_fields(self, tmp_path):
        payload = _identify_one("q.fna", "sourmash", db_dir=str(tmp_path))
        method = payload["methods"]["sourmash"]
        assert method["missing_tier"] == "sourmash"
        assert method["suggested_command"] == "gside db setup -d sourmash"
        assert method["estimated_size"] == "~3.9GB"
        assert method["error"].startswith("sourmash GTDB database not found")

    def test_mash_missing_db_gets_structured_fields(self, tmp_path):
        payload = _identify_one("q.fna", "mash", db_dir=str(tmp_path))
        method = payload["methods"]["mash"]
        assert method["missing_tier"] == "mash"
        assert method["suggested_command"] == "gside db setup -d mash"
        assert method["estimated_size"] == "~179MB"

    def test_plain_error_has_no_structured_fields(self, monkeypatch):
        import gside.analysis.multigene_identifier as mg

        def boom(c, threads=4):
            raise OSError("blast exploded")

        monkeypatch.setattr(mg, "identify_multigene", boom)
        payload = cli._identify_one("x.fna", "marker", None)
        method = payload["methods"]["marker"]
        assert method["error"] == "blast exploded"
        assert "missing_tier" not in method
        assert "suggested_command" not in method
        assert "estimated_size" not in method

    def test_helper_extracts_known_tiers(self):
        from gside.cli import _structured_missing_db_fields as fields

        assert fields("ani db gone (run: gside db setup -d ani)") == {
            "suggested_command": "gside db setup -d ani",
            "missing_tier": "ani",
            "estimated_size": "~130MB sketch / ~1GB genomes",
        }
        assert fields("no setup hint here") == {}
        assert fields("(run: gside db setup -d )") == {}
        assert fields("missing (run: gside db setup -d gtdbtk --source /x)") == {
            "suggested_command": "gside db setup -d gtdbtk",
            "missing_tier": "gtdbtk",
            "estimated_size": "~98GB (external)",
            "help_url": "https://ecogenomics.github.io/GTDBTk/",
        }


class TestAutoSetup:
    def test_flag_parses_and_defaults_off(self, monkeypatch):
        seen = []
        monkeypatch.setattr(cli, "_run_species", lambda *a, **k: seen.append(a) or 0)
        assert CliRunner().invoke(main, ["scan", "--auto-setup", "x.fna"]).exit_code == 0
        assert CliRunner().invoke(main, ["scan", "x.fna"]).exit_code == 0
        assert seen[0][8] is True
        assert seen[1][8] is False

    def test_missing_tier_triggers_setup_and_retry(self, monkeypatch, capsys):
        calls, setups = [], []

        def fake_identify(contigs, mode, db_dir, threads=4, marker_db=None, db_selections=None):
            calls.append(mode)
            if len(calls) == 1:
                return _missing_db_payload(contigs)
            return _method_payload(contigs, species="Retried", conf="high")

        monkeypatch.setattr(cli, "_identify_one", fake_identify)
        monkeypatch.setattr(cli, "_setup_missing_tier", lambda tier: setups.append(tier))
        assert _run_species(["q.fna"], "sourmash", None, auto_setup=True) == 0
        payload = json.loads(capsys.readouterr().out)
        assert setups == ["sourmash"]
        assert calls == ["sourmash", "sourmash"]
        assert payload["methods"]["sourmash"]["result"]["species"] == "Retried"
        assert payload["verdict"]["species"] == "Retried"

    def test_disabled_leaves_error_untouched(self, monkeypatch, capsys):
        setups = []

        def _identify_stub(c, m, d, threads=4, marker_db=None, db_selections=None):
            return _missing_db_payload(c)

        monkeypatch.setattr(cli, "_identify_one", _identify_stub)
        monkeypatch.setattr(cli, "_setup_missing_tier", lambda tier: setups.append(tier))
        assert _run_species(["q.fna"], "sourmash", None) == 0
        payload = json.loads(capsys.readouterr().out)
        assert setups == []
        assert "missing_tier" in payload["methods"]["sourmash"]
        assert payload["verdict"]["species"] == "Unknown"

    def test_retries_only_once(self, monkeypatch, capsys):
        calls, setups = [], []

        def fake_identify(contigs, mode, db_dir, threads=4, marker_db=None, db_selections=None):
            calls.append(mode)
            return _missing_db_payload(contigs, method="mash", tier="mash", size="~179MB")

        monkeypatch.setattr(cli, "_identify_one", fake_identify)
        monkeypatch.setattr(cli, "_setup_missing_tier", lambda tier: setups.append(tier))
        assert _run_species(["q.fna"], "mash", None, auto_setup=True) == 0
        payload = json.loads(capsys.readouterr().out)
        assert calls == ["mash", "mash"]
        assert setups == ["mash"]
        assert payload["methods"]["mash"]["missing_tier"] == "mash"

    def test_no_missing_tier_no_setup(self, monkeypatch, capsys):
        setups = []

        def _identify_stub(c, m, d, threads=4, marker_db=None, db_selections=None):
            return _payload(c)

        monkeypatch.setattr(cli, "_identify_one", _identify_stub)
        monkeypatch.setattr(cli, "_setup_missing_tier", lambda tier: setups.append(tier))
        assert _run_species(["q.fna"], "marker", None, auto_setup=True) == 0
        json.loads(capsys.readouterr().out)
        assert setups == []

    def test_setup_failure_keeps_error_entry(self, monkeypatch, capsys):
        calls = []

        def fake_identify(contigs, mode, db_dir, threads=4, marker_db=None, db_selections=None):
            calls.append(mode)
            return _missing_db_payload(contigs)

        def boom(tier):
            raise RuntimeError("network down")

        monkeypatch.setattr(cli, "_identify_one", fake_identify)
        monkeypatch.setattr(cli, "_setup_missing_tier", boom)
        assert _run_species(["q.fna"], "sourmash", None, auto_setup=True) == 0
        payload = json.loads(capsys.readouterr().out)
        assert calls == ["sourmash"]
        assert "missing_tier" in payload["methods"]["sourmash"]
        assert payload["verdict"]["species"] == "Unknown"

    def test_setup_progress_goes_to_stderr_not_stdout(self, monkeypatch, capsys):
        import gside.db as dbmod

        calls = []

        def fake_identify(contigs, mode, db_dir, threads=4, marker_db=None, db_selections=None):
            calls.append(mode)
            if len(calls) == 1:
                return _missing_db_payload(contigs)
            return _method_payload(contigs)

        monkeypatch.setattr(cli, "_identify_one", fake_identify)
        monkeypatch.setattr(
            dbmod,
            "db_setup",
            lambda tier, source="", index_format="zip": (
                print(f"downloading {tier}...") or {"x": "ok"}
            ),
        )
        assert _run_species(["q.fna"], "sourmash", None, auto_setup=True) == 0
        captured = capsys.readouterr()
        assert "downloading sourmash" in captured.err
        assert "downloading sourmash" not in captured.out
        assert json.loads(captured.out)["methods"]["sourmash"]["result"]["species"] == "S"

    def test_all_mode_verdict_recomputed_after_retry(self, monkeypatch, capsys):
        setups = []

        def fake_identify(contigs, mode, db_dir, threads=4, marker_db=None, db_selections=None):
            if mode == "all":
                payload = _payload(contigs, species="M", conf="high")
                payload["methods"]["sourmash"] = _missing_db_payload(contigs)["methods"]["sourmash"]
                payload["verdict"] = {"species": "M", "confidence": "high", "basis": ["marker"]}
                return payload
            return _method_payload(contigs, species="S", conf="high")

        monkeypatch.setattr(cli, "_identify_one", fake_identify)
        monkeypatch.setattr(cli, "_setup_missing_tier", lambda tier: setups.append(tier))
        assert _run_species(["q.fna"], "all", None, auto_setup=True) == 0
        payload = json.loads(capsys.readouterr().out)
        assert setups == ["sourmash"]
        assert payload["methods"]["sourmash"]["result"]["species"] == "S"
        assert payload["verdict"]["basis"] == ["sourmash"]
        assert payload["verdict"]["species"] == "S"


class TestGtdbtkMode:
    def test_modes_list_order(self):
        from gside.cli import MODES

        assert MODES == ["marker", "ani", "mash", "sourmash", "gtdbtk", "all"]

    def test_cli_accepts_gtdbtk_mode(self, monkeypatch):
        seen = {}
        monkeypatch.setattr(cli, "_run_species", lambda *a, **k: seen.update(mode=a[1]) or 0)
        result = CliRunner().invoke(main, ["scan", "-m", "gtdbtk", "x.fna"])
        assert result.exit_code == 0
        assert seen["mode"] == "gtdbtk"

    def test_identify_one_dispatches_gtdbtk_with_threads(self, monkeypatch):
        import gside.analysis.gtdbtk_identifier as gmod

        got = {}
        monkeypatch.setattr(
            gmod,
            "identify_by_gtdbtk",
            lambda c, threads=4, db_dir=None, dbs=None: (
                got.update(threads=threads) or _FakeResult("G", "high")
            ),
        )
        payload = cli._identify_one("x.fna", "gtdbtk", None, threads=7)
        assert payload["methods"]["gtdbtk"]["species"] == "G"
        assert got["threads"] == 7

    def test_arbitrate_layer3_beats_ani_high(self):
        from gside.cli import _arbitrate

        verdict = _arbitrate(
            {
                "marker": {"species": "M", "confidence": "high"},
                "ani": {"result": {"species": "P", "confidence": "high"}},
                "gtdbtk": {"result": {"species": "G", "confidence": "medium"}},
            }
        )
        assert verdict["basis"] == ["gtdbtk"]
        assert verdict["species"] == "G"

    def test_help_lists_gtdbtk_choice_and_auto_setup(self):
        result = CliRunner().invoke(main, ["scan", "-h"])
        assert result.exit_code == 0
        assert "gtdbtk" in result.output
        assert "--auto-setup" in result.output
        assert "Install a missing database tier" in result.output


class TestCompositeIdentify:
    def test_runs_only_selected_methods(self, monkeypatch):
        import types

        import gside.analysis.multigene_identifier as mg
        import gside.analysis.sourmash_identifier as sm

        def fake_marker(contigs, threads=4):
            return types.SimpleNamespace(
                to_dict=lambda: {
                    "species": "Salmonella",
                    "confidence": "high",
                    "database": {},
                }
            )

        def fake_sourmash(contigs, db_dir=None, dbs=None):
            return types.SimpleNamespace(
                to_dict=lambda: {
                    "species": "Salmonella",
                    "confidence": "medium",
                    "database": {},
                }
            )

        monkeypatch.setattr(mg, "identify_multigene", fake_marker)
        monkeypatch.setattr(sm, "identify_by_sourmash", fake_sourmash)
        payload = _identify_one("g.fna", "marker+sourmash", None)
        assert set(payload["methods"]) == {"marker", "sourmash"}
        assert payload["verdict"]["species"] == "Salmonella"
        assert payload["verdict"]["agreement"] == "2/2"

    def test_deduplicated_modes_run_once(self, monkeypatch):
        import types

        import gside.analysis.multigene_identifier as mg

        calls: list[str] = []

        def fake_marker(contigs, threads=4):
            calls.append("marker")
            return types.SimpleNamespace(
                to_dict=lambda: {"species": "Salmonella", "confidence": "high", "database": {}}
            )

        monkeypatch.setattr(mg, "identify_multigene", fake_marker)
        payload = _identify_one("g.fna", "marker+marker", None)
        assert calls == ["marker"]
        assert list(payload["methods"]) == ["marker"]


class TestCompositeUnknownMode:
    def test_identify_one_rejects_unknown_mode(self):
        with pytest.raises(ValueError, match="unsupported isolate mode"):
            _identify_one("g.fna", "bogus", None)


class TestValidateContract:
    def test_help_lists_output_and_threads(self):
        result = CliRunner().invoke(main, ["validate", "-h"])
        assert result.exit_code == 0
        assert "-o, --output-dir" in result.output
        assert "-t, --threads" in result.output
        assert "--mode" not in result.output

    def test_output_dir_is_required(self, tmp_path):
        source = tmp_path / "g.fna"
        source.write_text(">c\nACGT\n")
        result = CliRunner().invoke(main, ["validate", str(source)])
        assert result.exit_code == 2
        assert "-o" in result.output and "Missing option" in result.output

    def test_mode_flag_is_gone(self, tmp_path):
        source = tmp_path / "g.fna"
        source.write_text(">c\nACGT\n")
        result = CliRunner().invoke(
            main, ["validate", str(source), "-m", "simple", "-o", str(tmp_path / "t")]
        )
        assert result.exit_code == 2
        assert "No such option" in result.output

    def test_output_dir_cannot_be_a_file(self, tmp_path):
        source = tmp_path / "g.fna"
        source.write_text(">c\nACGT\n")
        target = tmp_path / "notadir"
        target.write_text("x")
        result = CliRunner().invoke(main, ["validate", str(source), "-o", str(target)])
        assert result.exit_code == 2
        assert "is a file" in result.output

    def test_partial_status_exits_1(self, monkeypatch, tmp_path):
        import gside.analysis.taxonomic_validator as tv

        monkeypatch.setattr(
            tv,
            "validate_genome",
            lambda c, o, threads=4: tv.ValidateResult(status="partial", errors=["no gtdbtk"]),
        )
        source = tmp_path / "x.fna"
        source.write_text(">c\nACGT\n")
        result = CliRunner().invoke(main, ["validate", str(source), "-o", str(tmp_path / "tax")])
        assert result.exit_code == 1
        assert '"status": "partial"' in result.output


class TestCustomMarkerDb:
    def test_scan_forwards_marker_db_option(self, monkeypatch, tmp_path):
        import gside.cli as climod

        seen = {}

        def fake(*args, **kwargs):
            seen["args"] = args
            seen["kwargs"] = kwargs
            return 0

        monkeypatch.setattr(climod, "_run_species", fake)
        marker_dir = tmp_path / "db"
        marker_dir.mkdir()
        (marker_dir / "markers.fasta").write_text(">gside|db=test|gene=g1|acc=t|func=primary")
        (marker_dir / "marker_rules.yaml").write_text("rules:\n- species: X\n  genes: [g1]\n")
        result = CliRunner().invoke(main, ["scan", "sample.fna", "--marker-db", str(marker_dir)])
        assert result.exit_code == 0, result.output
        assert seen["kwargs"]["marker_db"] == str(tmp_path / "db")

    def test_db_dir_falls_back_to_D1_marker(self, monkeypatch, tmp_path):
        import types

        from gside.analysis import multigene_identifier as mg

        seen = {}

        def fake_marker(contigs, threads=4, marker_db=None):
            seen["marker_db"] = marker_db
            return types.SimpleNamespace(to_dict=lambda: {"species": "X"})

        monkeypatch.setattr(mg, "identify_multigene", fake_marker)
        (tmp_path / "D1_marker").mkdir()
        cli._identify_one("sample.fna", "marker", str(tmp_path))
        assert seen["marker_db"] == str(tmp_path / "D1_marker")

    def test_db_check_reports_errors(self, tmp_path):
        db = tmp_path / "bad-db"
        db.mkdir()
        (db / "markers.fasta").write_text(">bad\nACGT\n")
        (db / "marker_rules.yaml").write_text("rules: []\n")
        result = CliRunner().invoke(main, ["db", "check", str(db)])
        assert result.exit_code == 1
        assert "errors:" in result.output

    def test_db_check_json_valid(self, tmp_path):
        db = tmp_path / "db"
        db.mkdir()
        (db / "markers.fasta").write_text(">gside|db=test|gene=geneA|acc=t|func=primary")
        (db / "marker_rules.yaml").write_text(
            "rules:\n- species: X\n  genes: [geneA]\n  min_hits: 1\n"
        )
        result = CliRunner().invoke(main, ["db", "check", str(db), "-f", "json"])
        assert result.exit_code == 0, result.output
        payload = json.loads(result.output)
        assert payload["errors"] == []
        assert payload["schema"] == "gside.marker-db/1"

    def test_db_validate_name_is_gone(self, tmp_path):
        db = tmp_path / "db"
        db.mkdir()
        result = CliRunner().invoke(main, ["db", "validate", str(db)])
        assert result.exit_code == 2


class TestCoverageLeftovers:
    def test_gz_fastq_input_kind(self):
        from gside.cli import _input_kind

        assert _input_kind("r.fastq.gz") == "fastq"
        assert _input_kind("c.fna.gz") == "fasta"

    def test_group_pairs_both_mates(self):
        from gside.cli import _group_read_samples

        assert _group_read_samples(["S_R1.fq", "S_R2.fq"]) == [["S_R1.fq", "S_R2.fq"]]
        assert _group_read_samples(["S_R1.fq", "other.fq"]) == [["S_R1.fq"], ["other.fq"]]
        assert _group_read_samples(["S_R1.fq.gz", "S_R2.fq.gz"]) == [["S_R1.fq.gz", "S_R2.fq.gz"]]

    def test_all_mode_accepts_fasta(self, monkeypatch):
        monkeypatch.setattr(cli, "_run_species", lambda *a, **k: 0)
        assert CliRunner().invoke(main, ["scan", "g.fna", "-m", "all"]).exit_code == 0

    def test_db_check_missing_layout_is_click_error(self, tmp_path):
        empty = tmp_path / "empty"
        empty.mkdir()
        result = CliRunner().invoke(main, ["db", "check", str(empty)])
        assert result.exit_code == 1
        assert "markers.fasta" in result.output

    def test_db_check_text_valid_with_description(self, tmp_path):
        db = tmp_path / "db"
        db.mkdir()
        (db / "markers.fasta").write_text(">gside|db=test|gene=geneA|acc=t|func=primary")
        (db / "marker_rules.yaml").write_text("rules:\n- species: X\n  genes: [geneA]\n")
        (db / "metadata.yaml").write_text("description: in-house panel\n")
        result = CliRunner().invoke(main, ["db", "check", str(db)])
        assert result.exit_code == 0
        assert "about:   in-house panel" in result.output
        assert "status:  valid" in result.output

    def test_write_text_document_bar_paths(self, tmp_path, capsys):
        from gside.cli import _write_text_document

        seen: list[str] = []

        class _Bar:
            def write(self, text):
                seen.append("write:" + text)

            def notice(self, text):
                seen.append("notice:" + text)

        assert _write_text_document("doc", None, _Bar()) == 0
        assert seen == ["write:doc"]

        out = tmp_path / "doc.txt"
        assert _write_text_document("doc", str(out), _Bar()) == 0
        assert out.read_text() == "doc"
        assert seen[-1].startswith("notice:")
        _write_text_document("doc", str(tmp_path / "doc2.txt"))
        assert "Results written to" in capsys.readouterr().err

    def test_structured_missing_db_fields_with_size_and_url(self, monkeypatch):
        from gside import db as dbmod
        from gside.cli import _structured_missing_db_fields

        monkeypatch.setattr(
            dbmod,
            "_TIERS",
            {
                "ani": {
                    "items": ["D2_ani"],
                    "size": "~1GB",
                    "help_url": "https://example.com/ani",
                }
            },
        )
        fields = _structured_missing_db_fields("(run: gside db setup -d ani)")
        assert fields["estimated_size"] == "~1GB"
        assert fields["help_url"] == "https://example.com/ani"


class TestFinalCoverage:
    def test_bz2_input_kind(self):
        from gside.cli import _input_kind

        assert _input_kind("r.fastq.bz2") == "fastq"

    def test_write_text_document_stdout_no_bar(self, capsys):
        from gside.cli import _write_text_document

        assert _write_text_document("plain", None) == 0
        assert capsys.readouterr().out == "plain"

    def test_write_json_document_to_file(self, tmp_path):
        import json as json_mod

        from gside.cli import _write_json_document

        out = tmp_path / "doc.json"
        assert _write_json_document({"a": 1}, str(out)) == 0
        assert json_mod.loads(out.read_text()) == {"a": 1}


class TestDbSetupTargetResolution:
    """-d/--db layer vocabulary maps to the same canonical tier names."""

    def test_mode_names_map_to_tiers(self):
        from gside.cli import _resolve_setup_target as resolve

        assert resolve("marker") == "marker"
        assert resolve("ani") == "ani"
        assert resolve("mash") == "mash"
        assert resolve("sourmash") == "sourmash"
        assert resolve("gtdbtk") == "gtdbtk"
        assert resolve("all") == "all"
        assert resolve("ani:default") == "ani"

    @pytest.mark.parametrize("name", ["mini", "panel", "mash_refseq"])
    def test_removed_setup_aliases_are_rejected(self, name):
        import click

        from gside.cli import _resolve_setup_target as resolve

        assert isinstance(resolve(name), click.UsageError)

    def test_default_target(self):
        from gside.cli import _resolve_setup_target as resolve

        assert resolve(None) == "ani"

    def test_bare_default_is_ambiguous(self):
        import click

        from gside.cli import _resolve_setup_target as resolve

        result = resolve("default")
        assert isinstance(result, click.UsageError)
        assert "ambiguous" in result.message

    def test_gtdbtk_is_a_supported_layer(self):
        from gside.cli import _resolve_setup_target as resolve

        assert resolve("gtdbtk") == "gtdbtk"

    def test_bundled_marker_name_normalizes_to_marker(self):
        from gside.cli import _resolve_setup_target as resolve

        assert resolve("marker:cpin") == "marker"
        assert resolve("marker:default") == "marker"

    def test_unknown_marker_name_is_rejected(self):
        import click

        from gside.cli import _resolve_setup_target as resolve

        result = resolve("marker:nope")
        assert isinstance(result, click.UsageError)

    def test_cli_short_flag_installs_mode_default(self, monkeypatch):
        seen: dict[str, str] = {}
        import gside.db as dbmod

        monkeypatch.setattr(
            dbmod,
            "db_setup",
            lambda tier, source="", index_format="zip": seen.update(tier=tier) or {},
        )
        result = CliRunner().invoke(main, ["db", "setup", "-d", "marker"])
        assert result.exit_code == 0, result.output
        assert seen["tier"] == "marker"

    def test_setup_bad_db_prints_usage_error(self):
        result = CliRunner().invoke(main, ["db", "setup", "-d", "wat"])
        assert result.exit_code == 2
        assert "unknown database" in result.output


class TestVerdictSemantics:
    def test_genus_label_reports_genus_scope(self):
        from gside.cli import _verdict_for

        verdict = _verdict_for({"marker": {"species": "Shigella", "confidence": "high"}})
        assert verdict["species"] == "Shigella"
        assert verdict["scope"] == "genus"
        assert verdict["alternatives"] == []
        assert verdict["ambiguity_reason"] is None

    def test_species_call_has_species_scope_and_no_alternatives(self):
        from gside.cli import _verdict_for

        verdict = _verdict_for(
            {"ani": {"result": {"species": "Vibrio_cholerae", "confidence": "high"}}}
        )
        assert verdict["scope"] == "species"
        assert verdict["alternatives"] == []
        assert verdict["ambiguity_reason"] is None

    def test_unknown_call_reports_unknown_scope(self):
        from gside.cli import _verdict_for

        verdict = _verdict_for({"marker": {"species": "Unknown", "confidence": "low"}})
        assert verdict["scope"] == "unknown"
        assert verdict["alternatives"] == []
        assert verdict["ambiguity_reason"] is None

    def test_close_species_disagreement_becomes_complex_with_alternative(self):
        from gside.cli import _arbitrate

        verdict = _arbitrate(
            {
                "ani": {
                    "result": {
                        "species": "Escherichia_coli",
                        "confidence": "high",
                        "ani": 99.5,
                        "aligned_fraction": 0.91,
                    }
                },
                "mash": {
                    "result": {
                        "species": "Shigella",
                        "confidence": "high",
                        "identity": 0.981,
                    }
                },
            }
        )
        assert verdict["species"] == "Escherichia_coli"
        assert verdict["scope"] == "complex"
        assert verdict["ambiguity_reason"] == "same_genomic_species_complex"
        assert verdict["alternatives"] == [
            {
                "species": "Shigella",
                "methods": ["mash"],
                "confidence": "high",
                "evidence": {"mash": {"identity": 0.981}},
            }
        ]

    def test_botulinum_group_disagreement_is_reported_as_complex(self):
        from gside.cli import _arbitrate

        verdict = _arbitrate(
            {
                "ani": {"result": {"species": "Clostridium_botulinum", "confidence": "high"}},
                "mash": {"result": {"species": "Clostridium_haemolyticum", "confidence": "high"}},
            }
        )
        assert verdict["scope"] == "complex"
        assert verdict["ambiguity_reason"] == "clostridium_botulinum_complex"
        assert [a["species"] for a in verdict["alternatives"]] == ["Clostridium_haemolyticum"]

    def test_exact_agreement_is_not_marked_ambiguous(self):
        from gside.cli import _arbitrate

        verdict = _arbitrate(
            {
                "ani": {"result": {"species": "Listeria_monocytogenes", "confidence": "high"}},
                "mash": {"result": {"species": "Listeria_monocytogenes", "confidence": "high"}},
            }
        )
        assert verdict["scope"] == "species"
        assert verdict["alternatives"] == []
        assert verdict["ambiguity_reason"] is None


class TestDbIndexCommand:
    def test_index_passes_flags(self, monkeypatch):
        import gside.db as dbmod

        seen = {}

        def fake_index(tier, index_format, *, force=False):
            seen.update(tier=tier, index_format=index_format, force=force)
            return {"sourmash": "built!"}

        monkeypatch.setattr(dbmod, "db_index", fake_index)
        result = CliRunner().invoke(
            main,
            ["db", "index", "-d", "sourmash", "--index-format", "rocksdb", "--force"],
        )
        assert result.exit_code == 0
        assert seen == {"tier": "sourmash", "index_format": "rocksdb", "force": True}
        assert "built!" in result.output

    def test_index_json_error_exits_one(self, monkeypatch):
        import gside.db as dbmod

        monkeypatch.setattr(
            dbmod, "db_index", lambda tier, index_format, *, force=False: {"x": "ERROR: boom"}
        )
        result = CliRunner().invoke(main, ["db", "index", "-f", "json"])
        assert result.exit_code == 1
        assert json.loads(result.output) == {"x": "ERROR: boom"}

    def test_index_json_routes_progress_to_stderr(self, monkeypatch):
        import gside.db as dbmod

        def fake(tier, index_format, *, force=False):
            print("building...")
            return {"sourmash": "built!"}

        monkeypatch.setattr(dbmod, "db_index", fake)
        result = CliRunner().invoke(main, ["db", "index", "-f", "json"])
        assert result.exit_code == 0
        assert json.loads(result.stdout) == {"sourmash": "built!"}
        assert "building..." in result.stderr

    def test_setup_forwards_index_format(self, monkeypatch):
        import gside.db as dbmod

        seen = {}
        monkeypatch.setattr(
            dbmod,
            "db_setup",
            lambda tier, source="", index_format="zip": (
                seen.update(tier=tier, index_format=index_format) or {"sourmash": "built!"}
            ),
        )
        result = CliRunner().invoke(
            main, ["db", "setup", "-d", "sourmash", "--index-format", "rocksdb"]
        )
        assert result.exit_code == 0
        assert seen == {"tier": "sourmash", "index_format": "rocksdb"}

    def test_setup_rejects_rocksdb_for_non_sourmash(self):
        result = CliRunner().invoke(main, ["db", "setup", "-d", "ani", "--index-format", "rocksdb"])
        assert result.exit_code == 2
        assert "only available for -d sourmash" in result.output


class TestDbIndexErrors:
    def test_default_is_ambiguous(self):
        result = CliRunner().invoke(main, ["db", "index", "-d", "default"])
        assert result.exit_code == 2
        assert "ambiguous" in result.output

    def test_value_error_is_usage_error(self, monkeypatch):
        import gside.db as dbmod

        def boom(tier, index_format, *, force=False):
            raise ValueError("db index currently supports only: sourmash")

        monkeypatch.setattr(dbmod, "db_index", boom)
        result = CliRunner().invoke(main, ["db", "index", "-d", "sourmash"])
        assert result.exit_code == 2
        assert "supports only" in result.output


class TestGtdbtkNcbiMetadata:
    def test_option_is_forwarded(self, monkeypatch, tmp_path):
        import gside.analysis.gtdbtk_identifier as gmod

        metadata = tmp_path / "bac120_metadata.tsv.gz"
        metadata.write_bytes(b"x")
        seen = {}

        def fake(contigs, threads=4, db_dir=None, dbs=None, ncbi_metadata=None):
            seen["ncbi_metadata"] = ncbi_metadata
            return _FakeResult("Sarcina_perfringens", "high")

        monkeypatch.setattr(gmod, "identify_by_gtdbtk", fake)
        result = CliRunner().invoke(
            main,
            ["scan", "x.fna", "-m", "gtdbtk", "--gtdbtk-ncbi-metadata", str(metadata)],
        )
        assert result.exit_code == 0
        assert seen["ncbi_metadata"] == str(metadata)

    def test_option_requires_gtdbtk_mode(self, tmp_path):
        metadata = tmp_path / "bac120_metadata.tsv.gz"
        metadata.write_bytes(b"x")
        result = CliRunner().invoke(
            main,
            ["scan", "x.fna", "-m", "marker", "--gtdbtk-ncbi-metadata", str(metadata)],
        )
        assert result.exit_code == 2
        assert "requires -m gtdbtk" in result.output


class TestAvailableMemory:
    def test_reads_proc_meminfo(self):
        assert cli._available_memory_gb() and cli._available_memory_gb() > 0

    def test_missing_proc_returns_none(self, monkeypatch):
        original = Path.read_text

        def read_text(path, *args, **kwargs):
            if str(path) == "/proc/meminfo":
                raise OSError("no proc")
            return original(path, *args, **kwargs)

        monkeypatch.setattr(Path, "read_text", read_text)
        assert cli._available_memory_gb() is None

    def test_malformed_meminfo_returns_none(self, monkeypatch):
        monkeypatch.setattr(Path, "read_text", lambda path, **kwargs: "MemAvailable:\n")
        assert cli._available_memory_gb() is None

    def test_missing_memavailable_returns_none(self, monkeypatch):
        monkeypatch.setattr(Path, "read_text", lambda path, **kwargs: "MemTotal: 1 kB\n")
        assert cli._available_memory_gb() is None


class TestAutoSetupNcbiRetry:
    def _payload(self):
        return {"methods": {"gtdbtk": {"missing_tier": "gtdbtk"}}}

    def test_ncbi_with_db_selections(self, monkeypatch):
        seen = {}

        def fake(*args, **kwargs):
            seen.update(kwargs)
            return {"methods": {"gtdbtk": {"species": "X"}}}

        monkeypatch.setattr(cli, "_identify_one", fake)
        payload = cli._auto_setup_retry(
            "a.fna",
            self._payload(),
            "gtdbtk",
            None,
            4,
            db_selections={"gtdbtk": [Path("x")]},
            ncbi_metadata="meta.gz",
            coordinator=type("C", (), {"provision": lambda self, *a, **k: True})(),
        )
        assert seen == {"db_selections": {"gtdbtk": [Path("x")]}, "ncbi_metadata": "meta.gz"}
        assert payload["methods"]["gtdbtk"]["species"] == "X"

    def test_ncbi_with_marker_db(self, monkeypatch):
        seen = {}

        def fake(*args, **kwargs):
            seen.update(kwargs)
            return {"methods": {"gtdbtk": {"species": "X"}}}

        monkeypatch.setattr(cli, "_identify_one", fake)
        cli._auto_setup_retry(
            "a.fna",
            self._payload(),
            "gtdbtk",
            None,
            4,
            marker_db="/db",
            ncbi_metadata="meta.gz",
            coordinator=type("C", (), {"provision": lambda self, *a, **k: True})(),
        )
        assert seen == {"ncbi_metadata": "meta.gz"}

    def test_ncbi_without_other_options(self, monkeypatch):
        seen = {}

        def fake(*args, **kwargs):
            seen.update(kwargs)
            return {"methods": {"gtdbtk": {"species": "X"}}}

        monkeypatch.setattr(cli, "_identify_one", fake)
        cli._auto_setup_retry(
            "a.fna",
            self._payload(),
            "gtdbtk",
            None,
            4,
            ncbi_metadata="meta.gz",
            coordinator=type("C", (), {"provision": lambda self, *a, **k: True})(),
        )
        assert seen == {"ncbi_metadata": "meta.gz"}


class TestDbAddCommand:
    def _input(self, tmp_path):
        src = tmp_path / "my-marker"
        src.mkdir()
        (src / "markers.fasta").write_text(">gside|db=test|gene=g1|acc=t|func=primary\nACGTACGT\n")
        (src / "marker_rules.yaml").write_text("rules:\n- species: X\n  genes: [g1]\n")
        return src

    def test_add_marker_installs_and_is_listed(self, tmp_path, monkeypatch):
        import gside.db as dbmod

        root = tmp_path / "root"
        monkeypatch.setattr(dbmod, "SPECIES_DB_DIR", root)
        monkeypatch.setattr(dbmod, "BUNDLED_DB_ROOT", tmp_path / "no-bundle")
        src = self._input(tmp_path)
        result = CliRunner().invoke(
            main, ["db", "add", "-t", "marker", "-i", str(src), "-n", "new"]
        )
        assert result.exit_code == 0, result.output
        assert (root / "D1_marker" / "new" / "marker_rules.yaml").is_file()
        listed = CliRunner().invoke(main, ["db", "list", "-f", "json"])
        names = [d["name"] for d in json.loads(listed.output)["modes"]["marker"]]
        assert "new" in names

    def test_add_json_output(self, tmp_path, monkeypatch):
        import gside.db as dbmod

        root = tmp_path / "root"
        monkeypatch.setattr(dbmod, "SPECIES_DB_DIR", root)
        src = self._input(tmp_path)
        result = CliRunner().invoke(
            main,
            ["db", "add", "-t", "marker", "-i", str(src), "-n", "new", "-f", "json"],
        )
        assert result.exit_code == 0, result.output
        payload = json.loads(result.output)
        assert payload["layer"] == "marker"
        assert payload["name"] == "new"
        assert payload["path"] == str(root / "D1_marker" / "new")

    def test_add_invalid_layout_reports_missing_files(self, tmp_path, monkeypatch):
        import gside.db as dbmod

        root = tmp_path / "root"
        monkeypatch.setattr(dbmod, "SPECIES_DB_DIR", root)
        bad = tmp_path / "bad-src"
        bad.mkdir()
        result = CliRunner().invoke(
            main, ["db", "add", "-t", "marker", "-i", str(bad), "-n", "new"]
        )
        assert result.exit_code == 1
        assert "markers.fasta" in result.output and "marker_rules.yaml" in result.output
        assert not (root / "D1_marker" / "new").exists()

    def test_add_existing_needs_force(self, tmp_path, monkeypatch):
        import gside.db as dbmod

        root = tmp_path / "root"
        monkeypatch.setattr(dbmod, "SPECIES_DB_DIR", root)
        src = self._input(tmp_path)
        args = ["db", "add", "-t", "marker", "-i", str(src), "-n", "new"]
        assert CliRunner().invoke(main, args).exit_code == 0
        assert CliRunner().invoke(main, args).exit_code == 1
        assert CliRunner().invoke(main, [*args, "--force"]).exit_code == 0

    def test_db_check_accepts_layer_option(self, tmp_path):
        mash = tmp_path / "mash-dir"
        mash.mkdir()
        (mash / "mash.msh").write_bytes(b"msh")
        ok = CliRunner().invoke(main, ["db", "check", "-t", "mash", str(mash)])
        assert ok.exit_code == 0, ok.output
        assert "valid" in ok.output
        empty = tmp_path / "empty"
        empty.mkdir()
        bad = CliRunner().invoke(main, ["db", "check", "-t", "mash", str(empty)])
        assert bad.exit_code == 1
        assert "mash.msh" in bad.output

    def test_db_check_nonmarker_json(self, tmp_path):
        mash = tmp_path / "mash-dir"
        mash.mkdir()
        (mash / "mash.msh").write_bytes(b"msh")
        result = CliRunner().invoke(main, ["db", "check", "-t", "mash", str(mash), "-f", "json"])
        assert result.exit_code == 0, result.output
        payload = json.loads(result.output)
        assert payload["schema"] == "gside.db-check/1"
        assert payload["layer"] == "mash"
        assert payload["errors"] == []
