"""Named per-mode database resolution (pure, no binaries)."""

from __future__ import annotations

from pathlib import Path

import pytest

from gside.db_registry import (
    DbChoice,
    enumerate_databases,
    layout_valid,
    parse_db_value,
    resolve_db,
    resolve_selections,
)


def _marker_db(root: Path, name: str = "food") -> Path:
    path = root / "D1_marker" / name
    path.mkdir(parents=True)
    (path / "markers.fasta").write_text(">gside|db=test|gene=g1|acc=t|func=primary")
    (path / "marker_rules.yaml").write_text("rules:\n- species: X\n  genes: [g1]\n")
    return path


def _panel_db(root: Path, name: str = "lab2026") -> Path:
    path = root / "D2_ani" / name
    (path / "panel.sketch" / "sketches.db").parent.mkdir(parents=True)
    (path / "panel.sketch" / "sketches.db").write_bytes(b"sketch")
    (path / "metadata.tsv").write_text("fna\tspecies\n")
    return path


def _gtdbtk_db(root: Path, name: str = "r232") -> Path:
    data = root / f"{name}-data"
    (data / "taxonomy").mkdir(parents=True)
    (data / "markers").mkdir()
    path = root / "D5_gtdbtk" / name
    path.mkdir(parents=True)
    (path / "metadata.yaml").write_text(f"version: {name.upper()}\ndata_path: {data}\n")
    return path


class TestParseDbValue:
    def test_mode_qualified(self):
        assert parse_db_value("ani:lab2026") == ("ani", "lab2026")

    def test_bare_name(self):
        assert parse_db_value("food") == (None, "food")

    def test_absolute_path_is_bare(self):
        mode, value = parse_db_value("/opt/dbs/food")
        assert mode is None
        assert value == "/opt/dbs/food"

    def test_empty_name_rejected(self):
        with pytest.raises(ValueError, match="empty database name"):
            parse_db_value("panel:")

    def test_empty_value_rejected(self):
        with pytest.raises(ValueError, match="empty database name"):
            parse_db_value("")


class TestResolveDb:
    def test_existing_path_is_used_directly(self, tmp_path):
        db = _marker_db(tmp_path)
        choice = resolve_db("marker", str(db))
        assert choice.mode == "marker"
        assert choice.name == "food"
        assert choice.path == db

    def test_named_under_family_dir(self, tmp_path, monkeypatch):
        from gside import config

        monkeypatch.setattr(config, "SPECIES_DB_DIR", tmp_path)
        db = _marker_db(tmp_path)
        choice = resolve_db("marker", "food")
        assert choice.path == db
        assert choice.name == "food"

    def test_default_selects_the_bundled_tier(self, tmp_path, monkeypatch):
        from gside import config

        monkeypatch.setattr(config, "SPECIES_DB_DIR", tmp_path)
        choice = resolve_db("ani", "default")
        assert choice.name == "default"
        assert choice.path == tmp_path / "D2_ani" / "default"

    def test_default_marker_refreshes_stale_seed(self, tmp_path, monkeypatch):
        from gside import config
        from gside import db as dbmod

        bundled = tmp_path / "bundled" / "D1_marker" / "default"
        bundled.mkdir(parents=True)
        (bundled / "markers.fasta").write_text(">gside|db=test|gene=g1|acc=t|func=primary\nACGT\n")
        (bundled / "marker_rules.yaml").write_text("rules:\n- species: Fresh\n  genes: [g1]\n")
        monkeypatch.setattr(dbmod, "BUNDLED_DB_ROOT", tmp_path / "bundled")
        root = tmp_path / "root"
        stale = root / "D1_marker" / "default"
        stale.mkdir(parents=True)
        (stale / "markers.fasta").write_text(">gside|db=test|gene=g1|acc=t|func=primary\nAAAA\n")
        (stale / "marker_rules.yaml").write_text("rules:\n- species: Stale\n  genes: [g1]\n")
        monkeypatch.setattr(config, "SPECIES_DB_DIR", root)
        choice = resolve_db("marker", "default")
        assert choice.path == stale
        assert "Fresh" in (stale / "marker_rules.yaml").read_text()

    def test_unknown_name_lists_available(self, tmp_path, monkeypatch):
        from gside import config

        monkeypatch.setattr(config, "SPECIES_DB_DIR", tmp_path)
        _marker_db(tmp_path)
        with pytest.raises(ValueError, match="no marker database named 'nope'"):
            resolve_db("marker", "nope")

    def test_invalid_layout_rejected(self, tmp_path, monkeypatch):
        from gside import config

        monkeypatch.setattr(config, "SPECIES_DB_DIR", tmp_path)
        (tmp_path / "D1_marker" / "broken").mkdir(parents=True)
        with pytest.raises(ValueError, match="not a valid marker database"):
            resolve_db("marker", "broken")

    def test_gtdbtk_named_database_resolves(self, tmp_path, monkeypatch):
        from gside import config

        monkeypatch.setattr(config, "SPECIES_DB_DIR", tmp_path)
        db = _gtdbtk_db(tmp_path)
        choice = resolve_db("gtdbtk", "r232")
        assert choice.path == db
        assert choice.ready is True

    def test_root_override(self, tmp_path):
        db = _marker_db(tmp_path / "custom-root")
        choice = resolve_db("marker", "food", root=tmp_path / "custom-root")
        assert choice.path == db


class TestResolveSelections:
    def test_qualified_per_mode(self, tmp_path, monkeypatch):
        from gside import config

        monkeypatch.setattr(config, "SPECIES_DB_DIR", tmp_path)
        marker = _marker_db(tmp_path)
        panel = _panel_db(tmp_path)
        selections = resolve_selections(["marker:food", "ani:lab2026"], ["marker", "ani"])
        assert [c.path for c in selections["marker"]] == [marker]
        assert [c.path for c in selections["ani"]] == [panel]

    def test_bare_name_needs_single_db_mode(self, tmp_path, monkeypatch):
        from gside import config

        monkeypatch.setattr(config, "SPECIES_DB_DIR", tmp_path)
        marker = _marker_db(tmp_path)
        assert [c.path for c in resolve_selections(["food"], ["marker"])["marker"]] == [marker]

    def test_bare_name_with_multiple_modes_rejected(self):
        with pytest.raises(ValueError, match="qualify the database"):
            resolve_selections(["food"], ["marker", "ani"])

    def test_unknown_mode_prefix_rejected(self):
        with pytest.raises(ValueError, match="not part of this invocation"):
            resolve_selections(["kraken2:std"], ["marker"])

    def test_gtdbtk_selection_resolves(self, tmp_path, monkeypatch):
        from gside import config

        monkeypatch.setattr(config, "SPECIES_DB_DIR", tmp_path)
        db = _gtdbtk_db(tmp_path)
        selections = resolve_selections(["gtdbtk:r232"], ["gtdbtk"])
        assert [c.path for c in selections["gtdbtk"]] == [db]

    def test_duplicates_deduplicated_in_order(self, tmp_path, monkeypatch):
        from gside import config

        monkeypatch.setattr(config, "SPECIES_DB_DIR", tmp_path)
        marker = _marker_db(tmp_path)
        selections = resolve_selections(["food", "marker:food"], ["marker"])
        assert len(selections["marker"]) == 1
        assert selections["marker"][0].path == marker

    def test_mixed_path_and_name(self, tmp_path, monkeypatch):
        from gside import config

        monkeypatch.setattr(config, "SPECIES_DB_DIR", tmp_path)
        named = _marker_db(tmp_path)
        other = _marker_db(tmp_path, name="extra")
        selections = resolve_selections([str(other), "food"], ["marker"])
        assert [c.path for c in selections["marker"]] == [other, named]


class TestEnumerate:
    def test_lists_default_and_named(self, tmp_path, monkeypatch):
        from gside import config

        monkeypatch.setattr(config, "SPECIES_DB_DIR", tmp_path)
        _marker_db(tmp_path)
        bundled = tmp_path / "D1_marker" / "default"
        bundled.mkdir(parents=True)
        (bundled / "markers.fasta").write_text(">gside|db=test|gene=g1|acc=t|func=primary")
        (bundled / "marker_rules.yaml").write_text("rules:\n- species: X\n  genes: [g1]\n")
        databases = enumerate_databases()
        names = [(c.name, c.ready) for c in databases["marker"]]
        assert ("default", True) in names
        assert ("food", True) in names

    def test_default_not_provisioned_is_not_ready(self, tmp_path, monkeypatch):
        from gside import config

        monkeypatch.setattr(config, "SPECIES_DB_DIR", tmp_path)
        databases = enumerate_databases()
        default = next(c for c in databases["ani"] if c.name == "default")
        assert default.ready is False
        assert default.path == tmp_path / "D2_ani" / "default"

    def test_invalid_entries_skipped(self, tmp_path, monkeypatch):
        from gside import config

        monkeypatch.setattr(config, "SPECIES_DB_DIR", tmp_path)
        (tmp_path / "D2_ani" / "junk").mkdir(parents=True)
        databases = enumerate_databases()
        assert all(c.name != "junk" for c in databases["ani"])


def test_db_choice_shape(tmp_path):
    choice = DbChoice(mode="marker", name="food", path=tmp_path, ready=True)
    assert choice.mode == "marker"


class TestLayoutValidation:
    def test_mash_layout(self, tmp_path):
        (tmp_path / "mash.msh").write_bytes(b"msh")
        assert layout_valid("mash", tmp_path) is True
        assert layout_valid("ani", tmp_path) is False

    def test_sourmash_layout_needs_both_files(self, tmp_path):
        assert layout_valid("sourmash", tmp_path) is False
        (tmp_path / "gtdb-reps-k31.zip").write_bytes(b"zip")
        assert layout_valid("sourmash", tmp_path) is False
        (tmp_path / "lineages.csv").write_text("a,b\n")
        assert layout_valid("sourmash", tmp_path) is True

    def test_panel_accepts_sketch_file_variant(self, tmp_path):
        (tmp_path / "panel.sketch").write_bytes(b"sketch-file")
        assert layout_valid("ani", tmp_path) is True

    def test_missing_directory_is_invalid(self, tmp_path):
        assert layout_valid("marker", tmp_path / "nope") is False


class TestParseEdges:
    def test_leading_colon_rejected(self):
        with pytest.raises(ValueError, match="empty database name"):
            parse_db_value(":panel")

    def test_spaces_are_stripped(self):
        assert parse_db_value(" ani : lab2026 ") == ("ani", "lab2026")


def test_layout_requirements_rejects_unknown_mode():
    from gside.db_registry import _layout_requirements

    with pytest.raises(ValueError, match="does not support named databases"):
        _layout_requirements("kraken2")


def test_resolve_db_path_with_wrong_layout(tmp_path):
    (tmp_path / "not-a-panel").mkdir()
    with pytest.raises(ValueError, match="is not a valid ani database"):
        resolve_db("ani", str(tmp_path / "not-a-panel"))


class TestFamilyAlias:
    def test_ani_resolves_named_db(self, tmp_path, monkeypatch):
        from gside import config

        monkeypatch.setattr(config, "SPECIES_DB_DIR", tmp_path)
        db = _panel_db(tmp_path)
        assert resolve_db("ani", "lab2026").path == db

    def test_qualified_ani_in_selections(self, tmp_path, monkeypatch):
        from gside import config

        monkeypatch.setattr(config, "SPECIES_DB_DIR", tmp_path)
        db = _panel_db(tmp_path)
        selections = resolve_selections(["ani:lab2026"], ["ani"])
        assert [c.path for c in selections["ani"]] == [db]

    def test_legacy_prefix_is_rejected(self, tmp_path, monkeypatch):
        from gside import config

        monkeypatch.setattr(config, "SPECIES_DB_DIR", tmp_path)
        _panel_db(tmp_path)
        with pytest.raises(ValueError, match="not part of this invocation"):
            resolve_selections(["panel:lab2026"], ["ani"])

    def test_mash_resolves_named_db(self, tmp_path, monkeypatch):
        from gside import config

        monkeypatch.setattr(config, "SPECIES_DB_DIR", tmp_path)
        (tmp_path / "D3_mash" / "std").mkdir(parents=True)
        (tmp_path / "D3_mash" / "std" / "mash.msh").write_bytes(b"msh")
        selections = resolve_selections(["mash:std"], ["mash"])
        assert selections["mash"][0].path == tmp_path / "D3_mash" / "std"


class TestRegistryEdges:
    def test_unknown_mode_is_rejected(self, tmp_path):
        with pytest.raises(ValueError, match="does not support named databases"):
            resolve_db("kraken2", "std", root=tmp_path)

    def test_no_active_database_mode_is_rejected(self):
        with pytest.raises(ValueError, match="no mode in this invocation supports"):
            resolve_selections(["std"], ["bogus"])

    def test_bad_metadata_yaml_is_invalid_not_a_crash(self, tmp_path):
        entry = tmp_path / "D5_gtdbtk" / "bad"
        entry.mkdir(parents=True)
        (entry / "metadata.yaml").write_text("{not yaml")
        assert layout_valid("gtdbtk", entry) is False

    def test_relative_data_path_is_resolved(self, tmp_path):
        entry = tmp_path / "D5_gtdbtk" / "relative"
        data = entry / "data"
        (data / "taxonomy").mkdir(parents=True)
        (data / "markers").mkdir()
        (entry / "metadata.yaml").write_text("data_path: data\n")
        assert layout_valid("gtdbtk", entry) is True


def test_sourmash_layout_accepts_rocksdb_directory(tmp_path):
    (tmp_path / "gtdb-k31.rocksdb").mkdir()
    (tmp_path / "lineages.csv").write_text("a,b\n")
    assert layout_valid("sourmash", tmp_path) is True


def test_sourmash_layout_rejects_rocksdb_file(tmp_path):
    (tmp_path / "gtdb-k31.rocksdb").write_bytes(b"not-a-directory")
    (tmp_path / "lineages.csv").write_text("a,b\n")
    assert layout_valid("sourmash", tmp_path) is False


class TestValidateDatabase:
    def test_marker_valid(self, tmp_path):
        from gside.db_registry import validate_database

        _marker_db(tmp_path)
        assert validate_database("marker", tmp_path / "D1_marker" / "food") == []

    def test_marker_missing_files_lists_them(self, tmp_path):
        from gside.db_registry import validate_database

        errors = validate_database("marker", tmp_path)
        assert len(errors) == 1
        assert "markers.fasta" in errors[0] and "marker_rules.yaml" in errors[0]

    def test_marker_bad_header_is_reported(self, tmp_path):
        from gside.db_registry import validate_database

        (tmp_path / "markers.fasta").write_text(">bad\nACGT\n")
        (tmp_path / "marker_rules.yaml").write_text("rules: []\n")
        errors = validate_database("marker", tmp_path)
        assert any("must be" in e for e in errors)

    def test_mash_missing_file_is_reported(self, tmp_path):
        from gside.db_registry import validate_database

        errors = validate_database("mash", tmp_path)
        assert errors and "mash.msh" in errors[0]

    def test_sourmash_lists_both_missing_artifacts(self, tmp_path):
        from gside.db_registry import validate_database

        errors = validate_database("sourmash", tmp_path)
        assert any("lineages.csv" in e for e in errors)
        assert any("gtdb-reps-k31.zip" in e for e in errors)

    def test_gtdbtk_rejects_non_reference_data(self, tmp_path):
        from gside.db_registry import validate_database

        errors = validate_database("gtdbtk", tmp_path)
        assert errors and "taxonomy" in errors[0]

    def test_unknown_layer_is_rejected(self, tmp_path):
        from gside.db_registry import validate_database

        errors = validate_database("kraken2", tmp_path)
        assert errors and "unknown layer" in errors[0]

    def test_non_directory_path_is_reported(self, tmp_path):
        from gside.db_registry import validate_database

        target = tmp_path / "file"
        target.write_text("x")
        errors = validate_database("mash", target)
        assert errors and "not a directory" in errors[0]

    def test_marker_from_path_error_is_returned(self, tmp_path):
        from gside.db_registry import validate_database

        _marker_db(tmp_path)
        path = tmp_path / "D1_marker" / "food"
        (path / "metadata.yaml").write_text("schema: wrong/1\n")
        errors = validate_database("marker", path)
        assert errors and "unsupported marker database schema" in errors[0]

    def test_gtdbtk_valid_data_has_no_errors(self, tmp_path):
        from gside.db_registry import validate_database

        (tmp_path / "taxonomy").mkdir()
        (tmp_path / "markers").mkdir()
        assert validate_database("gtdbtk", tmp_path) == []
