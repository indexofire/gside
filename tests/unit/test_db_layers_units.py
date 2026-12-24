"""Canonical layer/tier model: marker/ani/mash/sourmash/gtdbtk (D1..D5)."""

from __future__ import annotations

from pathlib import Path

import pytest

from gside import config, db
from gside.cli import TIERS
from gside.db_registry import (
    FAMILY_BY_MODE,
    LAYER_MODES,
    gtdbtk_data_dir,
    layout_valid,
    resolve_db,
    tier_dir,
)


def _gtdb_data(root: Path) -> Path:
    data = root / "gtdb-data"
    (data / "taxonomy").mkdir(parents=True)
    (data / "markers").mkdir()
    return data


def _gtdbtk_db(root: Path, name: str = "default", data: Path | None = None) -> Path:
    db_dir = root / "D5_gtdbtk" / name
    db_dir.mkdir(parents=True)
    source = data or _gtdb_data(root / name)
    (db_dir / "metadata.yaml").write_text(
        f"schema: gside.gtdbtk-db/1\nname: {name}\nversion: R232\ndata_path: {source}\n"
    )
    return db_dir


@pytest.fixture()
def root(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    database_root = tmp_path / "db"
    monkeypatch.setattr(db, "SPECIES_DB_DIR", database_root)
    monkeypatch.setattr(config, "SPECIES_DB_DIR", database_root)
    monkeypatch.setattr(db, "GTDB_DB", None)
    return database_root


class TestCanonicalLayers:
    def test_layers_are_the_five_modes(self):
        assert LAYER_MODES == ("marker", "ani", "mash", "sourmash", "gtdbtk")

    def test_every_layer_has_a_tier_directory(self):
        assert [tier_dir(mode, root="/x") for mode in LAYER_MODES] == [
            Path("/x/D1_marker"),
            Path("/x/D2_ani"),
            Path("/x/D3_mash"),
            Path("/x/D4_sourmash"),
            Path("/x/D5_gtdbtk"),
        ]

    def test_no_legacy_tier_names_are_exported(self):
        assert [*LAYER_MODES, "all"] == TIERS
        assert set(FAMILY_BY_MODE) == set(LAYER_MODES)


class TestGtdbtkLayout:
    def test_metadata_data_path_makes_a_valid_database(self, tmp_path):
        database = _gtdbtk_db(tmp_path)
        assert gtdbtk_data_dir(database) == (tmp_path / "default" / "gtdb-data").resolve()
        assert layout_valid("gtdbtk", database) is True

    def test_symlink_to_gtdb_data_is_valid(self, tmp_path):
        data = _gtdb_data(tmp_path)
        link = tmp_path / "D5_gtdbtk" / "r232"
        link.parent.mkdir(parents=True)
        link.symlink_to(data, target_is_directory=True)
        assert gtdbtk_data_dir(link) == data.resolve()
        assert layout_valid("gtdbtk", link) is True

    def test_missing_data_path_is_invalid(self, tmp_path):
        database = tmp_path / "D5_gtdbtk" / "broken"
        database.mkdir(parents=True)
        (database / "metadata.yaml").write_text("data_path: /nowhere\n")
        assert layout_valid("gtdbtk", database) is False

    def test_resolves_named_gtdbtk_database(self, root: Path):
        _gtdbtk_db(root, "r232")
        choice = resolve_db("gtdbtk", "r232")
        assert choice.mode == "gtdbtk"
        assert choice.name == "r232"
        assert choice.ready is True


class TestSetupUsesLayerNames:
    def test_marker_tier_materializes_the_seed(self, root: Path, tmp_path: Path, monkeypatch):
        bundled = tmp_path / "bundled" / "D1_marker" / "default"
        bundled.mkdir(parents=True)
        (bundled / "markers.fasta").write_text(">gside|db=t|gene=g1|acc=x|func=primary\nACGT\n")
        (bundled / "marker_rules.yaml").write_text("rules:\n- species: X\n  genes: [g1]\n")
        monkeypatch.setattr(db, "BUNDLED_DB_ROOT", tmp_path / "bundled")
        results = db.db_setup("marker")
        assert "marker" in results
        assert (root / "D1_marker" / "default" / "marker_rules.yaml").is_file()

    def test_ani_ready(self, root: Path, monkeypatch: pytest.MonkeyPatch):
        monkeypatch.setattr(db, "_install_panel", lambda dst: "downloaded!")
        (root / "D2_ani" / "default" / "panel.sketch").mkdir(parents=True)
        (root / "D2_ani" / "default" / "panel.sketch" / "sketches.db").write_bytes(b"x")
        assert db.db_setup("ani") == {"ani": "already ready"}

    @pytest.mark.parametrize("name", ["panel", "mash_refseq"])
    def test_legacy_layer_names_rejected(self, root: Path, monkeypatch, name: str):
        monkeypatch.setattr(db, "_install_panel", lambda dst: "downloaded!")
        with pytest.raises(ValueError, match="unknown layer"):
            db.db_setup(name)

    def test_gtdbtk_links_explicit_source(self, root: Path, tmp_path: Path):
        source = _gtdb_data(tmp_path)
        results = db.db_setup("gtdbtk", source=str(source))
        assert results["gtdbtk"].startswith("linked")
        target = root / "D5_gtdbtk" / "default"
        assert target.is_symlink()
        assert gtdbtk_data_dir(target) == source.resolve()

    def test_gtdbtk_uses_env_when_no_source(self, root: Path, tmp_path: Path, monkeypatch):
        source = _gtdb_data(tmp_path)
        monkeypatch.setattr(db, "GTDB_DB", source)
        assert db.db_setup("gtdbtk")["gtdbtk"].startswith("linked")

    def test_gtdbtk_without_source_or_env_is_actionable(self, root: Path):
        message = db.db_setup("gtdbtk")["gtdbtk"]
        assert message.startswith("ERROR")
        assert "GTDBTK_DATA_PATH" in message
        assert "--source" in message

    def test_component_keys_are_layer_names(self, root: Path):
        assert set(db.db_status()) == set(LAYER_MODES)


class TestSetupEdges:
    def test_marker_already_ready_at_root(self, root: Path, tmp_path: Path, monkeypatch):
        monkeypatch.setattr(db, "BUNDLED_DB_ROOT", tmp_path / "empty-bundle")
        target = root / "D1_marker" / "default"
        target.mkdir(parents=True)
        (target / "markers.fasta").write_text(">gside|db=t|gene=g|acc=x|func=primary\nACGT\n")
        (target / "marker_rules.yaml").write_text("rules:\n- species: X\n  genes: [g]\n")
        assert db.db_setup("marker") == {"marker": "already ready"}

    def test_marker_without_bundle_is_an_error(self, root: Path, tmp_path: Path, monkeypatch):
        empty = tmp_path / "empty-bundle"
        empty.mkdir()
        monkeypatch.setattr(db, "BUNDLED_DB_ROOT", empty)
        assert db.db_setup("marker")["marker"].startswith("ERROR")

    def test_marker_setup_materializes_missing_bundled_sibling(
        self, root: Path, tmp_path: Path, monkeypatch
    ):
        for name, gene in (("default", "g1"), ("cpin", "c1")):
            entry = tmp_path / "bundled" / "D1_marker" / name
            entry.mkdir(parents=True)
            (entry / "markers.fasta").write_text(
                f">gside|db=t|gene={gene}|acc=x|func=primary\nACGT\n"
            )
            (entry / "marker_rules.yaml").write_text(
                f"rules:\n- species: {name.title()}\n  genes: [{gene}]\n"
            )
        target = root / "D1_marker" / "default"
        target.mkdir(parents=True)
        (target / "markers.fasta").write_text(">gside|db=t|gene=g1|acc=x|func=primary\nACGT\n")
        (target / "marker_rules.yaml").write_text("rules:\n- species: X\n  genes: [g1]\n")
        monkeypatch.setattr(db, "BUNDLED_DB_ROOT", tmp_path / "bundled")
        results = db.db_setup("marker")
        assert results["marker"].startswith("materialized")
        assert "cpin" in results["marker"]
        assert (root / "D1_marker" / "default" / "marker_rules.yaml").is_file()
        assert (root / "D1_marker" / "cpin" / "marker_rules.yaml").is_file()

    def test_gtdbtk_already_ready(self, root: Path):
        _gtdbtk_db(root)
        assert db.db_setup("gtdbtk") == {"gtdbtk": "already ready"}

    def test_gtdbtk_invalid_source(self, root: Path, tmp_path: Path):
        bad = tmp_path / "not-gtdb"
        bad.mkdir()
        message = db.db_setup("gtdbtk", source=str(bad))["gtdbtk"]
        assert message.startswith("ERROR")

    def test_gtdbtk_existing_target_must_be_valid(self, root: Path, tmp_path: Path):
        source = _gtdb_data(tmp_path)
        target = root / "D5_gtdbtk" / "default"
        target.mkdir(parents=True)
        message = db.db_setup("gtdbtk", source=str(source))["gtdbtk"]
        assert "already exists" in message

    def test_gtdbtk_link_failure_is_reported(self, root: Path, tmp_path: Path, monkeypatch):
        source = _gtdb_data(tmp_path)

        def boom(self, target, target_is_directory=False):
            raise OSError("read-only")

        monkeypatch.setattr(Path, "symlink_to", boom)
        message = db.db_setup("gtdbtk", source=str(source))["gtdbtk"]
        assert message.startswith("ERROR: could not link")

    def test_check_gtdbtk_helper(self, root: Path):
        assert db._check_gtdbtk() is False
        _gtdbtk_db(root)
        assert db._check_gtdbtk() is True


def test_sourmash_rocksdb_layout_is_ready(root):
    default = root / "D4_sourmash" / "default"
    (default / "gtdb-k31.rocksdb").mkdir(parents=True)
    (default / "lineages.csv").write_text("a,b\n")
    assert db._check_sourmash() is True
    assert layout_valid("sourmash", default) is True
