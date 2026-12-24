"""Pure unit tests for sourmash_identifier (gseek gather monkeypatched)."""

from __future__ import annotations

from pathlib import Path

import pytest

from gside.analysis import sourmash_identifier as sm
from gside.analysis.sourmash_identifier import (
    SourmashIdResult,
    _db_version,
    _lineage_map,
    identify_by_sourmash,
)


def _seed_db(db_dir: Path) -> None:
    (db_dir / "gtdb-reps-k31.zip").write_bytes(b"x")
    (db_dir / "lineages.csv").write_text("ident,species\nGCF_A,s__Vibrio parahaemolyticus\n")


def _gather_rows(*rows: tuple[str, str, str]) -> list[dict[str, str]]:
    return [
        {"name": name, "f_unique_weighted": fuw, "average_containment_ani": ani}
        for name, fuw, ani in rows
    ]


class TestLineageMap:
    def test_last_rank_wins(self, tmp_path):
        lin = tmp_path / "lineages.csv"
        lin.write_text(
            "GCF_A,d__Bacteria;p__Proteobacteria;c__Gamma;s__Vibrio parahaemolyticus\nshort\n"
        )
        assert _lineage_map(lin) == {"GCF_A": "s__Vibrio parahaemolyticus"}

    def test_missing_file(self, tmp_path):
        assert _lineage_map(tmp_path / "nope.csv") == {}


class TestDbVersion:
    def test_default_rs226(self, tmp_path):
        assert _db_version(tmp_path / "D4_sourmash") == "RS226"

    def test_checksum(self, tmp_path):
        (tmp_path / "D4_sourmash").mkdir()
        manifests = tmp_path / "manifests"
        manifests.mkdir()
        (manifests / "D4_sourmash.json").write_text('{"checksum": "abcdef123456"}')
        assert _db_version(tmp_path / "D4_sourmash") == "abcdef12"


class TestToDict:
    def test_shape(self):
        d = SourmashIdResult(
            method="sourmash", database={"name": "D4_sourmash"}, result={"a": 1}
        ).to_dict()
        assert d["analysis_type"] == "species_identification"
        assert d["result"] == {"a": 1}


def _partition(*members):
    """members: (species, f_unique_weighted, ani_percent)"""
    return [
        {"species": species, "f_unique_weighted": fuw, "ani": ani} for species, fuw, ani in members
    ]


class TestConfidence:
    def test_high(self, monkeypatch, tmp_path):
        monkeypatch.setattr(sm, "_gather_and_tax", lambda c, b: _partition(("Vp", 0.95, 99.0)))
        r = identify_by_sourmash("q.fna", db_dir=tmp_path).result
        assert (r["species"], r["confidence"]) == ("Vp", "high")
        assert r["ani"] == 99.0
        assert r["flags"] == []

    def test_medium_ani_band(self, monkeypatch, tmp_path):
        monkeypatch.setattr(sm, "_gather_and_tax", lambda c, b: _partition(("Vp", 0.8, 94.0)))
        assert identify_by_sourmash("q.fna", db_dir=tmp_path).result["confidence"] == "medium"

    def test_low_ani_is_unknown(self, monkeypatch, tmp_path):
        monkeypatch.setattr(sm, "_gather_and_tax", lambda c, b: _partition(("Vp", 0.95, 90.0)))
        r = identify_by_sourmash("q.fna", db_dir=tmp_path).result
        assert (r["species"], r["confidence"]) == ("Unknown", "low")

    def test_mixture_flag_blocks_high(self, monkeypatch, tmp_path):
        monkeypatch.setattr(
            sm,
            "_gather_and_tax",
            lambda c, b: _partition(("Vp", 0.95, 99.0), ("Vc", 0.20, 98.0)),
        )
        r = identify_by_sourmash("q.fna", db_dir=tmp_path).result
        assert r["flags"] == ["possible_mixture"]
        assert r["confidence"] == "medium"

    def test_second_strain_below_mixture_threshold(self, monkeypatch, tmp_path):
        monkeypatch.setattr(
            sm,
            "_gather_and_tax",
            lambda c, b: _partition(("Vp", 0.95, 99.0), ("Vp2", 0.05, 98.0)),
        )
        r = identify_by_sourmash("q.fna", db_dir=tmp_path).result
        assert r["flags"] == []
        assert r["confidence"] == "high"

    def test_same_species_strains_are_not_a_mixture(self, monkeypatch, tmp_path):
        monkeypatch.setattr(
            sm,
            "_gather_and_tax",
            lambda c, b: _partition(
                ("s__Escherichia coli", 0.6, 98.0), ("s__Escherichia coli", 0.2, 97.0)
            ),
        )
        r = identify_by_sourmash("q.fna", db_dir=tmp_path).result
        assert r["flags"] == []
        assert r["confidence"] == "high"

    def test_distinct_species_set_the_mixture_flag(self, monkeypatch, tmp_path):
        monkeypatch.setattr(
            sm,
            "_gather_and_tax",
            lambda c, b: _partition(
                ("s__Escherichia coli", 0.6, 98.0), ("s__Shigella flexneri", 0.2, 97.0)
            ),
        )
        r = identify_by_sourmash("q.fna", db_dir=tmp_path).result
        assert r["flags"] == ["possible_mixture"]
        assert r["confidence"] == "medium"

    def test_missing_ani_column_falls_back_to_fraction(self, monkeypatch, tmp_path):
        monkeypatch.setattr(sm, "_gather_and_tax", lambda c, b: _partition(("Vp", 0.95, 0.0)))
        r = identify_by_sourmash("q.fna", db_dir=tmp_path).result
        assert (r["species"], r["confidence"]) == ("Vp", "high")
        assert r["ani"] is None

    def test_low_empty(self, monkeypatch, tmp_path):
        monkeypatch.setattr(sm, "_gather_and_tax", lambda c, b: [])
        r = identify_by_sourmash("q.fna", db_dir=tmp_path).result
        assert (r["species"], r["confidence"]) == ("Unknown", "low")
        assert r["ani"] is None

    def test_reports_ncbi_species_names(self, monkeypatch, tmp_path):
        monkeypatch.setattr(
            sm, "_gather_and_tax", lambda c, b: _partition(("s__Sarcina perfringens", 0.95, 99.0))
        )
        r = identify_by_sourmash("q.fna", db_dir=tmp_path).result
        assert r["species"] == "Clostridium_perfringens"
        assert r["species_raw"] == "s__Sarcina perfringens"
        assert r["gather_partition"][0]["species"] == "Clostridium_perfringens"

    def test_converts_burkholderia_mallei_to_ncbi_species(self, monkeypatch, tmp_path):
        monkeypatch.setattr(
            sm, "_gather_and_tax", lambda c, b: _partition(("s__Burkholderia mallei", 0.95, 99.0))
        )
        r = identify_by_sourmash("q.fna", db_dir=tmp_path).result
        assert r["species"] == "Burkholderia_pseudomallei"
        assert r["species_raw"] == "s__Burkholderia mallei"


class TestGatherAndTax:
    def test_gather_rows_are_mapped_to_taxa(self, tmp_path, monkeypatch):
        _seed_db(tmp_path)
        monkeypatch.setattr(
            "gside.engine.gseek_bridge.sourmash_gather",
            lambda files, db_zip: _gather_rows(("GCF_A Vibrio parahaemolyticus", "0.9", "0.99")),
        )
        out = sm._gather_and_tax("q.fna", tmp_path)
        assert out == [
            {
                "species": "s__Vibrio parahaemolyticus",
                "f_unique_weighted": 0.9,
                "ani": 99.0,
            }
        ]

    def test_missing_db_files(self, tmp_path):
        with pytest.raises(RuntimeError, match="not found"):
            sm._gather_and_tax("q.fna", tmp_path)

    def test_no_match_is_empty(self, tmp_path, monkeypatch):
        _seed_db(tmp_path)
        monkeypatch.setattr("gside.engine.gseek_bridge.sourmash_gather", lambda files, db_zip: [])
        assert sm._gather_and_tax("q.fna", tmp_path) == []

    def test_bad_fuw_is_zero(self, tmp_path, monkeypatch):
        _seed_db(tmp_path)
        monkeypatch.setattr(
            "gside.engine.gseek_bridge.sourmash_gather",
            lambda files, db_zip: _gather_rows(
                ("GCF_A Vibrio parahaemolyticus", "notanum", "0.99")
            ),
        )
        out = sm._gather_and_tax("q.fna", tmp_path)
        assert out[0] == {
            "species": "s__Vibrio parahaemolyticus",
            "f_unique_weighted": 0.0,
            "ani": 99.0,
        }

    def test_bad_json_version(self, tmp_path):
        (tmp_path / "D4_sourmash").mkdir()
        manifests = tmp_path / "manifests"
        manifests.mkdir()
        (manifests / "D4_sourmash.json").write_text("{not json")
        assert _db_version(tmp_path / "D4_sourmash") == "RS226"


class TestGatherErrors:
    def test_bridge_error_propagates(self, tmp_path, monkeypatch):
        _seed_db(tmp_path)
        monkeypatch.setattr(
            "gside.engine.gseek_bridge.sourmash_gather",
            lambda *args, **kwargs: (_ for _ in ()).throw(RuntimeError("bad reference")),
        )
        with pytest.raises(RuntimeError, match="bad reference"):
            sm._gather_and_tax("q.fna", tmp_path)

    def test_binary_absence_propagates(self, tmp_path, monkeypatch):
        _seed_db(tmp_path)
        monkeypatch.setattr(
            "gside.engine.gseek_bridge.sourmash_gather",
            lambda *args, **kwargs: (_ for _ in ()).throw(FileNotFoundError("sourmash")),
        )
        with pytest.raises(FileNotFoundError):
            identify_by_sourmash("q.fna", db_dir=tmp_path)


def test_gather_handles_multiple_files(tmp_path, monkeypatch):
    db = tmp_path / "D4_sourmash"
    db.mkdir()
    _seed_db(db)
    seen = {}

    def fake_gather(files, db_zip):
        seen["files"] = files
        return _gather_rows(("GCF_A Vibrio parahaemolyticus", "0.1", "0.0"))

    monkeypatch.setattr("gside.engine.gseek_bridge.sourmash_gather", fake_gather)
    rows = sm._gather_and_tax(["a.fna", "b.fna"], db)
    assert seen["files"] == ["a.fna", "b.fna"]
    assert rows[0]["species"] == "s__Vibrio parahaemolyticus"


def test_confidence_falls_back_to_medium_fraction():
    assert sm._confidence(0.0, 0.8) is sm.Confidence.MEDIUM


def test_gather_prefers_rocksdb_reference(tmp_path, monkeypatch):
    _seed_db(tmp_path)
    (tmp_path / "gtdb-k31.rocksdb").mkdir()
    seen = {}

    def fake_gather(files, db_zip):
        seen["reference"] = db_zip
        return _gather_rows(("GCF_A Vibrio parahaemolyticus", "0.9", "0.99"))

    monkeypatch.setattr("gside.engine.gseek_bridge.sourmash_gather", fake_gather)
    sm._gather_and_tax("q.fna", tmp_path)
    assert seen["reference"] == tmp_path / "gtdb-k31.rocksdb"


def test_gather_falls_back_to_zip_reference(tmp_path, monkeypatch):
    _seed_db(tmp_path)
    seen = {}
    monkeypatch.setattr(
        "gside.engine.gseek_bridge.sourmash_gather",
        lambda files, db_zip: seen.update(reference=db_zip) or [],
    )
    sm._gather_and_tax("q.fna", tmp_path)
    assert seen["reference"] == tmp_path / "gtdb-reps-k31.zip"


def test_reference_helper_reports_both_formats(tmp_path):
    with pytest.raises(RuntimeError, match="gtdb-k31.rocksdb"):
        sm._sourmash_reference(tmp_path)


def test_gather_requires_lineages_even_with_rocksdb(tmp_path, monkeypatch):
    (tmp_path / "gtdb-k31.rocksdb").mkdir()
    with pytest.raises(RuntimeError, match="lineages"):
        sm._gather_and_tax("q.fna", tmp_path)
