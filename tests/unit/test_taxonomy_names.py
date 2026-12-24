"""GTDB → NCBI taxon-name conversion for unified species labels."""

from __future__ import annotations

import pytest

from gside.analysis import taxonomy_names
from gside.analysis.taxonomy_names import (
    _load_map,
    gtdb_release_from_version,
    gtdb_to_ncbi_species,
)


class TestReleaseDetection:
    @pytest.mark.parametrize(
        ("version", "expected"),
        [("RS226", "r226"), ("R226", "r226"), ("R232", "r232"), ("r232", "r232")],
    )
    def test_release_aliases(self, version, expected):
        assert gtdb_release_from_version(version) == expected

    @pytest.mark.parametrize("version", [None, "", "unknown", "R220"])
    def test_unknown_release_is_none(self, version):
        assert gtdb_release_from_version(version) is None


class TestGtdbToNcbi:
    @pytest.mark.parametrize("release", ["r226", "r232", None])
    def test_sarcina_perfringens_to_clostridium_perfringens(self, release):
        assert (
            gtdb_to_ncbi_species("s__Sarcina perfringens", release=release)
            == "Clostridium_perfringens"
        )

    def test_species_suffix_variant_maps_to_same_ncbi_species(self):
        assert (
            gtdb_to_ncbi_species("Sarcina perfringens_A", release="r232")
            == "Clostridium_perfringens"
        )

    def test_burkholderia_mallei_to_pseudomallei(self):
        assert (
            gtdb_to_ncbi_species("s__Burkholderia mallei", release="r232")
            == "Burkholderia_pseudomallei"
        )

    def test_mycobacterium_abscessus_to_mycobacteroides(self):
        assert (
            gtdb_to_ncbi_species("s__Mycobacterium abscessus", release="r232")
            == "Mycobacteroides_abscessus"
        )

    def test_gtdb_disambiguation_suffix_is_removed(self):
        assert (
            gtdb_to_ncbi_species("s__Campylobacter_D jejuni", release="r232")
            == "Campylobacter_jejuni"
        )
        assert (
            gtdb_to_ncbi_species("s__Bacillus_A anthracis", release="r232") == "Bacillus_anthracis"
        )

    def test_current_ncbi_rename_is_applied_to_converted_species(self):
        assert (
            gtdb_to_ncbi_species("s__Haemophilus_D parainfluenzae", release="r232")
            == "Parahaemophilus_parainfluenzae"
        )

    def test_already_current_ncbi_species_stays(self):
        assert (
            gtdb_to_ncbi_species("s__Mycoplasmoides pneumoniae", release="r226")
            == "Mycoplasmoides_pneumoniae"
        )
        assert (
            gtdb_to_ncbi_species("s__Klebsiella ornithinolytica", release="r232")
            == "Klebsiella_ornithinolytica"
        )

    def test_candidatus_target_is_normalized(self):
        assert (
            gtdb_to_ncbi_species("s__Candidatus Fervidibacter sacchari", release="r232")
            == "Fervidibacter_sacchari"
        )

    def test_placeholder_species_is_unknown(self):
        assert gtdb_to_ncbi_species("s__Dongia_A sp036004205", release="r232") == "Unknown"

    def test_unknown_input_is_unknown(self):
        assert gtdb_to_ncbi_species("Unknown", release="r232") == "Unknown"

    def test_empty_input_is_unknown(self):
        assert gtdb_to_ncbi_species("", release="r232") == "Unknown"

    def test_full_lineage_uses_last_species_rank(self):
        lineage = "d__Bacteria;p__Bacillota;g__Sarcina;s__Sarcina perfringens"
        assert gtdb_to_ncbi_species(lineage, release="r232") == "Clostridium_perfringens"

    def test_malformed_map_line_is_ignored(self, tmp_path, monkeypatch):
        (tmp_path / "gtdb_ncbi_r226_species.tsv").write_text(
            "Sarcina perfringens\tClostridium perfringens\nmalformed\n"
        )
        _load_map.cache_clear()
        monkeypatch.setattr(taxonomy_names, "_DATA_DIR", tmp_path)
        try:
            loaded = _load_map("r226")
        finally:
            _load_map.cache_clear()
        assert loaded == {"Sarcina perfringens": "Clostridium perfringens"}
