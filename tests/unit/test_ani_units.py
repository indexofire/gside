"""Pure unit tests for ani_identifier (gseek distance calls monkeypatched)."""

from __future__ import annotations

from pathlib import Path

import pytest

from gside.analysis import ani_identifier as ani
from gside.analysis.ani_identifier import (
    AniIdResult,
    _db_version,
    _load_taxa_map,
    _mash_species,
    identify_by_ani,
)
from gside.engine.types import AniHit


@pytest.fixture()
def taxadb(tmp_path):
    (tmp_path / "metadata.tsv").write_text(
        "genome\tspecies\nGCF_A\tEscherichia coli K12\nGCF_B\tVibrio cholerae\n"
    )
    (tmp_path / "mash.msh").write_bytes(b"")
    return tmp_path


class TestTaxaMap:
    def test_fixture_map(self, taxadb):
        assert _load_taxa_map(taxadb)["GCF_A"] == "Escherichia coli K12"

    def test_empty_dir(self, tmp_path):
        assert _load_taxa_map(tmp_path) == {}

    def test_malformed_lines_skipped(self, tmp_path):
        (tmp_path / "metadata.tsv").write_text("genome\tspecies\nlonelyline\nA\tB\textra\n")
        assert _load_taxa_map(tmp_path) == {"A": "B"}


class TestDbVersion:
    def _db_with_sibling_manifests(self, tmp_path):
        db_dir = tmp_path / "D2_ani"
        db_dir.mkdir()
        manifests = tmp_path / "manifests"
        manifests.mkdir()
        return db_dir, manifests

    def test_missing_manifest_is_unknown(self, tmp_path):
        db_dir, _ = self._db_with_sibling_manifests(tmp_path)
        assert _db_version(db_dir, "D2_ani") == "unknown"

    def test_bad_json_is_unknown(self, tmp_path):
        db_dir, manifests = self._db_with_sibling_manifests(tmp_path)
        (manifests / "D2_ani.json").write_text("{not json")
        assert _db_version(db_dir, "D2_ani") == "unknown"

    def test_checksum_truncated(self, tmp_path):
        db_dir, manifests = self._db_with_sibling_manifests(tmp_path)
        (manifests / "D2_ani.json").write_text('{"checksum": "abcdef123456"}')
        assert _db_version(db_dir, "D2_ani") == "abcdef12"


class TestMashNomenclature:
    def test_mash_legacy_ref_name_converts_to_current_ncbi(self):
        from gside.analysis import ani_identifier as ani

        result = ani._mash_result_from_rows(
            [("Haemophilus_parainfluenzae_GCF_016127215.1", 0.99)], {}
        )
        assert result["species"] == "Parahaemophilus_parainfluenzae"

    def test_bad_mode(self, tmp_path):
        with pytest.raises(ValueError, match="unsupported ANI mode"):
            identify_by_ani("x.fna", mode="wat", db_dir=tmp_path)

    def test_mash_species_passthrough(self):
        assert _mash_species("GCF_X") == "GCF_X"

    def test_to_dict_shape(self):
        d = AniIdResult(method="panel", database={"name": "D2_ani"}, result={"a": 1}).to_dict()
        assert d["analysis_type"] == "species_identification"
        assert d["result"] == {"a": 1}


def _skani_hit(ref="GCF_A", ani=99.0, af=0.9):
    return AniHit(ref=ref, ani=ani, aligned_fraction=af)


class TestPanelThresholds:
    def test_high(self, monkeypatch, taxadb):
        monkeypatch.setattr(ani, "_skani_search", lambda q, d, threads=4: [_skani_hit(ani=99.0)])
        r = identify_by_ani("q.fna", mode="ani", db_dir=taxadb).result
        assert (r["species"], r["confidence"]) == ("Escherichia_coli", "high")
        assert r["strain"] == "K12"
        assert r["species_raw"] == "Escherichia coli K12"

    def test_medium_band(self, monkeypatch, taxadb):
        monkeypatch.setattr(ani, "_skani_search", lambda q, d, threads=4: [_skani_hit(ani=94.0)])
        r = identify_by_ani("q.fna", mode="ani", db_dir=taxadb).result
        assert r["confidence"] == "medium"

    def test_low_af_rejects(self, monkeypatch, taxadb):
        monkeypatch.setattr(
            ani, "_skani_search", lambda q, d, threads=4: [_skani_hit(ani=99.0, af=0.5)]
        )
        r = identify_by_ani("q.fna", mode="ani", db_dir=taxadb).result
        assert (r["species"], r["confidence"]) == ("Unknown", "low")

    def test_below_medium(self, monkeypatch, taxadb):
        monkeypatch.setattr(ani, "_skani_search", lambda q, d, threads=4: [_skani_hit(ani=90.0)])
        assert identify_by_ani("q.fna", mode="ani", db_dir=taxadb).result["species"] == "Unknown"

    def test_no_hits(self, monkeypatch, taxadb):
        monkeypatch.setattr(ani, "_skani_search", lambda q, d, threads=4: [])
        r = identify_by_ani("q.fna", mode="ani", db_dir=taxadb).result
        assert r["species"] == "Unknown" and r["ani"] is None

    def test_full_path_ref_still_maps_to_species(self, monkeypatch, taxadb):
        monkeypatch.setattr(
            ani,
            "_skani_search",
            lambda q, d, threads=4: [_skani_hit(ref="/db/GCF_A_genomic.fna")],
        )
        r = identify_by_ani("q.fna", mode="ani", db_dir=taxadb).result
        assert r["species"] == "Escherichia_coli"
        assert r["species_raw"] == "Escherichia coli K12"

    def test_ref_with_genomic_suffix_maps(self, monkeypatch, taxadb):
        monkeypatch.setattr(
            ani,
            "_skani_search",
            lambda q, d, threads=4: [_skani_hit(ref="GCF_A_genomic.fna")],
        )
        r = identify_by_ani("q.fna", mode="ani", db_dir=taxadb).result
        assert r["species"] == "Escherichia_coli"

    def test_unmapped_ref_is_unknown_not_accession(self, monkeypatch, taxadb):
        monkeypatch.setattr(
            ani, "_skani_search", lambda q, d, threads=4: [_skani_hit(ref="GCF_ZZ")]
        )
        r = identify_by_ani("q.fna", mode="ani", db_dir=taxadb).result
        assert r["species"] == "Unknown"
        assert r["top_hits"][0]["genome"] == "GCF_ZZ"
        assert r["top_hits"][0]["species"] == "Unknown"


class TestMashThresholds:
    def test_high(self, monkeypatch, taxadb):
        monkeypatch.setattr(ani, "_mash_dist", lambda q, m, threads=4: [("GCF_A", 0.99)])
        r = identify_by_ani("q.fna", mode="mash", db_dir=taxadb).result
        assert (r["species"], r["confidence"]) == ("Escherichia_coli", "high")
        assert r["strain"] == "K12"

    def test_medium_band(self, monkeypatch, taxadb):
        monkeypatch.setattr(ani, "_mash_dist", lambda q, m, threads=4: [("GCF_A", 0.95)])
        r = identify_by_ani("q.fna", mode="mash", db_dir=taxadb).result
        assert r["confidence"] == "medium"

    def test_low(self, monkeypatch, taxadb):
        monkeypatch.setattr(ani, "_mash_dist", lambda q, m, threads=4: [("GCF_A", 0.5)])
        r = identify_by_ani("q.fna", mode="mash", db_dir=taxadb).result
        assert r["confidence"] == "low"

    def test_empty(self, monkeypatch, taxadb):
        monkeypatch.setattr(ani, "_mash_dist", lambda q, m, threads=4: [])
        r = identify_by_ani("q.fna", mode="mash", db_dir=taxadb).result
        assert r["species"] == "Unknown"


class TestMashFailures:
    def test_missing_db_raises_with_setup_hint(self, tmp_path):
        with pytest.raises(RuntimeError, match="gside db setup -d mash"):
            identify_by_ani("q.fna", mode="mash", db_dir=tmp_path)


class TestMashReads:
    def test_fastq_uses_read_sketching(self, monkeypatch, taxadb):
        calls: list[str] = []

        def fake_reads(reads, msh, threads=4):
            calls.append("reads")
            return [("GCF_A", 0.99)]

        def fake_assembly(query, msh, threads=4):
            calls.append("assembly")
            return [("GCF_A", 0.99)]

        monkeypatch.setattr(ani, "_mash_dist_reads", fake_reads)
        monkeypatch.setattr(ani, "_mash_dist", fake_assembly)
        r = identify_by_ani("reads.fq", mode="mash", db_dir=taxadb).result
        assert calls == ["reads"]
        assert r["species"] == "Escherichia_coli"

    def test_fasta_uses_direct_dist(self, monkeypatch, taxadb):
        calls: list[str] = []
        monkeypatch.setattr(
            ani, "_mash_dist", lambda q, m, threads=4: calls.append("assembly") or [("GCF_A", 0.99)]
        )
        identify_by_ani("g.fna", mode="mash", db_dir=taxadb)
        assert calls == ["assembly"]


def test_mash_dist_uses_gseek(monkeypatch):
    from gside.engine import gseek_bridge
    from gside.engine.types import KmerDistance

    monkeypatch.setattr(
        gseek_bridge,
        "mash_distance",
        lambda query, msh, *, threads, max_distance: [
            KmerDistance("q", "GCF_1", 0.01, 0.0, 990, 1000)
        ],
    )
    assert ani._mash_dist("q.fna", Path("db.msh"), threads=2) == [("GCF_1", 0.99)]


def test_mash_dist_reads_uses_gseek(monkeypatch):
    from gside.engine import gseek_bridge
    from gside.engine.types import KmerDistance

    monkeypatch.setattr(
        gseek_bridge,
        "mash_distance_reads",
        lambda reads, msh, *, threads, max_distance: [
            KmerDistance("q", "GCF_1", 0.02, 0.0, 980, 1000)
        ],
    )
    assert ani._mash_dist_reads("reads.fq", Path("db.msh"), threads=2) == [("GCF_1", 0.98)]


def test_skani_search_uses_gseek(monkeypatch):
    from gside.engine import gseek_bridge
    from gside.engine.types import AniHit

    monkeypatch.setattr(
        gseek_bridge,
        "skani_search",
        lambda query, db, *, threads: [AniHit("GCF_1", 98.0, 85.0)],
    )
    hits = ani._skani_search("q.fna", Path("panel.sketch"), threads=2)
    assert hits[0].ref == "GCF_1"


def test_panel_tie_breaks_by_ref(monkeypatch, taxadb):
    from gside.engine.types import AniHit

    monkeypatch.setattr(
        ani,
        "_skani_search",
        lambda q, d, threads=4: [AniHit("B", 99.0, 90.0), AniHit("A", 99.0, 90.0)],
    )
    result = identify_by_ani("q.fna", mode="ani", db_dir=taxadb).result
    assert [hit["genome"] for hit in result["top_hits"][:2]] == ["A", "B"]


def test_mash_tie_breaks_by_ref(monkeypatch, taxadb):
    monkeypatch.setattr(
        ani,
        "_mash_dist",
        lambda q, m, threads=4: [("B", 0.99), ("A", 0.99)],
    )
    result = identify_by_ani("q.fna", mode="mash", db_dir=taxadb).result
    assert [hit["genome"] for hit in result["top_hits"][:2]] == ["A", "B"]


class TestAniConfidence:
    def test_bands(self):
        from gside.analysis._thresholds import ani_confidence

        assert ani_confidence(95.0) == "high"
        assert ani_confidence(93.0) == "medium"
        assert ani_confidence(91.0) == "low"

    @pytest.mark.parametrize("mode", ["panel", "mash_refseq"])
    def test_legacy_mode_aliases_rejected(self, tmp_path, mode):
        with pytest.raises(ValueError, match="unsupported ANI mode"):
            identify_by_ani("x.fna", mode=mode, db_dir=tmp_path)


class TestMainGuards:
    def test_main_json_and_text(self, monkeypatch, capsys, tmp_path):
        import gside.analysis.ani_identifier as ani_mod

        genome = tmp_path / "g.fna"
        genome.write_text(">c1\nACGT\n")
        monkeypatch.setattr(
            ani_mod,
            "identify_by_ani",
            lambda c, mode, db_dir=None, threads=4, dbs=None: ani.AniIdResult(
                method=mode,
                database={"name": "D2_ani"},
                result={
                    "species": "Escherichia_coli",
                    "confidence": "high",
                    "top_hits": [{"genome": "GCF_A", "ani": 99.5}],
                },
            ),
        )
        monkeypatch.setattr("sys.argv", ["ani", str(genome), "--mode", "ani", "--json"])
        ani_mod.main()
        assert "Escherichia_coli" in capsys.readouterr().out

        monkeypatch.setattr("sys.argv", ["ani", str(genome), "--mode", "ani"])
        ani_mod.main()
        out = capsys.readouterr().out
        assert "via ani" in out
        assert "GCF_A: 99.5" in out


def test_default_base_uses_tier_default_when_present(tmp_path, monkeypatch):
    candidate = tmp_path / "D2_ani" / "default"
    candidate.mkdir(parents=True)
    monkeypatch.setattr("gside.db_registry.default_db_dir", lambda mode, root=None: candidate)
    assert ani._default_base(tmp_path, "ani") == candidate
