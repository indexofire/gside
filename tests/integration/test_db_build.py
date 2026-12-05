"""Manifest build integration (real skani, download skipped, tiny fixture)."""

from __future__ import annotations

import shutil
import types
from pathlib import Path

import pytest

_REPO = Path(__file__).resolve().parents[2]
_ECOLI = _REPO / "data" / "db" / "D2_ani" / "genomes" / "GCF_000005845.2_ASM584v2_genomic.fna"

_has_skani = shutil.which("skani") is not None


@pytest.mark.skipif(not _has_skani, reason="skani not available")
@pytest.mark.skipif(not _ECOLI.is_file(), reason="panel genome missing")
class TestBuildFromManifest:
    def test_skip_download_builds_sketch(self, tmp_path, monkeypatch):
        import gside.db as dbmod
        from gside.db import _build_panel_from_manifest

        manifest = tmp_path / "manifests"
        manifest.mkdir()
        (manifest / "panel_accessions.tsv").write_text(
            "accession\torganism\nGCF_000005845.2\tEscherichia coli\n"
        )
        (manifest / "metadata.tsv").write_text("genome\tspecies\nA\tB\n")
        genomes = tmp_path / "dst" / "genomes"
        genomes.mkdir(parents=True)
        shutil.copy(_ECOLI, genomes / _ECOLI.name)
        monkeypatch.setattr(dbmod, "_MANIFEST_DIR", manifest)
        # NOTE: real skani resolves via PATH; datasets is stubbed because the
        # fixture genome is already present, so no download is attempted.
        import shutil as _shutil

        monkeypatch.setattr(
            dbmod,
            "which",
            lambda tool: _shutil.which(tool) if tool == "skani" else "/bin/datasets",
        )
        msg = _build_panel_from_manifest(tmp_path / "dst")
        assert msg.startswith("built from manifest: 1 genomes")
        assert (tmp_path / "dst" / "default" / "panel.sketch").exists()
        assert (tmp_path / "dst" / "default" / "metadata.tsv").is_file()


class TestBuildErrors:
    def test_no_genomes_after_download(self, tmp_path, monkeypatch):
        import subprocess

        import gside.db as dbmod

        manifest = tmp_path / "manifests"
        manifest.mkdir()
        (manifest / "panel_accessions.tsv").write_text("accession\nGCF_000005845.2\n")
        (manifest / "metadata.tsv").write_text("x\n")
        (tmp_path / "dst" / "genomes").mkdir(parents=True)
        monkeypatch.setattr(dbmod, "_MANIFEST_DIR", manifest)
        monkeypatch.setattr(dbmod, "which", lambda tool: "/bin/x")
        monkeypatch.setattr(
            subprocess,
            "run",
            lambda *a, **k: types.SimpleNamespace(returncode=0, stdout="", stderr=""),
        )
        assert dbmod._build_panel_from_manifest(tmp_path / "dst").startswith(
            "ERROR: no genome files"
        )

    def test_skani_failure(self, tmp_path, monkeypatch):
        import shutil
        import subprocess

        import gside.db as dbmod

        gsrc = (
            Path(__file__).resolve().parents[2]
            / "data"
            / "db"
            / "D2_ani"
            / "genomes"
            / "GCF_000005845.2_ASM584v2_genomic.fna"
        )
        if not gsrc.is_file():
            pytest.skip("genome missing")
        manifest = tmp_path / "manifests"
        manifest.mkdir()
        (manifest / "panel_accessions.tsv").write_text("accession\nGCF_000005845.2\n")
        (manifest / "metadata.tsv").write_text("x\n")
        genomes = tmp_path / "dst" / "genomes"
        genomes.mkdir(parents=True)
        shutil.copy(gsrc, genomes / gsrc.name)
        (tmp_path / "dst" / "panel.sketch").mkdir()
        monkeypatch.setattr(dbmod, "_MANIFEST_DIR", manifest)
        monkeypatch.setattr(dbmod, "which", lambda tool: "/bin/x")

        def fake_run(cmd, **kw):
            if "sketch" in cmd:
                return types.SimpleNamespace(returncode=1, stdout="", stderr="boom")
            return types.SimpleNamespace(returncode=0, stdout="", stderr="")

        monkeypatch.setattr(subprocess, "run", fake_run)
        assert dbmod._build_panel_from_manifest(tmp_path / "dst").startswith(
            "ERROR: skani sketch failed"
        )


@pytest.mark.skipif(shutil.which("sourmash") is None, reason="sourmash not available")
class TestBuildSourmashRocksdb:
    def test_tiny_zip_builds_index_and_sidecar(self, tmp_path):
        import random
        import subprocess

        from gside import db as dbmod
        from gside.db_registry import layout_valid
        from gside.engine.gseek_bridge import sourmash_gather

        default = tmp_path / "D4_sourmash" / "default"
        default.mkdir(parents=True)
        random.seed(7)
        sequence = "".join(random.choice("ACGT") for _ in range(120_000))
        fasta = tmp_path / "tiny.fa"
        fasta.write_text(f">tiny\n{sequence}\n", encoding="utf-8")
        subprocess.run(
            [
                "sourmash",
                "sketch",
                "dna",
                "-p",
                "k=31,scaled=1000",
                "-o",
                str(default / "gtdb-reps-k31.zip"),
                str(fasta),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        (default / "lineages.csv").write_text("ident,species\n", encoding="utf-8")

        message = dbmod._build_sourmash_rocksdb(default)
        assert message.startswith("built rocksdb index")
        assert (default / "gtdb-k31.rocksdb").is_dir()
        assert (default / "gtdb-k31.rocksdb.json").is_file()
        assert layout_valid("sourmash", default) is True

        rows = sourmash_gather(fasta, default / "gtdb-k31.rocksdb")
        assert rows
        assert rows[0]["name"]
