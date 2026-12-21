"""Offline unit tests for gside/db.py (tmp_path + monkeypatch, no network)."""

from __future__ import annotations

import gzip
import hashlib
import io
import json
import shutil
import tarfile
from pathlib import Path

import pytest

from gside import db
from gside.db import (
    _build_panel_from_manifest,
    _check_ani,
    _check_mash,
    _copy_from_source,
    _download_mash_zenodo,
    _try_download_panel_release,
    db_setup,
    db_status,
    run_db_command,
)


@pytest.fixture()
def root(monkeypatch, tmp_path):
    monkeypatch.setattr(db, "SPECIES_DB_DIR", tmp_path / "db")
    monkeypatch.setattr(db, "BUNDLED_DB_ROOT", tmp_path / "no-bundle")
    return tmp_path / "db"


def _touch(path: str | Path) -> Path:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(b"x")
    return p


class TestStatus:
    def test_empty_all_not_ready(self, root):
        status = db_status()
        assert set(status) == {
            "marker",
            "ani",
            "mash",
            "sourmash",
            "gtdbtk",
        }
        assert [status[k]["layer"] for k in ("marker", "ani", "mash")] == [
            "marker",
            "ani",
            "mash",
        ]
        assert not any(v["ready"] for v in status.values())

    def test_ready_branches(self, root):
        _touch(root / "D1_marker" / "default" / "markers.fasta")
        _touch(root / "D2_ani" / "default" / "panel.sketch" / "sketches.db")
        _touch(root / "D3_mash" / "default" / "payload.bin")
        _touch(root / "D4_sourmash" / "default" / "gtdb-reps-k31.zip")
        _touch(root / "D4_sourmash" / "default" / "lineages.csv")
        gtdb = root / "gtdb"
        (gtdb / "taxonomy").mkdir(parents=True)
        (gtdb / "markers").mkdir()
        gtdbtk = root / "D5_gtdbtk" / "default"
        gtdbtk.mkdir(parents=True)
        (gtdbtk / "metadata.yaml").write_text(f"data_path: {gtdb}\n")
        status = db_status()
        assert all(v["ready"] for v in status.values())

    def test_panel_sketch_as_file(self, root):
        _touch(root / "D2_ani" / "default" / "panel.sketch")
        assert _check_ani()

    def test_panel_sketch_skani_04_layout(self, root):
        """skani 0.4 renamed the database files to sketches.db2 / index.db2."""
        _touch(root / "D2_ani" / "default" / "panel.sketch" / "sketches.db2")
        assert _check_ani()

    def test_mash_msh(self, root):
        _touch(root / "D3_mash" / "default" / "mash.msh")
        assert _check_mash()


class TestSetupTiers:
    def test_marker_ships_with_repo(self, root, tmp_path, monkeypatch):
        bundled = tmp_path / "bundled" / "D1_marker" / "default"
        bundled.mkdir(parents=True)
        (bundled / "markers.fasta").write_text(">gside|db=t|gene=g1|acc=x|func=primary\nACGT\n")
        (bundled / "marker_rules.yaml").write_text("rules:\n- species: X\n  genes: [g1]\n")
        monkeypatch.setattr(db, "BUNDLED_DB_ROOT", tmp_path / "bundled")
        result = db_setup("marker")
        assert result["marker"].startswith("materialized")

    def test_unknown_tier(self):
        with pytest.raises(ValueError, match="unknown layer"):
            db_setup("wat")

    def test_already_ready(self, root):
        _touch(root / "D2_ani" / "default" / "panel.sketch" / "sketches.db")
        _touch(root / "D3_mash" / "default" / "mash.msh")
        assert db_setup("ani") == {"ani": "already ready"}
        assert db_setup("mash") == {"mash": "already ready"}

    def test_all_tier_covers_ani_and_mash(self, root):
        _touch(root / "D2_ani" / "default" / "panel.sketch" / "sketches.db")
        _touch(root / "D3_mash" / "default" / "mash.msh")
        assert db_setup("all") == {"ani": "already ready", "mash": "already ready"}


class TestCopyFromSource:
    def test_copy_exact_dir(self, root, tmp_path):
        src = tmp_path / "D3_mash"
        _touch(src / "mash.msh")
        assert _copy_from_source(str(src), "D3_mash") == f"copied from {src}"
        assert (root / "D3_mash" / "default" / "mash.msh").is_file()

    def test_copy_parent_appends_name(self, root, tmp_path):
        _touch(tmp_path / "D2_ani" / "panel.sketch" / "sketches.db")
        assert _copy_from_source(str(tmp_path), "D2_ani").startswith("copied from")
        assert (root / "D2_ani" / "default" / "panel.sketch" / "sketches.db").is_file()

    def test_missing_source(self, root, tmp_path):
        msg = _copy_from_source(str(tmp_path / "nope"), "D2_ani")
        assert msg.startswith("ERROR: source not found")


def _write_gz(path: Path, payload: bytes = b"fake-sketch") -> None:
    with gzip.open(path, "wb") as fh:
        fh.write(payload)


class TestMashDownload:
    def test_md5_mismatch_cleans_up(self, root, monkeypatch, tmp_path):
        dst = root / "D3_mash"
        dst.mkdir(parents=True)

        def fake_download(url, dst):
            _write_gz(Path(dst), b"junk")

        monkeypatch.setattr(db, "_download_file", fake_download)
        msg = _download_mash_zenodo(dst)
        assert msg.startswith("ERROR: MD5 mismatch")
        assert not (root / "D3_mash" / "mash.msh.gz").exists()

    def test_happy_path(self, root, monkeypatch, tmp_path):
        dst = root / "D3_mash"
        dst.mkdir(parents=True)
        buf = io.BytesIO()
        with gzip.open(buf, "wb") as fh:
            fh.write(b"fake-sketch-bytes")
        gz_bytes = buf.getvalue()

        def fake_download(url, dst):
            Path(dst).write_bytes(gz_bytes)

        monkeypatch.setattr(db, "_download_file", fake_download)
        monkeypatch.setattr(db, "MASH_MD5", hashlib.md5(gz_bytes).hexdigest())
        msg = _download_mash_zenodo(dst)
        assert msg == "downloaded from Zenodo (community sketch)"
        assert (dst / "default" / "mash.msh").read_bytes() == b"fake-sketch-bytes"

    def test_network_failure(self, root, monkeypatch):
        def boom(url, dst):
            raise OSError("offline")

        monkeypatch.setattr(db, "_download_file", boom)
        assert _download_mash_zenodo(root / "D3_mash").startswith("ERROR: Zenodo")


def _write_tar(path: Path, names: list[str]) -> None:
    with tarfile.open(path, "w:gz") as tf:
        for name in names:
            info = tarfile.TarInfo(name)
            info.size = 1
            tf.addfile(info, io.BytesIO(b"x"))


class TestPanelRelease:
    def test_valid_tarball(self, root, monkeypatch, tmp_path):
        dst = root / "D2_ani"
        dst.mkdir(parents=True)

        def fake_download(url, dst):
            _write_tar(Path(dst), ["panel.sketch/sketches.db"])

        monkeypatch.setattr(db, "_download_file", fake_download)
        monkeypatch.setattr(db, "PANEL_SHA256", "")
        msg = _try_download_panel_release(dst)
        assert msg == "downloaded from GitHub Release (pre-built sketch)"

    def test_invalid_tarball(self, root, monkeypatch):
        dst = root / "D2_ani"
        dst.mkdir(parents=True)

        def fake_download(url, dst):
            _write_tar(Path(dst), ["other/file.txt"])

        monkeypatch.setattr(db, "_download_file", fake_download)
        monkeypatch.setattr(db, "PANEL_SHA256", "")
        msg = _try_download_panel_release(dst)
        assert msg.startswith("ERROR: downloaded archive did not contain")

    def test_download_failure_returns_none(self, root, monkeypatch):
        def boom(url, dst):
            raise OSError("offline")

        monkeypatch.setattr(db, "_download_file", boom)
        assert _try_download_panel_release(root / "D2_ani") is None


class TestBuildFromManifest:
    def test_missing_manifest(self, monkeypatch, tmp_path):
        monkeypatch.setattr(db, "_MANIFEST_DIR", tmp_path / "empty")
        assert _build_panel_from_manifest(tmp_path / "dst").startswith(
            "ERROR: panel manifest not found"
        )

    def test_missing_datasets_cli(self, monkeypatch, tmp_path):
        manifest = tmp_path / "manifests"
        manifest.mkdir()
        (manifest / "panel_accessions.tsv").write_text("accession\n")
        (manifest / "metadata.tsv").write_text("x\n")
        monkeypatch.setattr(db, "_MANIFEST_DIR", manifest)
        monkeypatch.setattr(db, "which", lambda tool: None)
        assert _build_panel_from_manifest(tmp_path / "dst").startswith(
            "ERROR: NCBI datasets CLI not found"
        )

    def test_missing_skani(self, monkeypatch, tmp_path):
        manifest = tmp_path / "manifests"
        manifest.mkdir()
        (manifest / "panel_accessions.tsv").write_text("accession\n")
        (manifest / "metadata.tsv").write_text("x\n")
        monkeypatch.setattr(db, "_MANIFEST_DIR", manifest)
        monkeypatch.setattr(
            db, "which", lambda tool: "/bin/datasets" if tool == "datasets" else None
        )
        assert _build_panel_from_manifest(tmp_path / "dst").startswith("ERROR: skani not found")


class TestRunDbCommand:
    def test_status_and_list(self, root, capsys):
        assert run_db_command(["status"]) == 0
        assert run_db_command(["list"]) == 0
        assert "D3_mash" in capsys.readouterr().out

    def test_unknown_subcommand(self):
        assert run_db_command(["wat"]) == 1

    def test_setup_error_propagates_exit_1(self, monkeypatch):
        monkeypatch.setattr(
            db, "db_setup", lambda tier, source="", index_format="zip": {"x": "ERROR: boom"}
        )
        assert run_db_command(["setup", "panel"]) == 1

    def test_setup_ok(self, root):
        _touch(root / "D2_ani" / "default" / "panel.sketch" / "sketches.db")
        assert run_db_command(["setup", "panel"]) == 0


class TestSourmashTier:
    def test_already_ready(self, root):
        _touch(root / "D4_sourmash" / "default" / "gtdb-reps-k31.zip")
        _touch(root / "D4_sourmash" / "default" / "lineages.csv")
        assert db_setup("sourmash") == {"sourmash": "already ready"}

    def test_status_row(self, root):
        _touch(root / "D4_sourmash" / "default" / "gtdb-reps-k31.zip")
        _touch(root / "D4_sourmash" / "default" / "lineages.csv")
        assert db_status()["sourmash"]["ready"]

    def test_download_failure(self, root, monkeypatch):
        def boom(url, dst):
            raise OSError("offline")

        monkeypatch.setattr(db, "_download_file", boom)
        msg = db_setup("sourmash")["sourmash"]
        assert msg.startswith("ERROR: farm download failed")

    def test_download_renames_in_place(self, root, monkeypatch, tmp_path):
        def fake_download(url, dst):
            Path(dst).write_bytes(b"x")

        monkeypatch.setattr(db, "_download_file", fake_download)
        monkeypatch.setattr(db, "SOURMASH_SIG_SHA256", hashlib.sha256(b"x").hexdigest())
        monkeypatch.setattr(db, "SOURMASH_LINEAGES_SHA256", hashlib.sha256(b"x").hexdigest())
        msg = db_setup("sourmash")["sourmash"]
        assert msg.startswith("downloaded from farm.cse.ucdavis.edu")
        assert (root / "D4_sourmash" / "default" / "gtdb-reps-k31.zip").is_file()
        assert (root / "D4_sourmash" / "default" / "lineages.csv").is_file()

    def test_copy_from_source(self, root, tmp_path):
        src = tmp_path / "D4_sourmash"
        _touch(src / "gtdb-reps-k31.zip")
        _touch(src / "lineages.csv")
        assert db_setup("sourmash", source=str(tmp_path))["sourmash"].startswith("copied from")


class TestSetupDownloadPaths:
    def test_panel_download_then_build(self, root, monkeypatch):
        calls = []
        monkeypatch.setattr(db, "_try_download_panel_release", lambda dst: None)
        monkeypatch.setattr(
            db, "_build_panel_from_manifest", lambda dst: calls.append(dst) or "built!"
        )
        assert db_setup("ani")["ani"] == "built!"
        assert calls[0] == root / "D2_ani"

    def test_panel_download_success(self, root, monkeypatch):
        monkeypatch.setattr(db, "_try_download_panel_release", lambda dst: "downloaded!")
        assert db_setup("ani")["ani"] == "downloaded!"

    def test_panel_release_publishes_taxa_map(self, root, monkeypatch, tmp_path):
        manifests = tmp_path / "manifests"
        manifests.mkdir()
        (manifests / "metadata.tsv").write_text("fna\tspecies\nGCF_1.fna\tSpecies one\n")
        monkeypatch.setattr(db, "_MANIFEST_DIR", manifests)
        monkeypatch.setattr(db, "_try_download_panel_release", lambda dst: "downloaded!")
        db_setup("ani")
        assert (root / "D2_ani" / "default" / "metadata.tsv").is_file()

    def test_mash_download_path(self, root, monkeypatch):
        monkeypatch.setattr(db, "_download_mash_zenodo", lambda dst: "dl!")
        assert db_setup("mash")["mash"] == "dl!"

    def test_sourmash_download_path(self, root, monkeypatch):
        monkeypatch.setattr(db, "_download_sourmash_farm", lambda dst: "dl!")
        assert db_setup("sourmash")["sourmash"] == "dl!"


class TestRunSetupArgs:
    def test_tier_and_source(self, monkeypatch):
        seen = {}
        monkeypatch.setattr(
            db,
            "db_setup",
            lambda tier, source="", index_format="zip": seen.update(tier=tier, source=source) or {},
        )
        assert run_db_command(["setup", "--tier", "mash", "--source", "/s"]) == 0
        assert seen == {"tier": "mash", "source": "/s"}

    def test_bare_setup_defaults_ani(self, monkeypatch):
        seen = {}
        monkeypatch.setattr(
            db, "db_setup", lambda tier, source="", index_format="zip": seen.update(tier=tier) or {}
        )
        assert run_db_command(["setup"]) == 0
        assert seen == {"tier": "ani"}

    def test_unknown_args_skipped(self, monkeypatch):
        monkeypatch.setattr(db, "db_setup", lambda tier, source="", index_format="zip": {})
        assert run_db_command(["setup", "--bogus", "x", "--tier"]) == 0


class TestSetupSourcePaths:
    def test_panel_source(self, root, tmp_path):
        _touch(tmp_path / "src" / "D2_ani" / "panel.sketch" / "sketches.db")
        assert db_setup("ani", source=str(tmp_path / "src"))["ani"].startswith("copied from")

    def test_mash_source(self, root, tmp_path):
        _touch(tmp_path / "src" / "D3_mash" / "mash.msh")
        assert db_setup("mash", source=str(tmp_path / "src"))["mash"].startswith("copied from")


class TestSourmashRenameErrors:
    def test_rename_failure(self, root, monkeypatch):
        def fake_download(url, dst):
            Path(dst).write_bytes(b"x")

        monkeypatch.setattr(db, "_download_file", fake_download)
        monkeypatch.setattr(db, "SOURMASH_SIG_SHA256", hashlib.sha256(b"x").hexdigest())
        monkeypatch.setattr(db, "SOURMASH_LINEAGES_SHA256", hashlib.sha256(b"x").hexdigest())
        dst = root / "D4_sourmash"
        dst.mkdir(parents=True)
        # Pre-existing directory at the rename target makes os.rename fail.
        (dst / "default").mkdir(exist_ok=True)
        (dst / "default" / "lineages.csv").mkdir()
        msg = db_setup("sourmash")["sourmash"]
        assert msg.startswith("ERROR:")

    def test_incomplete(self, root, monkeypatch):
        def fake_download(url, dst):
            Path(dst).write_bytes(b"x")

        monkeypatch.setattr(db, "_download_file", fake_download)
        monkeypatch.setattr(db, "SOURMASH_SIG_SHA256", hashlib.sha256(b"x").hexdigest())
        monkeypatch.setattr(db, "SOURMASH_LINEAGES_SHA256", hashlib.sha256(b"x").hexdigest())
        monkeypatch.setattr(db, "_check_sourmash", lambda: False)
        assert db_setup("sourmash")["sourmash"].startswith("ERROR: download incomplete")


class TestPinnedChecksumConstants:
    def test_constants(self):
        assert db.PANEL_SHA256 == (
            "fa6091bcf94042710f8136fc2cbbb995ae1f6486b536d65a3f2d9578c78774a8"
        )
        assert db.SOURMASH_SIG_SHA256 == (
            "6f3cc74f0bdcf6f84466ba91f87d6f2bf30081d5814bdf006cafd1e9cbbeada9"
        )
        assert db.SOURMASH_LINEAGES_SHA256 == (
            "98bceab27a50f08b2f777ca7bdfb57c88aabe5ce1fa54cfb103dd0ad51b67624"
        )


class TestVerifySha256:
    def test_matching_digest_passes(self, tmp_path):
        artifact = tmp_path / "artifact.bin"
        artifact.write_bytes(b"payload")
        expected = hashlib.sha256(b"payload").hexdigest()
        assert db._verify_sha256(artifact, expected) is True

    def test_multichunk_streaming_matches(self, tmp_path):
        payload = bytes(range(256)) * 12288
        artifact = tmp_path / "big.bin"
        artifact.write_bytes(payload)
        expected = hashlib.sha256(payload).hexdigest()
        assert db._verify_sha256(artifact, expected) is True

    def test_wrong_digest_fails(self, tmp_path):
        artifact = tmp_path / "artifact.bin"
        artifact.write_bytes(b"payload")
        assert db._verify_sha256(artifact, "0" * 64) is False

    def test_empty_expected_warns_and_passes(self, tmp_path, capsys):
        artifact = tmp_path / "artifact.bin"
        artifact.write_bytes(b"payload")
        assert db._verify_sha256(artifact, "") is True
        out = capsys.readouterr().out
        assert "WARNING: no pinned checksum for artifact.bin" in out
        assert "skipping integrity verification" in out

    def test_missing_file_fails_closed(self, tmp_path):
        assert db._verify_sha256(tmp_path / "missing.bin", "0" * 64) is False


class TestTarExtractionSafety:
    def test_traversal_member_rejected(self, root, monkeypatch):
        dst = root / "D2_ani"
        dst.mkdir(parents=True)

        def fake_download(url, d):
            _write_tar(Path(d), ["panel.sketch/sketches.db", "../evil.txt"])

        monkeypatch.setattr(db, "_download_file", fake_download)
        msg = _try_download_panel_release(dst)
        assert isinstance(msg, str) and msg.startswith("ERROR:")
        assert not (root / "evil.txt").exists()

    def test_absolute_path_member_rejected(self, root, monkeypatch):
        dst = root / "D2_ani"
        dst.mkdir(parents=True)

        def fake_download(url, d):
            _write_tar(Path(d), ["panel.sketch/sketches.db", "/../evil-abs.txt"])

        monkeypatch.setattr(db, "_download_file", fake_download)
        msg = _try_download_panel_release(dst)
        assert isinstance(msg, str) and msg.startswith("ERROR:")
        assert not (root / "evil-abs.txt").exists()

    def test_benign_nested_tar_still_extracts(self, root, monkeypatch):
        dst = root / "D2_ani"
        dst.mkdir(parents=True)

        def fake_download(url, d):
            _write_tar(Path(d), ["panel.sketch/sketches.db", "panel.sketch/nested/deep/file.txt"])

        monkeypatch.setattr(db, "_download_file", fake_download)
        monkeypatch.setattr(db, "PANEL_SHA256", "")
        msg = _try_download_panel_release(dst)
        assert msg == "downloaded from GitHub Release (pre-built sketch)"
        assert (dst / "default" / "panel.sketch" / "sketches.db").is_file()
        assert (dst / "default" / "panel.sketch" / "nested" / "deep" / "file.txt").is_file()


def _tar_bytes(names: list[str]) -> bytes:
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tf:
        for name in names:
            info = tarfile.TarInfo(name)
            info.size = 1
            tf.addfile(info, io.BytesIO(b"x"))
    return buf.getvalue()


class TestPanelChecksumVerification:
    def test_pinned_match_extracts(self, root, monkeypatch):
        dst = root / "D2_ani"
        dst.mkdir(parents=True)
        archive_bytes = _tar_bytes(["panel.sketch/sketches.db"])

        def fake_download(url, d):
            Path(d).write_bytes(archive_bytes)

        monkeypatch.setattr(db, "_download_file", fake_download)
        monkeypatch.setattr(db, "PANEL_SHA256", hashlib.sha256(archive_bytes).hexdigest())
        msg = _try_download_panel_release(dst)
        assert msg == "downloaded from GitHub Release (pre-built sketch)"
        assert (dst / "default" / "panel.sketch" / "sketches.db").is_file()

    def test_pinned_mismatch_fails_closed(self, root, monkeypatch):
        dst = root / "D2_ani"
        dst.mkdir(parents=True)

        def fake_download(url, d):
            _write_tar(Path(d), ["panel.sketch/sketches.db"])

        monkeypatch.setattr(db, "_download_file", fake_download)
        monkeypatch.setattr(db, "PANEL_SHA256", "f" * 64)
        msg = _try_download_panel_release(dst)
        assert msg is not None and msg.startswith("ERROR: SHA256 mismatch")
        assert not (dst / "panel.sketch.tar.gz").exists()
        assert not (dst / "panel.sketch").exists()

    def test_unpinned_warns_and_continues(self, root, monkeypatch, capsys):
        dst = root / "D2_ani"
        dst.mkdir(parents=True)

        def fake_download(url, d):
            _write_tar(Path(d), ["panel.sketch/sketches.db"])

        monkeypatch.setattr(db, "_download_file", fake_download)
        monkeypatch.setattr(db, "PANEL_SHA256", "")
        msg = _try_download_panel_release(dst)
        assert msg == "downloaded from GitHub Release (pre-built sketch)"
        assert "WARNING: no pinned checksum for panel.sketch.tar.gz" in capsys.readouterr().out


class TestSourmashChecksumVerification:
    def test_lineages_mismatch_fails_closed(self, root, monkeypatch):
        def fake_download(url, d):
            Path(d).write_bytes(b"x")

        monkeypatch.setattr(db, "_download_file", fake_download)
        monkeypatch.setattr(db, "SOURMASH_SIG_SHA256", hashlib.sha256(b"x").hexdigest())
        dst = root / "D4_sourmash"
        dst.mkdir(parents=True)
        msg = db._download_sourmash_farm(dst)
        assert msg.startswith("ERROR: SHA256 mismatch for gtdb-rs226-reps.lineages.csv")
        assert not (dst / "default" / "gtdb-rs226-reps.lineages.csv").exists()
        assert not (dst / "default" / "lineages.csv").exists()
        assert not (dst / "gtdb-reps-k31.zip").exists()
        assert not (dst / "lineages.csv").exists()

    def test_sig_unpinned_warns_and_lineages_verified(self, root, monkeypatch, capsys):
        def fake_download(url, d):
            Path(d).write_bytes(b"x")

        monkeypatch.setattr(db, "_download_file", fake_download)
        monkeypatch.setattr(db, "SOURMASH_SIG_SHA256", "")
        monkeypatch.delenv("GSIDE_SOURMASH_SIG_SHA256", raising=False)
        monkeypatch.setattr(db, "SOURMASH_LINEAGES_SHA256", hashlib.sha256(b"x").hexdigest())
        dst = root / "D4_sourmash"
        dst.mkdir(parents=True)
        msg = db._download_sourmash_farm(dst)
        assert msg.startswith("downloaded from farm.cse.ucdavis.edu")
        out = capsys.readouterr().out
        assert "WARNING: no pinned checksum for gtdb-rs226-reps.k31.sig.zip" in out
        assert "WARNING: no pinned checksum for gtdb-rs226-reps.lineages.csv" not in out


class TestMashStreamingMd5:
    def test_multichunk_hash_without_whole_file_read(self, root, monkeypatch):
        dst = root / "D3_mash"
        dst.mkdir(parents=True)
        payload = b"a" * (2 * 1024 * 1024 + 123)
        buf = io.BytesIO()
        with gzip.open(buf, "wb") as fh:
            fh.write(payload)
        gz_bytes = buf.getvalue()

        def fake_download(url, d):
            Path(d).write_bytes(gz_bytes)

        def no_read_bytes(self):
            raise AssertionError("whole-file read_bytes; MD5 must stream in chunks")

        monkeypatch.setattr(db, "_download_file", fake_download)
        monkeypatch.setattr(db, "MASH_MD5", hashlib.md5(gz_bytes).hexdigest())
        monkeypatch.setattr(Path, "read_bytes", no_read_bytes)
        msg = _download_mash_zenodo(dst)
        monkeypatch.undo()
        assert msg == "downloaded from Zenodo (community sketch)"
        assert (dst / "default" / "mash.msh").read_bytes() == payload
        assert not (dst / "default" / "mash.msh.gz").exists()


class TestSourmashChecksumOverride:
    def test_env_override_rejects_wrong_digest(self, root, monkeypatch):
        monkeypatch.setattr(
            db, "_download_file", lambda url, dst: Path(dst).write_bytes(b"payload")
        )
        monkeypatch.setenv("GSIDE_SOURMASH_SIG_SHA256", "0" * 64)
        msg = db_setup("sourmash")["sourmash"]
        assert msg.startswith("ERROR: SHA256 mismatch")

    def test_env_override_accepts_matching_digest(self, root, monkeypatch):
        monkeypatch.setattr(
            db, "_download_file", lambda url, dst: Path(dst).write_bytes(b"payload")
        )
        import hashlib as _hashlib

        monkeypatch.setenv("GSIDE_SOURMASH_SIG_SHA256", _hashlib.sha256(b"payload").hexdigest())
        monkeypatch.setattr(db, "SOURMASH_LINEAGES_SHA256", _hashlib.sha256(b"payload").hexdigest())
        msg = db_setup("sourmash")["sourmash"]
        assert msg.startswith("downloaded from farm.cse.ucdavis.edu")


class _FakeResponse:
    def __init__(self, chunks: list[bytes], headers: dict[str, str] | None = None):
        self._chunks = list(chunks)
        self.headers = headers or {}

    def read(self, _size: int = -1) -> bytes:
        return self._chunks.pop(0) if self._chunks else b""

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False


class TestDownloadFile:
    def test_streams_chunks_and_reports_progress(self, tmp_path, monkeypatch, capsys):
        response = _FakeResponse([b"abc", b"def", b""], {"Content-Length": "6"})
        monkeypatch.setattr(db.urllib.request, "urlopen", lambda *a, **k: response)
        target = tmp_path / "out.bin"
        db._download_file("https://example.invalid/f", target)
        assert target.read_bytes() == b"abcdef"
        assert "100%" in capsys.readouterr().out

    def test_unknown_length_skips_percentage(self, tmp_path, monkeypatch, capsys):
        response = _FakeResponse([b"abc", b""])
        monkeypatch.setattr(db.urllib.request, "urlopen", lambda *a, **k: response)
        db._download_file("https://example.invalid/f", tmp_path / "out.bin")
        assert "%" not in capsys.readouterr().out


class TestPanelArchiveFailure:
    def test_corrupt_panel_archive_reports(self, root, monkeypatch, tmp_path):
        bad = tmp_path / "panel.tar.gz"
        bad.write_bytes(b"not a tarball")
        (root / "D2_ani").mkdir(parents=True, exist_ok=True)
        monkeypatch.setattr(db, "_download_file", lambda url, dst: shutil.copy2(bad, dst))
        monkeypatch.setattr(db, "PANEL_SHA256", hashlib.sha256(b"not a tarball").hexdigest())
        msg = db._try_download_panel_release(root / "D2_ani")
        assert msg is not None and msg.startswith("ERROR: unsafe or corrupt archive")


class TestPanelGenomeUnzip:
    def test_zip_is_extracted_and_cleaned(self, tmp_path, monkeypatch):
        import types as _types

        dst = tmp_path / "panel"
        genomes = dst / "genomes"
        genomes.mkdir(parents=True)

        def fake_run(cmd, **kwargs):
            if cmd[0] == "/bin/datasets":
                Path(cmd[cmd.index("--filename") + 1]).write_bytes(b"zip")
            return _types.SimpleNamespace(returncode=0, stdout="", stderr="")

        monkeypatch.setattr(db.subprocess, "run", fake_run)
        monkeypatch.setattr(
            db.subprocess,
            "run",
            lambda cmd, **kw: (
                (
                    (dst / "_dl").mkdir(exist_ok=True),
                    ((dst / "_dl" / "g_genomic.fna").write_text(">x\nACGT\n")),
                    _types.SimpleNamespace(returncode=0, stdout="", stderr=""),
                )[-1]
                if cmd[0] == "unzip"
                else fake_run(cmd, **kw)
            ),
        )
        error = db._download_panel_genomes("/bin/datasets", ["GCF_1"], dst, genomes)
        assert error is None
        assert (genomes / "g_genomic.fna").is_file()
        assert not (dst / "_genomes.zip").exists()


class TestStatusCsv:
    def test_csv_output(self, root):
        _touch(root / "D1_marker" / "default" / "markers.fasta")
        _touch(root / "D1_marker" / "default" / "marker_rules.yaml")
        text = db.format_status("csv").splitlines()
        assert text[0] == "MODE,DATABASE,READY,INPUTS,PATH"
        assert text[1].startswith("marker,default,ready,FASTA/FASTQ,")


class TestFlattenIfNested:
    def test_moves_files_up_from_single_nested_dir(self, tmp_path):
        nested = tmp_path / "inner"
        (nested / "panel.sketch").mkdir(parents=True)
        (nested / "panel.sketch" / "sketches.db").write_bytes(b"x")
        db._flatten_if_nested(tmp_path, "panel.sketch/sketches.db")
        assert (tmp_path / "panel.sketch" / "sketches.db").is_file()
        assert not nested.exists()

    def test_noop_when_marker_present(self, tmp_path):
        (tmp_path / "panel.sketch").mkdir()
        (tmp_path / "panel.sketch" / "sketches.db").write_bytes(b"x")
        db._flatten_if_nested(tmp_path, "panel.sketch/sketches.db")
        assert (tmp_path / "panel.sketch" / "sketches.db").is_file()


class TestBuildFromManifestErrors:
    def test_genome_download_error_short_circuits(self, monkeypatch, tmp_path):
        manifests = tmp_path / "manifests"
        manifests.mkdir()
        (manifests / "panel_accessions.tsv").write_text("accession\torganism\nGCF_1\tX\n")
        (manifests / "metadata.tsv").write_text("fna\tspecies\n")
        monkeypatch.setattr(db, "_MANIFEST_DIR", manifests)
        monkeypatch.setattr(db, "which", lambda tool: f"/bin/{tool}")
        monkeypatch.setattr(
            db, "_download_panel_genomes", lambda *a, **k: "ERROR: NCBI datasets download failed"
        )
        assert db._build_panel_from_manifest(tmp_path / "dst").startswith("ERROR: NCBI")


class TestDownloadPanelGenomes:
    def test_ncbi_failure_is_actionable(self, monkeypatch, tmp_path):
        import types as _types

        dst = tmp_path / "dst"
        genomes = tmp_path / "genomes"
        dst.mkdir()
        genomes.mkdir()
        failed = _types.SimpleNamespace(returncode=1, stderr="quota exceeded")

        def fake_run(cmd, **kwargs):
            return failed

        monkeypatch.setattr(db.subprocess, "run", fake_run)
        error = db._download_panel_genomes("/bin/datasets", ["GCF_1"], dst, genomes)
        assert error is not None
        assert error.startswith("ERROR: NCBI datasets download failed")


class TestFormatDatabases:
    """db list/status render the mode -> database view that -d selects."""

    def _marker_family_db(self, root):
        path = Path(root) / "D1_marker" / "food"
        path.mkdir(parents=True)
        (path / "markers.fasta").write_text(">gside|db=t|gene=g1|acc=x\nACGTACGT\n")
        (path / "marker_rules.yaml").write_text("rules:\n- species: X\n  genes: [g1]\n")
        return path

    def test_table_shows_mode_database_rows(self, root):
        self._marker_family_db(root)
        text = db.format_databases("table")
        assert "MODE" in text and "DATABASE" in text
        assert "marker" in text and "food" in text and "default" in text
        assert "ani" in text and "sourmash" in text

    def test_tsv_columns(self, root):
        self._marker_family_db(root)
        lines = db.format_databases("tsv").splitlines()
        assert lines[0] == "MODE\tDATABASE\tREADY\tINPUTS\tPATH"
        assert all(len(line.split("\t")) == 5 for line in lines)

    def test_json_groups_by_mode_with_tiers(self, root):
        import json as json_mod

        self._marker_family_db(root)
        payload = json_mod.loads(db.format_databases("json"))
        marker_dbs = payload["modes"]["marker"]
        assert [d["name"] for d in marker_dbs] == ["default", "food"]
        assert marker_dbs[0]["default"] is True
        assert marker_dbs[0]["ready"] is False  # no bundled D1_marker in tmp root
        assert marker_dbs[1]["default"] is False
        assert payload["modes"]["ani"][0]["name"] == "default"
        assert payload["layers"]["ani"]["items"] == ["D2_ani"]

    def test_status_uses_same_view(self, root):
        self._marker_family_db(root)
        text = db.format_status("table")
        assert "MODE" in text and "food" in text

    def test_mcp_db_list_serves_new_view(self, monkeypatch, root):
        import json as json_mod

        from gside.mcp_tools import TOOL_HANDLERS

        self._marker_family_db(root)
        payload = json_mod.loads(TOOL_HANDLERS["db_list"]({}))
        assert "modes" in payload and "layers" in payload
        assert payload["modes"]["marker"][1]["name"] == "food"


class TestFormatStatus:
    def test_table_matches_run_db_command_bytes(self, root, capsys):
        run_db_command(["status"])
        expected = capsys.readouterr().out
        assert db.format_status("table") + "\n" == expected

    def test_tsv_rows(self, root):
        lines = db.format_status("tsv").splitlines()
        assert lines[0] == "MODE\tDATABASE\tREADY\tINPUTS\tPATH"
        assert any(row.startswith("marker\tdefault\t") for row in lines[1:])
        assert all(len(row.split("\t")) == 5 for row in lines)

    def test_json_is_database_view(self, root):
        payload = json.loads(db.format_status("json"))
        assert set(payload) == {"modes", "layers", "root", "root_source"}
        assert "marker" in payload["modes"]
        assert payload["root"] == str(db.SPECIES_DB_DIR)

    def test_table_prepends_database_root(self, root, capsys):
        run_db_command(["status"])
        out = capsys.readouterr().out
        assert out.splitlines()[0].startswith("Database root:")

    def test_json_matches_cli_table_source(self, root, capsys):
        run_db_command(["status"])
        assert "gside databases" in capsys.readouterr().out


class TestNamedDatabasesListing:
    def _named_marker_db(self, root):
        path = Path(root) / "D1_marker" / "food"
        path.mkdir(parents=True)
        (path / "markers.fasta").write_text(">gside|db=t|gene=g1|acc=x\nACGTACGT\n")
        (path / "marker_rules.yaml").write_text("rules:\n- species: X\n  genes: [g1]\n")
        return path

    def test_table_lists_named_database(self, root):
        self._named_marker_db(root)
        text = db.format_databases("table")
        assert "marker" in text and "food" in text and "default" in text

    def test_json_lists_named_database(self, root):
        self._named_marker_db(root)
        payload = json.loads(db.format_databases("json"))
        names = [d["name"] for d in payload["modes"]["marker"]]
        assert names == ["default", "food"]

    def test_no_named_databases_still_lists_defaults(self, root):
        payload = json.loads(db.format_databases("json"))
        panel_default = {
            "name": "default",
            "default": True,
            "ready": False,
            "path": payload["modes"]["ani"][0]["path"],
        }
        assert payload["modes"]["ani"] == [panel_default]

    def test_tsv_shape(self, root):
        self._named_marker_db(root)
        lines = db.format_databases("tsv").splitlines()
        assert lines[0] == "MODE\tDATABASE\tREADY\tINPUTS\tPATH"
        assert all(len(line.split("\t")) == 5 for line in lines)


def test_check_format_rejects_unknown():
    with pytest.raises(ValueError, match="unknown format"):
        db._check_format("pretty")


class TestNormalizeDefaultDir:
    def test_flat_layout_moves_into_default(self, tmp_path):
        (tmp_path / "mash.msh").write_bytes(b"msh")
        (tmp_path / "manifests").mkdir()
        db._normalize_default_dir(tmp_path)
        assert (tmp_path / "default" / "mash.msh").is_file()
        assert (tmp_path / "manifests").is_dir()  # aux dirs stay

    def test_existing_default_left_untouched(self, tmp_path):
        (tmp_path / "default").mkdir()
        (tmp_path / "mash.msh").write_bytes(b"msh")
        db._normalize_default_dir(tmp_path)
        assert (tmp_path / "mash.msh").is_file()  # not moved

    def test_empty_dir_noop(self, tmp_path):
        db._normalize_default_dir(tmp_path)
        assert not (tmp_path / "default").exists()


def test_sketch_rebuild_replaces_existing(monkeypatch, tmp_path):
    # covers the rmtree branch in _build_skani_sketch
    import types

    monkeypatch.setattr(db, "which", lambda tool: f"/bin/{tool}")
    dst = tmp_path / "dst"
    (dst / "default" / "panel.sketch").mkdir(parents=True)
    (dst / "default" / "panel.sketch" / "old.db").write_bytes(b"x")
    called = {}

    def fake_run(cmd, **kwargs):
        called["cmd"] = cmd
        return types.SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(db.subprocess, "run", fake_run)
    assert db._build_skani_sketch("/bin/skani", [tmp_path / "g.fna"], dst) is None
    assert str(dst / "default" / "panel.sketch") in " ".join(called["cmd"])
    assert not (dst / "default" / "panel.sketch" / "old.db").exists()


def test_sketch_uses_bare_genome_names(monkeypatch, tmp_path):
    """skani records the argument text as the reference name: the build runs in
    genomes/ with plain filenames so reports and the taxa map stay path-free."""
    import types

    dst = tmp_path / "dst"
    genomes = dst / "genomes"
    genomes.mkdir(parents=True)
    fnas = [genomes / "a.fna", genomes / "b.fna"]
    for fna in fnas:
        fna.write_text(">x\nACGT\n")
    called = {}

    def fake_run(cmd, **kwargs):
        called["cmd"] = cmd
        called["cwd"] = kwargs.get("cwd")
        return types.SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(db.subprocess, "run", fake_run)
    assert db._build_skani_sketch("/bin/skani", fnas, dst) is None
    assert called["cmd"][:2] == ["/bin/skani", "sketch"]
    assert "a.fna" in called["cmd"] and "b.fna" in called["cmd"]
    assert all(not Path(arg).is_absolute() for arg in called["cmd"][2:] if arg.endswith(".fna"))
    assert called["cwd"] == str(genomes)


class TestSourmashRocksdb:
    def _zip_db(self, root):
        default = root / "D4_sourmash" / "default"
        _touch(default / "gtdb-reps-k31.zip")
        _touch(default / "lineages.csv")
        return default

    def test_sidecar_records_size_and_digest(self, tmp_path):
        target = tmp_path / "gtdb-k31.rocksdb"
        target.mkdir()
        (target / "CURRENT").write_text("x")
        size, digest = db._write_rocksdb_sidecar(target)
        payload = json.loads((tmp_path / "gtdb-k31.rocksdb.json").read_text())
        assert payload == {
            "size": size,
            "sha256": digest,
            "algorithm": "gseek.tree/1",
        }
        assert size == (target / "CURRENT").stat().st_size

    def test_builder_uses_sourmash_index_and_is_atomic(self, root, monkeypatch):
        default = self._zip_db(root)
        calls = {}
        monkeypatch.setattr(db, "which", lambda tool: "/bin/sourmash")
        monkeypatch.setattr(
            db, "_write_rocksdb_sidecar", lambda target: calls.setdefault("sidecar", target)
        )

        def fake_run(cmd, **kwargs):
            calls["cmd"] = cmd
            Path(cmd[-2]).mkdir()
            return __import__("types").SimpleNamespace(returncode=0)

        monkeypatch.setattr(db.subprocess, "run", fake_run)
        message = db._build_sourmash_rocksdb(default)
        assert message.startswith("built rocksdb index")
        assert calls["cmd"][:6] == ["/bin/sourmash", "index", "-F", "rocksdb", "-k", "31"]
        assert calls["cmd"][-1] == str(default / "gtdb-reps-k31.zip")
        assert calls["sidecar"] == default / "gtdb-k31.rocksdb"
        assert (default / "gtdb-k31.rocksdb").is_dir()

    def test_builder_failure_leaves_no_target(self, root, monkeypatch):
        default = self._zip_db(root)
        monkeypatch.setattr(db, "which", lambda tool: "/bin/sourmash")
        monkeypatch.setattr(
            db.subprocess,
            "run",
            lambda cmd, **kwargs: __import__("types").SimpleNamespace(returncode=1),
        )
        message = db._build_sourmash_rocksdb(default)
        assert message.startswith("ERROR: sourmash index failed")
        assert not (default / "gtdb-k31.rocksdb").exists()

    def test_builder_requires_zip(self, root):
        default = root / "D4_sourmash" / "default"
        default.mkdir(parents=True)
        message = db._build_sourmash_rocksdb(default)
        assert "gtdb-reps-k31.zip" in message

    def test_setup_rocksdb_builds_after_existing_zip(self, root, monkeypatch):
        self._zip_db(root)
        calls = []
        monkeypatch.setattr(
            db, "_build_sourmash_rocksdb", lambda default, **kw: calls.append(default) or "built!"
        )
        assert db.db_setup("sourmash", index_format="rocksdb")["sourmash"] == "built!"
        assert calls == [root / "D4_sourmash" / "default"]

    def test_setup_rejects_rocksdb_for_other_layers(self):
        with pytest.raises(ValueError, match="only available for sourmash"):
            db.db_setup("ani", index_format="rocksdb")

    def test_index_builds_rocksdb(self, root, monkeypatch):
        self._zip_db(root)
        monkeypatch.setattr(db, "_build_sourmash_rocksdb", lambda default, **kw: "built!")
        assert db.db_index("sourmash", index_format="rocksdb") == {"sourmash": "built!"}


def test_run_db_command_index(monkeypatch):
    seen = {}
    monkeypatch.setattr(
        db,
        "db_index",
        lambda tier, index_format, *, force=False: (
            seen.update(tier=tier, index_format=index_format, force=force) or {"sourmash": "built!"}
        ),
    )
    assert db.run_db_command(["index", "--db", "sourmash", "--force"]) == 0
    assert seen == {"tier": "sourmash", "index_format": "rocksdb", "force": True}


class TestSourmashRocksdbEdges:
    def _zip_db(self, root):
        default = root / "D4_sourmash" / "default"
        _touch(default / "gtdb-reps-k31.zip")
        _touch(default / "lineages.csv")
        return default

    def test_existing_index_with_sidecar_is_ready(self, root):
        default = self._zip_db(root)
        target = default / "gtdb-k31.rocksdb"
        target.mkdir()
        (default / "gtdb-k31.rocksdb.json").write_text("{}")
        assert db._build_sourmash_rocksdb(default).startswith("already ready (rocksdb)")

    def test_existing_index_without_sidecar_writes_one(self, root, monkeypatch):
        default = self._zip_db(root)
        (default / "gtdb-k31.rocksdb").mkdir()
        calls = []
        monkeypatch.setattr(db, "_write_rocksdb_sidecar", lambda target: calls.append(target))
        message = db._build_sourmash_rocksdb(default)
        assert message.startswith("rocksdb index already present")
        assert calls == [default / "gtdb-k31.rocksdb"]

    def test_existing_index_sidecar_failure(self, root, monkeypatch):
        default = self._zip_db(root)
        (default / "gtdb-k31.rocksdb").mkdir()
        monkeypatch.setattr(
            db, "_write_rocksdb_sidecar", lambda target: (_ for _ in ()).throw(OSError("boom"))
        )
        assert db._build_sourmash_rocksdb(default).startswith("ERROR: rocksdb sidecar failed")

    def test_missing_sourmash_binary(self, root, monkeypatch):
        default = self._zip_db(root)
        monkeypatch.setattr(db, "which", lambda tool: None)
        assert db._build_sourmash_rocksdb(default).startswith("ERROR: sourmash not found")

    def test_timeout_is_reported(self, root, monkeypatch):
        import subprocess

        default = self._zip_db(root)
        monkeypatch.setattr(db, "which", lambda tool: "/bin/sourmash")

        def boom(cmd, **kwargs):
            raise subprocess.TimeoutExpired(cmd, 1)

        monkeypatch.setattr(db.subprocess, "run", boom)
        assert db._build_sourmash_rocksdb(default).startswith("ERROR: sourmash index failed")

    def test_force_replaces_existing_index(self, root, monkeypatch):
        default = self._zip_db(root)
        target = default / "gtdb-k31.rocksdb"
        target.mkdir()
        (target / "old").write_text("old")
        (default / ".gtdb-k31.rocksdb.tmp").mkdir()
        monkeypatch.setattr(db, "which", lambda tool: "/bin/sourmash")
        monkeypatch.setattr(db, "_write_rocksdb_sidecar", lambda target: None)

        def fake_run(cmd, **kwargs):
            tmp = Path(cmd[-2])
            if tmp.exists():
                shutil.rmtree(tmp)
            tmp.mkdir()
            (tmp / "new").write_text("new")
            return __import__("types").SimpleNamespace(returncode=0)

        monkeypatch.setattr(db.subprocess, "run", fake_run)
        assert db._build_sourmash_rocksdb(default, force=True).startswith("built rocksdb")
        assert (target / "new").is_file()
        assert not (target / "old").exists()

    def test_sidecar_failure_after_successful_build(self, root, monkeypatch):
        default = self._zip_db(root)
        monkeypatch.setattr(db, "which", lambda tool: "/bin/sourmash")
        monkeypatch.setattr(
            db, "_write_rocksdb_sidecar", lambda target: (_ for _ in ()).throw(OSError("boom"))
        )

        def fake_run(cmd, **kwargs):
            Path(cmd[-2]).mkdir()
            return __import__("types").SimpleNamespace(returncode=0)

        monkeypatch.setattr(db.subprocess, "run", fake_run)
        assert db._build_sourmash_rocksdb(default).startswith(
            "ERROR: rocksdb built but sidecar failed"
        )

    def test_setup_propagates_build_error(self, root, monkeypatch):
        self._zip_db(root)
        monkeypatch.setattr(db, "_build_sourmash_rocksdb", lambda default, **kw: "ERROR: boom")
        assert db.db_setup("sourmash", index_format="rocksdb")["sourmash"] == "ERROR: boom"

    def test_invalid_index_format_rejected(self):
        with pytest.raises(ValueError, match="unknown index format"):
            db.db_setup("sourmash", index_format="sbt")

    def test_db_index_rejects_unknown_format(self):
        with pytest.raises(ValueError, match="unknown index format"):
            db.db_index("sourmash", index_format="sbt")

    def test_db_index_rejects_zip_format(self):
        with pytest.raises(ValueError, match="supports only: rocksdb"):
            db.db_index("sourmash", index_format="zip")

    def test_db_index_rejects_non_sourmash(self):
        with pytest.raises(ValueError, match="supports only"):
            db.db_index("ani", index_format="rocksdb")


def test_run_db_command_index_parses_format_and_ignores_unknown(monkeypatch):
    seen = {}
    monkeypatch.setattr(
        db,
        "db_index",
        lambda tier, index_format, *, force=False: (
            seen.update(tier=tier, index_format=index_format, force=force) or {"sourmash": "ok"}
        ),
    )
    assert (
        db.run_db_command(["index", "--db", "sourmash", "--index-format", "rocksdb", "junk"]) == 0
    )
    assert seen == {"tier": "sourmash", "index_format": "rocksdb", "force": False}


def test_run_db_command_index_error_exits_one(monkeypatch):
    monkeypatch.setattr(
        db,
        "db_index",
        lambda tier, index_format, *, force=False: {"sourmash": "ERROR: boom"},
    )
    assert db.run_db_command(["index"]) == 1


def _marker_input(tmp_path: Path, name: str = "src") -> Path:
    src = tmp_path / name
    src.mkdir(parents=True)
    (src / "markers.fasta").write_text(">gside|db=test|gene=g1|acc=t|func=primary\nACGTACGT\n")
    (src / "marker_rules.yaml").write_text("rules:\n- species: X\n  genes: [g1]\n")
    return src


class TestDbAdd:
    def test_add_marker_copies_into_named_layer_dir(self, root, tmp_path):
        src = _marker_input(tmp_path)
        target = db.db_add("marker", src, "new")
        assert target == root / "D1_marker" / "new"
        assert (target / "markers.fasta").is_file()
        assert (target / "marker_rules.yaml").is_file()
        from gside.db_registry import resolve_db

        assert resolve_db("marker", "new", root=root).path == target

    def test_add_marker_reports_all_validation_errors(self, root, tmp_path):
        src = tmp_path / "bad"
        src.mkdir()
        with pytest.raises(ValueError) as excinfo:
            db.db_add("marker", src, "new")
        message = str(excinfo.value)
        assert "markers.fasta" in message and "marker_rules.yaml" in message
        assert not (root / "D1_marker" / "new").exists()

    def test_add_rejects_existing_without_force(self, root, tmp_path):
        src = _marker_input(tmp_path)
        db.db_add("marker", src, "new")
        with pytest.raises(ValueError, match="already exists"):
            db.db_add("marker", src, "new")

    def test_add_force_replaces_existing(self, root, tmp_path):
        first = _marker_input(tmp_path, "first")
        second = _marker_input(tmp_path, "second")
        (second / "marker_rules.yaml").write_text("rules:\n- species: Y\n  genes: [g1]\n")
        db.db_add("marker", first, "new")
        target = db.db_add("marker", second, "new", force=True)
        assert "Y" in (target / "marker_rules.yaml").read_text()

    @pytest.mark.parametrize("bad_name", ["", " ", "../x", "a/b", ".hidden", "a..b"])
    def test_add_rejects_invalid_names(self, root, tmp_path, bad_name):
        src = _marker_input(tmp_path)
        with pytest.raises(ValueError, match="invalid database name"):
            db.db_add("marker", src, bad_name)

    def test_add_rejects_unknown_layer(self, root, tmp_path):
        src = _marker_input(tmp_path)
        with pytest.raises(ValueError, match="unknown layer"):
            db.db_add("kraken2", src, "new")

    def test_add_requires_directory_input(self, root, tmp_path):
        src = tmp_path / "file.fna"
        src.write_text(">x\nACGT\n")
        with pytest.raises(ValueError, match="input must be a directory"):
            db.db_add("marker", src, "new")

    def test_add_mash_copies_file_layout(self, root, tmp_path):
        src = tmp_path / "msh-src"
        src.mkdir()
        (src / "mash.msh").write_bytes(b"msh")
        target = db.db_add("mash", src, "refs")
        assert target == root / "D3_mash" / "refs"
        assert (target / "mash.msh").read_bytes() == b"msh"

    def test_add_gtdbtk_registers_symlink(self, root, tmp_path):
        src = tmp_path / "gtdb"
        (src / "taxonomy").mkdir(parents=True)
        (src / "markers").mkdir()
        target = db.db_add("gtdbtk", src, "r232")
        assert target.is_symlink()
        assert target.resolve() == src.resolve()

    def test_add_gtdbtk_force_replaces_symlink(self, root, tmp_path):
        first = tmp_path / "first"
        second = tmp_path / "second"
        for src in (first, second):
            (src / "taxonomy").mkdir(parents=True)
            (src / "markers").mkdir()
        db.db_add("gtdbtk", first, "r232")
        target = db.db_add("gtdbtk", second, "r232", force=True)
        assert target.resolve() == second.resolve()
        assert not any(p.name.startswith(".r232.old-") for p in target.parent.iterdir())

    def test_add_rejects_input_containing_destination(self, root):
        root.mkdir(parents=True)
        (root / "markers.fasta").write_text(">gside|db=test|gene=g1|acc=t|func=primary\nACGT\n")
        (root / "marker_rules.yaml").write_text("rules:\n- species: X\n  genes: [g1]\n")
        with pytest.raises(ValueError, match="must not contain the destination"):
            db.db_add("marker", root, "new")

    def test_add_cleans_staging_when_copy_fails(self, root, tmp_path, monkeypatch):
        src = _marker_input(tmp_path)

        def boom(*args, **kwargs):
            raise OSError("copy failed")

        monkeypatch.setattr(db.shutil, "copytree", boom)
        with pytest.raises(OSError, match="copy failed"):
            db.db_add("marker", src, "new")
        tier = root / "D1_marker"
        assert not tier.exists() or list(tier.iterdir()) == []

    def test_swap_staged_requires_force_and_rolls_back(self, root, tmp_path, monkeypatch):
        staging = tmp_path / "staging"
        staging.mkdir()
        (staging / "new").write_text("new")
        target = tmp_path / "target"
        target.mkdir()
        (target / "old").write_text("old")
        with pytest.raises(ValueError, match="already exists"):
            db._swap_staged_database(staging, target, force=False)
        assert (target / "old").is_file()

        real_rename = Path.rename
        calls = 0

        def flaky_rename(self, dst):
            nonlocal calls
            calls += 1
            if calls == 2:
                raise OSError("rename failed")
            return real_rename(self, dst)

        monkeypatch.setattr(Path, "rename", flaky_rename)
        with pytest.raises(OSError, match="rename failed"):
            db._swap_staged_database(staging, target, force=True)
        assert (target / "old").is_file()

    def test_remove_db_path_handles_file(self, tmp_path):
        target = tmp_path / "file"
        target.write_text("x")
        db._remove_db_path(target)
        assert not target.exists()
