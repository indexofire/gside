"""External-reference digest sidecar tests (rocksdb fast path)."""

from __future__ import annotations

import json
from types import SimpleNamespace

import pytest

from gside.engine import gseek_bridge as bridge


@pytest.fixture(autouse=True)
def _clear_digest_cache():
    bridge._REFERENCE_DIGESTS.clear()
    yield
    bridge._REFERENCE_DIGESTS.clear()


def _install_provenance(monkeypatch, *, size: int, digest: str, tree_raises: bool = False):
    calls = {"size": 0, "tree": 0}

    def directory_size(path):
        calls["size"] += 1
        return size

    def sha256_tree(path):
        calls["tree"] += 1
        if tree_raises:
            raise AssertionError("sha256_tree should not run when the sidecar is valid")
        return digest

    provenance = SimpleNamespace(
        directory_size=directory_size,
        sha256_file=lambda path: digest,
        sha256_tree=sha256_tree,
    )
    monkeypatch.setattr(
        bridge.importlib,
        "import_module",
        lambda name: provenance if name == "gseek.provenance" else None,
    )
    return calls


def test_rocksdb_sidecar_avoids_tree_hash(tmp_path, monkeypatch):
    reference = tmp_path / "gtdb-k31.rocksdb"
    reference.mkdir()
    (reference / "CURRENT").write_text("x")
    sidecar = reference.with_name(reference.name + ".json")
    sidecar.write_text(json.dumps({"size": 123, "sha256": "a" * 64}))
    calls = _install_provenance(monkeypatch, size=123, digest="unused", tree_raises=True)

    assert bridge._reference_digest(reference) == (123, "a" * 64)
    assert calls == {"size": 1, "tree": 0}


def test_sidecar_size_mismatch_falls_back_to_tree_hash(tmp_path, monkeypatch):
    reference = tmp_path / "gtdb-k31.rocksdb"
    reference.mkdir()
    (reference / "CURRENT").write_text("x")
    (reference.with_name(reference.name + ".json")).write_text(
        json.dumps({"size": 1, "sha256": "a" * 64})
    )
    calls = _install_provenance(monkeypatch, size=999, digest="b" * 64)

    assert bridge._reference_digest(reference) == (999, "b" * 64)
    assert calls == {"size": 1, "tree": 1}


def test_missing_sidecar_falls_back_to_tree_hash(tmp_path, monkeypatch):
    reference = tmp_path / "gtdb-k31.rocksdb"
    reference.mkdir()
    (reference / "CURRENT").write_text("x")
    calls = _install_provenance(monkeypatch, size=10, digest="c" * 64)

    assert bridge._reference_digest(reference) == (10, "c" * 64)
    assert calls == {"size": 1, "tree": 1}


def test_invalid_sidecar_json_falls_back(tmp_path, monkeypatch):
    reference = tmp_path / "gtdb-k31.rocksdb"
    reference.mkdir()
    (reference / "CURRENT").write_text("x")
    (reference.with_name(reference.name + ".json")).write_text("{not json")
    calls = _install_provenance(monkeypatch, size=10, digest="d" * 64)
    assert bridge._reference_digest(reference) == (10, "d" * 64)
    assert calls == {"size": 1, "tree": 1}


def test_short_sidecar_digest_falls_back(tmp_path, monkeypatch):
    reference = tmp_path / "gtdb-k31.rocksdb"
    reference.mkdir()
    (reference / "CURRENT").write_text("x")
    (reference.with_name(reference.name + ".json")).write_text(
        json.dumps({"size": 10, "sha256": "short"})
    )
    calls = _install_provenance(monkeypatch, size=10, digest="e" * 64)
    assert bridge._reference_digest(reference) == (10, "e" * 64)
    assert calls == {"size": 1, "tree": 1}


def test_invalid_sidecar_size_falls_back(tmp_path, monkeypatch):
    reference = tmp_path / "gtdb-k31.rocksdb"
    reference.mkdir()
    (reference / "CURRENT").write_text("x")
    (reference.with_name(reference.name + ".json")).write_text(
        json.dumps({"size": "not-an-int", "sha256": "f" * 64})
    )
    calls = _install_provenance(monkeypatch, size=10, digest="f" * 64)
    assert bridge._reference_digest(reference) == (10, "f" * 64)
    assert calls == {"size": 1, "tree": 1}


def test_sidecar_next_to_rocksdb_symlink(tmp_path, monkeypatch):
    real = tmp_path / "real.rocksdb"
    real.mkdir()
    (real / "CURRENT").write_text("x")
    link = tmp_path / "gtdb-k31.rocksdb"
    link.symlink_to(real, target_is_directory=True)
    (tmp_path / "gtdb-k31.rocksdb.json").write_text(json.dumps({"size": 10, "sha256": "a" * 64}))
    calls = _install_provenance(monkeypatch, size=10, digest="unused", tree_raises=True)
    assert bridge._reference_digest(link) == (10, "a" * 64)
    assert calls == {"size": 1, "tree": 0}
