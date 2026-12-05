"""Unit tests for the non-gseek subprocess helpers (GTDB-Tk)."""

from __future__ import annotations

import subprocess

import pytest

from gside.engine import _env


def test_require_bin_uses_resolver():
    assert _env.require_bin("x", resolver=lambda tool: f"/bin/{tool}") == "/bin/x"


def test_require_bin_prefers_hint_on_missing():
    with pytest.raises(RuntimeError, match="install the tool"):
        _env.require_bin("x", hint="install the tool", resolver=lambda tool: None)


def test_require_bin_defaults_to_tool_name(monkeypatch):
    monkeypatch.setattr(_env, "which", lambda tool: None)
    with pytest.raises(RuntimeError, match="x not found in PATH"):
        _env.require_bin("x")


def test_run_checked_returns_completed_process(monkeypatch):
    proc = subprocess.CompletedProcess(["x"], 0, stdout="ok", stderr="")
    monkeypatch.setattr(subprocess, "run", lambda *a, **k: proc)
    assert _env.run_checked(["x"], timeout=5, name="x failed") is proc


def test_run_checked_failure_carries_exit_and_stderr(monkeypatch):
    proc = subprocess.CompletedProcess(["x"], 3, stdout="", stderr="boom\n")
    monkeypatch.setattr(subprocess, "run", lambda *a, **k: proc)
    with pytest.raises(RuntimeError, match=r"x failed \(exit 3\): boom"):
        _env.run_checked(["x"], timeout=5, name="x failed")


def test_run_checked_can_omit_exit_code(monkeypatch):
    proc = subprocess.CompletedProcess(["x"], 2, stdout="out", stderr="")
    monkeypatch.setattr(subprocess, "run", lambda *a, **k: proc)
    with pytest.raises(RuntimeError, match="x failed: out"):
        _env.run_checked(["x"], timeout=5, name="x failed", exit_in_msg=False)


def test_run_checked_truncates_detail(monkeypatch):
    proc = subprocess.CompletedProcess(["x"], 1, stdout="", stderr="abcdef")
    monkeypatch.setattr(subprocess, "run", lambda *a, **k: proc)
    with pytest.raises(RuntimeError, match=r"x failed \(exit 1\): abc$"):
        _env.run_checked(["x"], timeout=5, name="x failed", truncate=3)


def test_run_checked_can_keep_full_detail(monkeypatch):
    proc = subprocess.CompletedProcess(["x"], 1, stdout="", stderr="abcdef")
    monkeypatch.setattr(subprocess, "run", lambda *a, **k: proc)
    with pytest.raises(RuntimeError, match=r"x failed \(exit 1\): abcdef$"):
        _env.run_checked(["x"], timeout=5, name="x failed", truncate=None)
