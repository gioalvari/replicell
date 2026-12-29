"""Tests for ``replicell.runtime`` resource and Rscript resolution."""

from __future__ import annotations

import os
import stat
from pathlib import Path

import pytest

from replicell import runtime


def _exe(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("#!/bin/sh\nexit 0\n")
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return path


@pytest.fixture
def clean_env(monkeypatch, tmp_path):
    monkeypatch.delenv(runtime.ENV_RSCRIPT, raising=False)
    monkeypatch.setenv("PATH", str(tmp_path / "empty-path"))
    monkeypatch.setattr(runtime, "checkout_root", lambda: None)
    return monkeypatch


def test_checkout_resources_exist():
    root = runtime.checkout_root()
    assert root is not None
    assert runtime.stats_dir() == root / "stats"
    assert (runtime.stats_dir() / "workbench.R").is_file()
    assert (runtime.stats_dir() / "R" / "score.R").is_file()
    assert runtime.static_dir() == root / "workbench" / "dist"
    assert runtime.demo_dir() == root / "workbench" / "public" / "demo"


def test_checkout_root_none_when_markers_missing(monkeypatch, tmp_path):
    monkeypatch.setattr(runtime, "_CANDIDATE_ROOT", tmp_path)
    assert runtime.checkout_root() is None


def test_installed_layout_uses_package_resources(monkeypatch, tmp_path):
    pkg = tmp_path / "replicell"
    (pkg / "_static" / "demo").mkdir(parents=True)
    (pkg / "_stats" / "R").mkdir(parents=True)
    monkeypatch.setattr(runtime, "checkout_root", lambda: None)
    monkeypatch.setattr(runtime.resources, "files", lambda _name: pkg)
    assert runtime.static_dir() == pkg / "_static"
    assert runtime.stats_dir() == pkg / "_stats"
    assert runtime.demo_dir() == pkg / "_static" / "demo"


def test_installed_layout_missing_resource(monkeypatch, tmp_path):
    monkeypatch.setattr(runtime, "checkout_root", lambda: None)
    monkeypatch.setattr(runtime.resources, "files", lambda _name: tmp_path)
    with pytest.raises(RuntimeError, match="_stats"):
        runtime.stats_dir()


def test_explicit_path_wins(clean_env, tmp_path):
    exe = _exe(tmp_path / "r" / "Rscript")
    clean_env.setenv(runtime.ENV_RSCRIPT, str(_exe(tmp_path / "other")))
    assert runtime.resolve_rscript(exe) == exe.resolve()


def test_explicit_command_name_on_path(clean_env, tmp_path):
    exe = _exe(tmp_path / "bin" / "MyR")
    clean_env.setenv("PATH", str(exe.parent))
    assert runtime.resolve_rscript("MyR") == exe.resolve()


@pytest.mark.parametrize("value", ["", "missing-rscript-cmd", "/no/such/Rscript"])
def test_invalid_explicit_has_no_fallback(clean_env, tmp_path, value):
    exe = _exe(tmp_path / "bin" / "Rscript")
    clean_env.setenv("PATH", str(exe.parent))
    with pytest.raises(ValueError):
        runtime.resolve_rscript(value)


def test_non_executable_explicit_rejected(clean_env, tmp_path):
    f = tmp_path / "Rscript"
    f.write_text("x")
    f.chmod(0o600)
    with pytest.raises(ValueError):
        runtime.resolve_rscript(f)


def test_env_variable_used_and_strict(clean_env, tmp_path):
    exe = _exe(tmp_path / "env" / "Rscript")
    clean_env.setenv(runtime.ENV_RSCRIPT, str(exe))
    assert runtime.resolve_rscript() == exe.resolve()
    clean_env.setenv(runtime.ENV_RSCRIPT, str(tmp_path / "nope"))
    with pytest.raises(ValueError, match=runtime.ENV_RSCRIPT):
        runtime.resolve_rscript()


def test_checkout_sibling_before_path(clean_env, tmp_path):
    root = tmp_path / "repo"
    root.mkdir()
    sib = _exe(tmp_path / "replicell-r" / "env" / "bin" / "Rscript")
    onpath = _exe(tmp_path / "bin" / "Rscript")
    clean_env.setenv("PATH", str(onpath.parent))
    clean_env.setattr(runtime, "checkout_root", lambda: root)
    assert runtime.resolve_rscript() == sib.resolve()


def test_path_fallback_and_missing(clean_env, tmp_path):
    with pytest.raises(RuntimeError, match="Rscript not found"):
        runtime.resolve_rscript()
    exe = _exe(tmp_path / "bin" / "Rscript")
    clean_env.setenv("PATH", str(exe.parent) + os.pathsep + "/nonexistent")
    assert runtime.resolve_rscript() == exe.resolve()


def _launch(monkeypatch, tmp_path, checkout, argv=()):
    from replicell.workbench import __main__ as launcher

    seen = {}
    monkeypatch.setattr(launcher, "CHECKOUT", checkout)
    monkeypatch.setattr("uvicorn.run", lambda *a, **k: None)
    monkeypatch.setattr(
        "replicell.workbench.api.create_app", lambda **kw: seen.update(kw)
    )
    static = tmp_path / "static"
    static.mkdir()
    (static / "index.html").write_text("")
    launcher.main(
        ["--workspace", "/private/tmp/replicell-ws", "--static", str(static), *argv]
    )
    return seen


def test_launcher_checkout_honors_env_rscript(clean_env, tmp_path):
    from replicell.workbench import __main__ as launcher

    assert launcher.REPO is launcher.CHECKOUT
    root = tmp_path / "repo"
    _exe(tmp_path / "replicell-r" / "env" / "bin" / "Rscript")
    clean_env.setattr(runtime, "checkout_root", lambda: root)
    env = _exe(tmp_path / "env" / "Rscript")
    clean_env.setenv(runtime.ENV_RSCRIPT, str(env))
    assert _launch(clean_env, tmp_path, root)["rscript"] == env.resolve()


def test_launcher_checkout_without_r_still_starts(clean_env, tmp_path):
    root = tmp_path / "repo"
    seen = _launch(clean_env, tmp_path, root)
    assert seen["rscript"] == tmp_path / "replicell-r" / "env" / "bin" / "Rscript"


def test_launcher_installed_without_r_exits(clean_env, tmp_path):
    with pytest.raises(SystemExit, match="Rscript not found"):
        _launch(clean_env, tmp_path, None)
