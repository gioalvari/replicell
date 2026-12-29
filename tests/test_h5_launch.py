# ruff: noqa: S603
"""Tests for the optional ``--h5ad-dir`` flag and the macOS launchers."""

from __future__ import annotations

import os
import shutil
import stat
import subprocess
import sys
import types
from pathlib import Path

import pytest

from replicell.workbench import __main__ as wb

ROOT = Path(__file__).resolve().parents[1]
LAUNCHER = ROOT / "Launch-Replicell.command"
PICKER = ROOT / "Launch-Replicell-H5AD.command"
ZSH = shutil.which("zsh")
needs_zsh = pytest.mark.skipif(ZSH is None, reason="zsh not available")


@pytest.fixture
def fake_server(monkeypatch: pytest.MonkeyPatch) -> list[dict[str, object]]:
    calls: list[dict[str, object]] = []

    def create_app(**kwargs: object) -> str:
        calls.append(kwargs)
        return "app"

    api = types.ModuleType("replicell.workbench.api")
    api.create_app = create_app  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "replicell.workbench.api", api)
    uv = types.ModuleType("uvicorn")
    uv.run = lambda *a, **k: None  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "uvicorn", uv)
    return calls


def _base(tmp_path: Path) -> list[str]:
    static = tmp_path / "static"
    static.mkdir()
    (static / "index.html").write_text("")
    return [
        "--workspace", str(tmp_path / "ws"),
        "--rscript", str(tmp_path / "Rscript"),
        "--static", str(tmp_path / "static"),
    ]  # fmt: skip


def test_absent_flag_keeps_call(tmp_path: Path, fake_server: list) -> None:
    assert wb.main(_base(tmp_path)) == 0
    assert "h5ad_dir" not in fake_server[0]
    assert set(fake_server[0]) == {"workspace", "rscript", "archive", "static"}


def test_missing_browser_app_explained(tmp_path: Path, fake_server: list) -> None:
    args = _base(tmp_path)
    (tmp_path / "static" / "index.html").unlink()
    with pytest.raises(SystemExit, match="npm run build"):
        wb.main(args)
    assert fake_server == []


def test_valid_dir_passed(tmp_path: Path, fake_server: list) -> None:
    data = tmp_path / "data"
    data.mkdir()
    assert wb.main([*_base(tmp_path), "--h5ad-dir", str(data)]) == 0
    assert fake_server[0]["h5ad_dir"] == data.resolve()


@pytest.mark.parametrize("kind", ["missing", "file", "symlink"])
def test_invalid_dir_rejected(tmp_path: Path, fake_server: list, kind: str) -> None:
    target = tmp_path / "x"
    if kind == "file":
        target.write_text("")
    elif kind == "symlink":
        real = tmp_path / "real"
        real.mkdir()
        target.symlink_to(real, target_is_directory=True)
    with pytest.raises(SystemExit):
        wb.main([*_base(tmp_path), "--h5ad-dir", str(target)])
    assert fake_server == []


def test_project_serve_flag(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    import argparse

    from replicell import project_cli

    parser = argparse.ArgumentParser()
    project_cli.add_commands(parser.add_subparsers(dest="command"))
    assert parser.parse_args(["serve", "--h5ad-dir", "/x"]).h5ad_dir == Path("/x")
    assert parser.parse_args(["serve"]).h5ad_dir is None
    src = (ROOT / "src/replicell/project_cli.py").read_text()
    assert 'argv += ["--h5ad-dir", str(args.h5ad_dir)]' in src


@needs_zsh
@pytest.mark.parametrize("script", [LAUNCHER, PICKER])
def test_zsh_syntax(script: Path) -> None:
    assert os.access(script, os.X_OK)
    subprocess.run([ZSH, "-n", str(script)], check=True)


def _sandbox(tmp_path: Path) -> tuple[Path, Path]:
    box = tmp_path / "box"
    (box / ".venv/bin").mkdir(parents=True)
    (box / "workbench/dist").mkdir(parents=True)
    (box / "workbench/dist/index.html").write_text("")
    log = tmp_path / "argv.log"
    py = box / ".venv/bin/python"
    py.write_text(
        '#!/bin/sh\nif [ "$1" = "-c" ]; then exit 0; fi\n'
        f'printf "%s\\n" "$@" > "{log}"\nexit 3\n'
    )
    py.chmod(py.stat().st_mode | stat.S_IXUSR)
    for s in (LAUNCHER, PICKER):
        shutil.copy2(s, box / s.name)
    return box, log


def _env(**extra: str) -> dict[str, str]:
    env = {k: v for k, v in os.environ.items() if k != "REPLICELL_H5AD_DIR"}
    env["REPLICELL_NO_BROWSER"] = "1"
    env.update(extra)
    return env


@needs_zsh
def test_launcher_plain_has_no_flag(tmp_path: Path) -> None:
    box, log = _sandbox(tmp_path)
    r = subprocess.run([str(box / LAUNCHER.name)], env=_env(), capture_output=True)
    assert r.returncode == 1
    assert "--h5ad-dir" not in log.read_text().split("\n")


@needs_zsh
@pytest.mark.parametrize("via_env", [False, True])
def test_launcher_passes_dir(tmp_path: Path, via_env: bool) -> None:
    box, log = _sandbox(tmp_path)
    data = tmp_path / "my data; $(touch pwned)"
    data.mkdir()
    cmd = [str(box / LAUNCHER.name)]
    env = _env(REPLICELL_H5AD_DIR=str(data)) if via_env else _env()
    if not via_env:
        cmd.append(str(data))
    subprocess.run(cmd, env=env, capture_output=True)
    args = log.read_text().splitlines()
    assert args[args.index("--h5ad-dir") + 1] == str(data.resolve())
    assert not (box / "pwned").exists() and not Path("pwned").exists()


@needs_zsh
def test_launcher_rejects_invalid(tmp_path: Path) -> None:
    box, log = _sandbox(tmp_path)
    real = tmp_path / "real"
    real.mkdir()
    link = tmp_path / "link"
    link.symlink_to(real)
    for bad in (str(tmp_path / "nope"), str(link)):
        r = subprocess.run(
            [str(box / LAUNCHER.name), bad], env=_env(), capture_output=True
        )
        assert r.returncode == 2
    r = subprocess.run(
        [str(box / LAUNCHER.name), str(real), str(real)],
        env=_env(),
        capture_output=True,
    )
    assert r.returncode == 2
    assert not log.exists()


def _fake_osascript(tmp_path: Path, body: str) -> Path:
    fake = tmp_path / "osascript"
    fake.write_text(f"#!/bin/sh\n{body}\n")
    fake.chmod(0o700)
    return fake


@needs_zsh
def test_picker_cancel_starts_nothing(tmp_path: Path) -> None:
    box, log = _sandbox(tmp_path)
    fake = _fake_osascript(tmp_path, "exit 1")
    r = subprocess.run(
        [str(box / PICKER.name)],
        env=_env(REPLICELL_OSASCRIPT=str(fake)),
        capture_output=True,
    )
    assert r.returncode == 0
    assert not log.exists()


@needs_zsh
def test_picker_hands_folder_to_launcher(tmp_path: Path) -> None:
    box, log = _sandbox(tmp_path)
    data = tmp_path / "data dir"
    data.mkdir()
    fake = _fake_osascript(tmp_path, f"printf '%s/\\n' '{data}'")
    subprocess.run(
        [str(box / PICKER.name)],
        env=_env(REPLICELL_OSASCRIPT=str(fake)),
        capture_output=True,
    )
    args = log.read_text().splitlines()
    assert args[args.index("--h5ad-dir") + 1] == str(data.resolve())
