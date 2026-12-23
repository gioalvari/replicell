"""CLI tests for the multi-cohort commands (modules monkeypatched)."""

from __future__ import annotations

import json
import sys
import types
from pathlib import Path
from typing import Any

import pytest

import replicell
from replicell.cli import main

LOCK = "a" * 64


@pytest.fixture
def fakes(monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    calls: dict[str, Any] = {"blockers": []}
    demo = types.ModuleType("replicell.multi_demo")
    study = types.ModuleType("replicell.multistudy")

    def init_many(directory: Path) -> Path:
        calls["init"] = directory
        return directory / "multicohort.yaml"

    def audit_many(path: Path) -> dict[str, Any]:
        calls["audit"] = path
        return {"blockers": calls["blockers"], "cohorts": 2}

    def run_many(path: Path, **kw: Any) -> dict[str, Any]:  # noqa: ANN401
        calls["run"] = (path, kw)
        return {"status": "ok", "pooled": 0.5}

    demo.init_many = init_many  # type: ignore[attr-defined]
    study.audit_many = audit_many  # type: ignore[attr-defined]
    study.run_many = run_many  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "replicell.multi_demo", demo)
    monkeypatch.setitem(sys.modules, "replicell.multistudy", study)
    monkeypatch.setattr(replicell, "multi_demo", demo, raising=False)
    monkeypatch.setattr(replicell, "multistudy", study, raising=False)
    return calls


def test_init_many(fakes: dict[str, Any], capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["init-many", "demo"]) == 0
    assert fakes["init"] == Path("demo")
    assert json.loads(capsys.readouterr().out)["manifest"] == "multicohort.yaml"


def test_audit_many_default_and_blockers(
    fakes: dict[str, Any], capsys: pytest.CaptureFixture[str]
) -> None:
    assert main(["audit-many"]) == 0
    assert fakes["audit"] == Path("multicohort.yaml")
    capsys.readouterr()
    fakes["blockers"] = ["missing lock"]
    assert main(["audit-many", "m.yaml"]) == 2
    assert json.loads(capsys.readouterr().out)["blockers"] == ["missing lock"]


def test_run_many(fakes: dict[str, Any], capsys: pytest.CaptureFixture[str]) -> None:
    argv = ["run-many", "m.yaml", "--lock", LOCK, "--confirm", "--output", "out"]
    assert main(argv) == 0
    path, kw = fakes["run"]
    assert path == Path("m.yaml")
    assert kw == {
        "protocol_sha256": LOCK,
        "confirmed": True,
        "output": Path("out"),
        "rscript": None,
    }
    assert json.loads(capsys.readouterr().out)["status"] == "ok"


@pytest.mark.parametrize(
    "argv",
    [
        ["run-many", "--lock", LOCK, "--output", "o"],
        ["run-many", "--lock", "bad", "--confirm", "--output", "o"],
        ["run-many", "--lock", LOCK, "--confirm"],
    ],
)
def test_run_many_requires_args(fakes: dict[str, Any], argv: list[str]) -> None:
    with pytest.raises(SystemExit):
        main(argv)
    assert "run" not in fakes


def test_lazy_reexports(fakes: dict[str, Any]) -> None:
    assert replicell.__version__ == "0.6.0"
    assert replicell.audit_many is sys.modules["replicell.multistudy"].audit_many
    assert callable(replicell.run_many)
