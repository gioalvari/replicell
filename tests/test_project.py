"""Tests for project configuration and project CLI (synthetic data only)."""

from __future__ import annotations

import json
import stat
import sys
import types
from pathlib import Path
from typing import Any

import pytest

pytest.importorskip("yaml")

from replicell import cli, project  # noqa: E402

VALID = """\
version: 1
title: Synthetic demonstration
cell_type: Synthetic cell type
expected: positive
signature: signature.tsv
data:
  counts: counts.tsv
  donors: donors.tsv
"""


def _project(tmp_path: Path, text: str = VALID) -> Path:
    root = tmp_path / "proj"
    root.mkdir()
    for name in ("signature.tsv", "counts.tsv", "donors.tsv", "cohort.h5ad"):
        (root / name).write_text("synthetic\n")
    cfg = root / "replicell.yaml"
    cfg.write_text(text)
    return cfg


def test_valid_config_resolves_relative_to_config(tmp_path, monkeypatch) -> None:
    cfg = _project(tmp_path)
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)
    loaded = project.load_config(Path("..") / "proj" / "replicell.yaml")
    assert loaded.counts.resolve() == (cfg.parent / "counts.tsv").resolve()
    assert loaded.workspace.name == ".replicell"
    assert loaded.h5ad is None


def test_h5ad_config(tmp_path) -> None:
    text = VALID.split("data:")[0] + (
        "data:\n  h5ad: cohort.h5ad\n  layer: raw.X\n  donor: donor_id\n"
        "  group: disease\n  cell_type_key: cell_type\n  case: disease\n"
        "  control: healthy\n  covariates: [age]\n  gene_key: feature_name\n"
    )
    loaded = project.load_config(_project(tmp_path, text))
    assert loaded.anndata["covariates"] == ("age",)
    assert loaded.anndata["layer"] == "raw.X"
    assert loaded.counts is None


BAD = {
    "unknown": VALID + "extra: 1\n",
    "duplicate": VALID + "title: again\n",
    "missing": VALID.replace("expected: positive\n", ""),
    "version": VALID.replace("version: 1", "version: 2"),
    "version_str": VALID.replace("version: 1", "version: '1'"),
    "expected": VALID.replace("positive", "maybe"),
    "alias": VALID.replace("title: Synthetic demonstration", "title: &a x") + "z: *a\n",
    "tag": VALID.replace("title: Synthetic", "title: !!python/name:os.system"),
    "str_tag": VALID.replace("title: Synthetic", "title: !!str Synthetic"),
    "merge": "base: &b {x: 1}\n" + VALID + "<<: *b\n",
    "list": "- 1\n- 2\n",
    "multi": VALID + "---\n" + VALID,
    "syntax": "version: [1\n",
    "float": VALID.replace("version: 1", "version: 1.0"),
    "missing_file": VALID.replace("counts.tsv", "absent.tsv"),
    "both": VALID + "  h5ad: cohort.h5ad\n",
    "data_unknown": VALID + "  shell: rm\n",
    "empty": "",
}


@pytest.mark.parametrize("name", sorted(BAD))
def test_malformed_configs_rejected_safely(tmp_path, name) -> None:
    cfg = _project(tmp_path, BAD[name])
    with pytest.raises(project.ProjectError) as info:
        project.load_config(cfg)
    assert str(tmp_path) not in str(info.value)
    assert "absent" not in str(info.value)


def test_oversized_and_symlink_config(tmp_path) -> None:
    cfg = _project(tmp_path, VALID + "#" * (project.MAX_CONFIG_BYTES + 1))
    with pytest.raises(project.ProjectError):
        project.load_config(cfg)
    link = tmp_path / "link.yaml"
    link.symlink_to(cfg)
    with pytest.raises(project.ProjectError):
        project.load_config(link)


@pytest.fixture
def demo(tmp_path, monkeypatch) -> Path:
    demo_dir = tmp_path / "demo"
    demo_dir.mkdir()
    for name in project.DEMO_FILES:
        (demo_dir / name).write_text(f"synthetic {name}\n")
    fake = types.ModuleType("replicell.runtime")
    fake.demo_dir = lambda: demo_dir  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "replicell.runtime", fake)
    import replicell

    monkeypatch.setattr(replicell, "runtime", fake, raising=False)
    return demo_dir


def test_init_creates_private_project_no_overwrite(tmp_path, demo, capsys) -> None:
    target = tmp_path / "new"
    assert cli.main(["init", str(target)]) == 0
    assert json.loads(capsys.readouterr().out)["status"] == "created"
    assert stat.S_IMODE(target.stat().st_mode) == 0o700
    for name in (*project.DEMO_FILES, "replicell.yaml", ".gitignore"):
        assert stat.S_IMODE((target / name).stat().st_mode) == 0o600
    assert ".replicell/" in (target / ".gitignore").read_text()
    assert project.load_config(target / "replicell.yaml").title
    assert cli.main(["init", str(target)]) == 2


class FakeResult:
    def __init__(self, record: dict[str, Any]) -> None:
        self.record = record

    def export(self, directory: Path) -> None:
        Path(directory).mkdir()
        (Path(directory) / "result.json").write_text(json.dumps(self.record))


class FakeStudy:
    calls: list[dict[str, Any]] = []

    @classmethod
    def from_files(cls, **kw: Any) -> FakeStudy:
        cls.calls.append(kw)
        return cls()

    def audit(self) -> dict[str, Any]:
        return {"protocol_sha256": "a" * 64}

    def run(self, **kw: Any) -> FakeResult:
        self.calls.append(kw)
        return FakeResult({"id": "b" * 32})


@pytest.fixture
def fake_sdk(monkeypatch) -> type[FakeStudy]:
    FakeStudy.calls = []
    mod = types.ModuleType("replicell.sdk")
    mod.Study = FakeStudy  # type: ignore[attr-defined]
    mod.Signature = object  # type: ignore[attr-defined]
    mod.AnalysisResult = FakeResult  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "replicell.sdk", mod)
    return FakeStudy


def test_validate_and_run(tmp_path, fake_sdk, capsys) -> None:
    cfg = _project(tmp_path)
    assert cli.main(["validate", str(cfg)]) == 0
    assert json.loads(capsys.readouterr().out)["protocol_sha256"] == "a" * 64
    assert fake_sdk.calls[0]["counts"] == cfg.parent / "counts.tsv"
    assert cli.main(["run", str(cfg), "--lock", "a" * 64, "--confirm"]) == 0
    kw = fake_sdk.calls[-1]
    assert kw["confirmed"] is True and kw["protocol_sha256"] == "a" * 64
    assert kw["workspace"] == cfg.parent / ".replicell"
    assert stat.S_IMODE(kw["workspace"].stat().st_mode) == 0o700


def test_run_requires_lock_and_confirm(tmp_path, fake_sdk) -> None:
    cfg = _project(tmp_path)
    with pytest.raises(SystemExit):
        cli.main(["run", str(cfg), "--lock", "a" * 64])
    with pytest.raises(SystemExit):
        cli.main(["run", str(cfg), "--lock", "XYZ", "--confirm"])


def test_report_without_runs_and_with_saved(tmp_path, fake_sdk, monkeypatch) -> None:
    cfg = _project(tmp_path)
    out = tmp_path / "out"
    assert cli.main(["report", str(cfg), "--output", str(out)]) == 2
    import replicell.workbench.history as history

    runs = cfg.parent / ".replicell" / "runs"
    runs.parent.mkdir(mode=0o700, exist_ok=True)
    runs.mkdir(mode=0o700)
    rid = "c" * 32
    (runs / f"{rid}.json").write_text(json.dumps({"id": rid}))
    monkeypatch.setattr(history, "valid_record", lambda r: True)
    assert cli.main(["report", str(cfg), "--output", str(out), "--run-id", rid]) == 0
    assert json.loads((out / "result.json").read_text())["id"] == rid
    other = "d" * 32
    assert cli.main(["report", str(cfg), "--output", str(out), "--run-id", other]) == 2


def test_serve_passes_only_workspace_and_flags(tmp_path, monkeypatch) -> None:
    cfg = _project(tmp_path)
    seen: list[list[str]] = []
    import replicell.workbench.__main__ as wb

    monkeypatch.setattr(wb, "main", lambda argv: seen.append(argv) or 0)
    assert cli.main(["serve", str(cfg), "--port", "9000", "--archive", "arc"]) == 0
    ws = str(cfg.parent / ".replicell")
    assert seen == [["--workspace", ws, "--port", "9000", "--archive", "arc"]]
    assert cli.main(["serve", str(cfg), "--port", "80"]) == 2


def test_unsafe_workspace_fails_closed_without_chmod(
    tmp_path, fake_sdk, monkeypatch
) -> None:
    cfg = _project(tmp_path)
    import replicell.workbench.__main__ as wb

    monkeypatch.setattr(wb, "main", lambda argv: 0)
    # Workspace rejection must happen before Study.run can even check the lock.
    study = types.SimpleNamespace(run=lambda **kw: pytest.fail("unsafe run"))
    monkeypatch.setattr(project, "study_from_config", lambda cfg: study)
    ws = cfg.parent / ".replicell"
    ws.mkdir(mode=0o700, exist_ok=True)
    ws.chmod(0o755)
    out = str(tmp_path / "out")
    lock = "a" * 64
    run = ["run", str(cfg), "--lock", lock, "--confirm"]
    assert cli.main(["serve", str(cfg)]) == 2
    assert cli.main(["report", str(cfg), "--output", out]) == 2
    assert cli.main(run) == 2
    assert ws.stat().st_mode & 0o777 == 0o755
    ws.chmod(0o700)
    target = tmp_path / "elsewhere"
    target.mkdir(mode=0o700)
    (ws / "runs").symlink_to(target, target_is_directory=True)
    assert cli.main(["serve", str(cfg)]) == 2
    assert cli.main(["report", str(cfg), "--output", out]) == 2
    assert cli.main(run) == 2
    (ws / "runs").unlink()
    ws.rmdir()
    ws.symlink_to(target, target_is_directory=True)
    assert cli.main(["serve", str(cfg)]) == 2
    assert cli.main(["report", str(cfg), "--output", out]) == 2
    assert cli.main(run) == 2


def test_missing_config_safe_error(tmp_path, monkeypatch, caplog) -> None:
    monkeypatch.chdir(tmp_path)
    assert cli.main(["validate"]) == 2
    assert str(tmp_path) not in caplog.text
