"""Tests for the primary endpoint driver with a mocked R runner."""

from __future__ import annotations

import hashlib
import json
import stat
import subprocess
from pathlib import Path
from typing import Any

import pytest

from replicell import cli, primary

HEADER = "\t".join(primary.RESULT_FIELDS)
GOOD_ROW = "0.5\t0.2\t29\t0.02\t0.09\t0.91\tsupported"


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class FakeR:
    """Records calls; answers the preflight and the model run."""

    def __init__(self, stdout: str = f"{HEADER}\n{GOOD_ROW}\n", code: int = 0):
        self.stdout = stdout
        self.code = code
        self.calls: list[dict[str, Any]] = []

    def __call__(self, argv: list[str], **kwargs: Any) -> Any:
        self.calls.append({"argv": argv, **kwargs})
        if argv[2] == "-e":
            out = b"4.4.1\t4.4.0\t3.62.0\t3.0-2"
            return subprocess.CompletedProcess(argv, 0, out, b"")
        return subprocess.CompletedProcess(
            argv, self.code, self.stdout.encode(), b"secret stderr"
        )


@pytest.fixture
def env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    mapping = tmp_path / "mapping.tsv"
    protocol = tmp_path / "protocol.md"
    mapping.write_text("m\n")
    protocol.write_text("p\n")
    monkeypatch.setitem(cli.EXPECTED_SHA256, "mapping", _sha(mapping))
    monkeypatch.setitem(cli.EXPECTED_SHA256, "protocol", _sha(protocol))

    prepared = tmp_path / "prepared"
    prepared.mkdir()
    (prepared / "counts.tsv").write_text("stable_ensg\tD00\n")
    (prepared / "donors.tsv").write_text("pseudonym\nD00\n")
    manifest = {
        "protocol_version": cli.PROTOCOL_VERSION,
        "input_sha256": dict(cli.EXPECTED_SHA256),
        "mapping_summary": dict(primary.EXPECTED_MAPPING),
        **primary.EXPECTED_PREPARED,
        "output_sha256": {n: _sha(prepared / n) for n in ("counts.tsv", "donors.tsv")},
    }
    (prepared / "manifest.json").write_text(json.dumps(manifest))

    stats = tmp_path / "stats"
    (stats / "R").mkdir(parents=True)
    for name in primary.TRUSTED_FILES:
        (stats / name).write_text(f"# {name}\n")
    rscript = tmp_path / "Rscript"
    rscript.write_text("")
    rscript.chmod(0o700)
    return {
        "prepared": prepared,
        "mapping": mapping,
        "protocol": protocol,
        "output": tmp_path / "out",
        "rscript": str(rscript),
        "stats_dir": stats,
        "manifest": manifest,
    }


def _run(env: dict[str, Any], fake: FakeR | None = None) -> dict[str, Any]:
    return primary.run_primary(
        env["prepared"],
        env["mapping"],
        env["protocol"],
        env["output"],
        env["rscript"],
        runner=fake or FakeR(),
        stats_dir=env["stats_dir"],
    )


def test_happy_path(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("R_PROFILE_USER", "/evil")
    fake = FakeR()
    manifest = _run(env, fake)
    out = env["output"]
    assert stat.S_IMODE(out.stat().st_mode) == cli.DIR_MODE
    result = json.loads((out / "result.json").read_text())
    assert result == {
        "estimate": 0.5,
        "se": 0.2,
        "df": 29.0,
        "p_value": 0.02,
        "ci_low": 0.09,
        "ci_high": 0.91,
        "conclusion": "supported",
        "partial_proxy": True,
        "n_genes_mapped": 78,
        "n_genes_source": 79,
    }
    assert manifest["result_sha256"] == _sha(out / "result.json")
    assert json.loads((out / "manifest.json").read_text()) == manifest
    assert manifest["runtime_versions"]["edgeR"] == "4.4.0"
    assert "stats/run_primary.R" in manifest["code_sha256"]
    run = fake.calls[1]
    assert run["shell"] is False and run["timeout"] == primary.RUN_TIMEOUT_S
    assert "R_PROFILE_USER" not in run["env"]
    assert run["argv"][1] == "--vanilla"
    assert all(Path(a).is_absolute() for a in run["argv"][2:])
    assert sorted(p.name for p in out.parent.iterdir()) == sorted(
        ["prepared", "mapping.tsv", "protocol.md", "stats", "Rscript", "out"]
    )


@pytest.mark.parametrize(
    "row",
    [
        "0.5\t0.2\t28\t0.02\t0.09\t0.91\tsupported",
        "0.5\t0\t29\t0.02\t0.09\t0.91\tsupported",
        "0.5\t0.2\t29\t1.5\t0.09\t0.91\tsupported",
        "0.5\t0.2\t29\tnan\t0.09\t0.91\tsupported",
        "0.5\t0.2\t29\t0.02\t0.6\t0.91\tsupported",
        "0.5\t0.2\t29\t0.02\t-0.1\t0.91\tsupported",
        "0.5\t0.2\t29\t0.02\t0.09\t0.91\tmaybe",
        "0.5\t0.2\t29\t0.02\t0.09\t0.91",
    ],
)
def test_parse_rejects(row: str) -> None:
    with pytest.raises(primary.PrimaryError):
        primary.parse_result(f"{HEADER}\n{row}\n")


def test_parse_labels() -> None:
    neg = primary.parse_result(f"{HEADER}\n-1\t0.2\t29\t0.01\t-1.5\t-0.5\topposite")
    zero = primary.parse_result(f"{HEADER}\n0\t0.2\t29\t1\t0\t0.4\tinconclusive")
    assert (neg["conclusion"], zero["conclusion"]) == ("opposite", "inconclusive")
    with pytest.raises(primary.PrimaryError):
        primary.parse_result(f"{HEADER}\n{GOOD_ROW}\nextra\n")


def _tamper_tsv(env: dict[str, Any]) -> None:
    (env["prepared"] / "counts.tsv").write_text("changed\n")


def _tamper_manifest(env: dict[str, Any]) -> None:
    env["manifest"]["n_genes"] = 1
    (env["prepared"] / "manifest.json").write_text(json.dumps(env["manifest"]))


def _tamper_mapping(env: dict[str, Any]) -> None:
    env["mapping"].write_text("other\n")


def _no_stats(env: dict[str, Any]) -> None:
    (env["stats_dir"] / primary.RUNNER).unlink()


def _symlink_tsv(env: dict[str, Any]) -> None:
    path = env["prepared"] / "donors.tsv"
    target = path.with_name("real.tsv")
    path.rename(target)
    path.symlink_to(target)


def _existing_output(env: dict[str, Any]) -> None:
    env["output"].mkdir()


def _no_rscript(env: dict[str, Any]) -> None:
    env["rscript"] = str(env["stats_dir"] / "missing-Rscript")


@pytest.mark.parametrize(
    "tamper",
    [
        _tamper_tsv,
        _tamper_manifest,
        _tamper_mapping,
        _no_stats,
        _symlink_tsv,
        _existing_output,
        _no_rscript,
    ],
)
def test_fail_closed(env: dict[str, Any], tamper: Any) -> None:
    tamper(env)
    existed = env["output"].exists()
    with pytest.raises(primary.PrimaryError):
        _run(env)
    assert env["output"].exists() == existed
    assert not list(env["output"].parent.glob(".replicell-*"))


@pytest.mark.parametrize(
    "fake", [FakeR(code=1), FakeR(stdout="garbage\n")], ids=["exit", "format"]
)
def test_runner_failure_leaves_nothing(env: dict[str, Any], fake: FakeR) -> None:
    with pytest.raises(primary.PrimaryError) as info:
        _run(env, fake)
    assert "secret" not in str(info.value)
    assert not env["output"].exists()
    assert not list(env["output"].parent.glob(".replicell-*"))


def test_timeout(env: dict[str, Any]) -> None:
    def runner(argv: list[str], **kwargs: Any) -> Any:
        if argv[2] == "-e":
            return FakeR()(argv, **kwargs)
        raise subprocess.TimeoutExpired(argv, kwargs["timeout"])

    with pytest.raises(primary.PrimaryError, match="timed out"):
        _run(env, runner)  # type: ignore[arg-type]
    assert not env["output"].exists()


def test_cli_dispatch(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    seen: list[tuple[Any, ...]] = []
    monkeypatch.setattr(primary, "run_primary", lambda *a: seen.append(a))
    args = ["--prepared", "p", "--mapping", "m", "--protocol", "q", "--output", "o"]
    assert cli.main(["primary", *args]) == 0
    assert seen[0][-1] == "Rscript"

    def boom(*_: Any) -> None:
        raise primary.PrimaryError("bad")

    monkeypatch.setattr(primary, "run_primary", boom)
    assert cli.main(["primary", *args]) == 2
