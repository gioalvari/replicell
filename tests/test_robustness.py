"""Tests for the robustness driver with a mocked R runner and synthetic data."""

from __future__ import annotations

import hashlib
import json
import stat
import subprocess
from pathlib import Path
from typing import Any

import pytest

from replicell import centers, cli, primary, robustness

VERSIONS = b"4.4.1\t4.4.0\t3.62.0\t3.0-2"
PRIMARY_ROW = "0.5\t0.2\t29\t0.02\t0.09\t0.91\tsupported"
OK = "0.5\t0.2\t29\t0.02\t0.09\t0.91\tsupported"
OK28 = OK.replace("\t29\t", "\t28\t")
DOWN = "-0.5\t0.2\t29\t0.02\t-0.91\t-0.09\tsupported"
NA_ROW = "\t".join(["NA"] * 7)
LOO_ROWS = [f"loo\tok\t16\t17\t{OK28}"] * 17 + [f"loo\tok\t17\t16\t{OK28}"] * 17
DONORS = [f"D{i:02d}" for i in range(cli.EXPECTED_DONORS)]
GENES = [(f"ENSG{i:011d}", "up" if i < 58 else "down") for i in range(78)]


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _sens(rows: list[str] | None = None) -> str:
    rows = rows or [
        f"primary_check\tok\t17\t17\t{PRIMARY_ROW}",
        f"exact66\tok\t17\t17\t{OK}",
        f"bmi_ev1\tok\t17\t17\t{OK28}",
        f"bmi_h5ad\tok\t17\t17\t{OK28}",
        f"common_centers\tunavailable\t12\t0\t{NA_ROW}",
        f"up_only\tok\t17\t17\t{OK}",
        f"down_only\tok\t17\t17\t{DOWN}",
        *LOO_ROWS,
    ]
    return "\t".join(robustness.SENSITIVITY_COLUMNS) + "\n" + "\n".join(rows) + "\n"


def _sec(rows: list[str] | None = None) -> str:
    rows = rows or [
        f"{g}\t{d}\t1\t0.3\t0.1\t0.2" if i else f"{g}\t{d}\t0\tNA\t1\t1"
        for i, (g, d) in enumerate(GENES)
    ]
    return "\t".join(robustness.SECONDARY_COLUMNS) + "\n" + "\n".join(rows) + "\n"


class FakeR:
    """Answers preflight, the primary run and the robustness run."""

    def __init__(self, files: dict[str, str] | None = None, stdout: bytes = b""):
        self.files = {"sensitivities.tsv": _sens(), "secondary.tsv": _sec()}
        self.files.update(files or {})
        self.stdout = stdout
        self.calls: list[dict[str, Any]] = []

    def __call__(self, argv: list[str], **kwargs: Any) -> Any:
        self.calls.append({"argv": argv, **kwargs})
        if argv[2] == "-e":
            return subprocess.CompletedProcess(argv, 0, VERSIONS, b"")
        if argv[2].endswith(primary.RUNNER):
            header = "\t".join(primary.RESULT_FIELDS)
            out = f"{header}\n{PRIMARY_ROW}\n".encode()
            return subprocess.CompletedProcess(argv, 0, out, b"")
        self.centers = Path(argv[6]).read_text()
        for name, text in self.files.items():
            (Path(argv[7]) / name).write_text(text)
        return subprocess.CompletedProcess(argv, 0, self.stdout, b"stderr D00")


@pytest.fixture
def env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    mapping = tmp_path / "mapping.tsv"
    lines = ["stable_ensg\tdirection\tinclude_primary"]
    lines += [f"{g}\t{d}\t1" for g, d in GENES] + ["ENSG99999999999\tup\t0"]
    mapping.write_text("\n".join(lines) + "\n")
    files = {"mapping": mapping, "protocol": tmp_path / "p.md", "ev1": tmp_path / "e"}
    files["protocol"].write_text("p\n")
    files["ev1"].write_text("e\n")
    for role, path in files.items():
        monkeypatch.setitem(cli.EXPECTED_SHA256, role, _sha(path))

    prepared = tmp_path / "prepared"
    prepared.mkdir()
    (prepared / "counts.tsv").write_text("stable_ensg\n")
    (prepared / "donors.tsv").write_text("pseudonym\n" + "\n".join(DONORS) + "\n")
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
    for name in {*primary.TRUSTED_FILES, *robustness.ROBUSTNESS_FILES}:
        (stats / name).write_text(f"# {name}\n")
    rscript = tmp_path / "Rscript"
    rscript.write_text("")
    rscript.chmod(0o700)

    monkeypatch.setattr(
        centers,
        "common_center_flags",
        lambda ev1, donors: {p: i % 3 != 0 for i, p in enumerate(DONORS)},
    )

    primary.run_primary(
        prepared,
        mapping,
        files["protocol"],
        tmp_path / "primary",
        str(rscript),
        runner=FakeR(),
        stats_dir=stats,
    )
    return {
        "prepared": prepared,
        "primary": tmp_path / "primary",
        "output": tmp_path / "out",
        "rscript": str(rscript),
        "stats_dir": stats,
        "centers": centers,
        **files,
    }


def _run(env: dict[str, Any], fake: Any = None) -> dict[str, Any]:
    return robustness.run_robustness(
        env["prepared"],
        env["primary"],
        env["mapping"],
        env["protocol"],
        env["ev1"],
        env["output"],
        env["rscript"],
        runner=fake or FakeR(),
        stats_dir=env["stats_dir"],
    )


def _no_leftovers(env: dict[str, Any]) -> None:
    assert not env["output"].exists()
    assert not list(env["output"].parent.glob(".replicell-*"))


def test_happy_path(env: dict[str, Any]) -> None:
    fake = FakeR()
    manifest = _run(env, fake)
    out = env["output"]
    assert stat.S_IMODE(out.stat().st_mode) == cli.DIR_MODE
    assert sorted(p.name for p in out.iterdir()) == [
        "manifest.json",
        "secondary.tsv",
        "sensitivities.tsv",
    ]
    assert all(stat.S_IMODE(p.stat().st_mode) == 0o600 for p in out.iterdir())
    assert json.loads((out / "manifest.json").read_text()) == manifest
    assert manifest["output_sha256"]["secondary.tsv"] == _sha(out / "secondary.tsv")
    assert manifest["sensitivity_status"]["common_centers"] == "unavailable"
    assert manifest["sensitivity_status"]["loo"] == "ok"
    assert "D00" not in (out / "manifest.json").read_text()
    assert "stats/R/secondary.R" in manifest["code_sha256"]
    assert "replicell/centers.py" in manifest["code_sha256"]
    assert manifest["primary_sha256"]["result.json"] == _sha(
        env["primary"] / "result.json"
    )
    assert fake.centers.splitlines()[:2] == ["pseudonym\tcommon_center", "D00\t0"]
    run = fake.calls[-1]
    assert run["shell"] is False and run["argv"][1] == "--vanilla"
    assert all(Path(a).is_absolute() for a in run["argv"][2:])


def _swap(name: str, old: str, new: str) -> dict[str, str]:
    text = _sens() if name == "sensitivities.tsv" else _sec()
    return {name: text.replace(old, new, 1)}


@pytest.mark.parametrize(
    "files",
    [
        _swap("sensitivities.tsv", "0.5\t0.2\t29", "0.5000001\t0.2\t29"),
        _swap("sensitivities.tsv", "exact66", "bogus"),
        _swap("sensitivities.tsv", "loo\tok", "bmi_ev1\tok"),
        _swap("sensitivities.tsv", "up_only\tok", "up_only\tunavailable"),
        _swap("sensitivities.tsv", "\tsupported", "\tinconclusive"),
        _swap("sensitivities.tsv", "\t0.2\t28", "\t0\t28"),
        {"sensitivities.tsv": _sens().replace("\t", ",")},
        _swap("secondary.tsv", "\tup\t", "\tdown\t"),
        _swap("secondary.tsv", "\t0\tNA\t1", "\t0\tNA\t0.5"),
        _swap("secondary.tsv", "\t1\t0.3", "\tyes\t0.3"),
        {"secondary.tsv": "\n".join(_sec().splitlines()[:-1]) + "\n"},
        {"extra.tsv": "x\n"},
    ],
)
def test_invalid_runner_outputs(env: dict[str, Any], files: dict[str, str]) -> None:
    with pytest.raises(primary.PrimaryError) as info:
        _run(env, FakeR(files))
    assert "D00" not in str(info.value)
    _no_leftovers(env)


def _sens_with(old: str, new: str) -> str:
    return _sens().replace(old, new)


@pytest.mark.parametrize(
    "text",
    [
        _sens_with(f"loo\tok\t16\t17\t{OK28}", f"loo\tunavailable\t16\t17\t{NA_ROW}"),
        _sens_with(DOWN, "0.5\t0.2\t29\t0.02\t0.09\t0.91\topposite"),
        _sens_with(DOWN, "-0.1\t0.2\t29\t0.6\t-0.5\t0.3\tinconclusive"),
        _sens_with(
            f"common_centers\tunavailable\t12\t0\t{NA_ROW}",
            f"common_centers\tok\t12\t10\t{OK.replace('\t29\t', '\t17\t')}",
        ),
    ],
    ids=["loo_unavailable", "down_opposite", "down_inconclusive", "centers_ok"],
)
def test_valid_variants(tmp_path: Path, text: str) -> None:
    path = tmp_path / "s.tsv"
    path.write_text(text)
    prior = primary.parse_result("\t".join(primary.RESULT_FIELDS) + f"\n{PRIMARY_ROW}")
    statuses = robustness.validate_sensitivities(path, prior)
    assert set(statuses) == {*robustness.SINGLE_ANALYSES, "loo"}


@pytest.mark.parametrize(
    "text",
    [
        _sens_with(DOWN, "0.5\t0.2\t29\t0.02\t0.09\t0.91\tsupported"),
        _sens_with(f"loo\tok\t17\t16\t{OK28}", f"loo\tok\t16\t17\t{OK28}"),
        _sens_with(f"exact66\tok\t17\t17\t{OK}", f"exact66\tok\t17\t17\t{OK28}"),
        _sens_with(f"bmi_ev1\tok\t17\t17\t{OK28}", f"bmi_ev1\tok\t17\t17\t{OK}"),
        _sens_with(
            f"primary_check\tok\t17\t17\t{PRIMARY_ROW}",
            f"primary_check\tunavailable\t17\t17\t{NA_ROW}",
        ),
        _sens_with(
            "common_centers\tunavailable\t12\t0", "common_centers\tunavailable\t18\t0"
        ),
        _sens_with(
            f"exact66\tok\t17\t17\t{OK}", f"exact66\tunavailable\t17\t16\t{NA_ROW}"
        ),
        _sens_with(
            "common_centers\tunavailable\t12\t0", "common_centers\tunavailable\t\t0"
        ),
    ],
    ids=[
        "down_wrong_label",
        "loo_same_group",
        "df_full",
        "df_bmi",
        "primary_na",
        "centers_counts",
        "na_counts",
        "na_missing_count",
    ],
)
def test_invalid_variants(tmp_path: Path, text: str) -> None:
    path = tmp_path / "s.tsv"
    path.write_text(text)
    prior = primary.parse_result("\t".join(primary.RESULT_FIELDS) + f"\n{PRIMARY_ROW}")
    with pytest.raises(robustness.RobustnessError) as info:
        robustness.validate_sensitivities(path, prior)
    assert "D0" not in str(info.value) and str(tmp_path) not in str(info.value)


def test_stdout_rejected(env: dict[str, Any]) -> None:
    with pytest.raises(robustness.RobustnessError, match="stdout"):
        _run(env, FakeR(stdout=b"hi"))
    _no_leftovers(env)


def _tamper_result(env: dict[str, Any]) -> None:
    (env["primary"] / "result.json").write_text("{}")


def _tamper_ev1(env: dict[str, Any]) -> None:
    env["ev1"].write_text("changed\n")


def _tamper_code(env: dict[str, Any]) -> None:
    (env["stats_dir"] / "R" / "model.R").write_text("# changed\n")


def _tamper_versions(env: dict[str, Any]) -> None:
    path = env["primary"] / "manifest.json"
    manifest = json.loads(path.read_text())
    manifest["runtime_versions"]["edgeR"] = "0.0.0"
    path.write_text(json.dumps(manifest))


def _tamper_prepared(env: dict[str, Any]) -> None:
    (env["prepared"] / "counts.tsv").write_text("x\n")


def _bad_centers(env: dict[str, Any]) -> None:
    env["centers"].common_center_flags = lambda *_: {"D00": True}


def _missing_stats(env: dict[str, Any]) -> None:
    (env["stats_dir"] / robustness.RUNNER).unlink()


@pytest.mark.parametrize(
    "tamper",
    [
        _tamper_result,
        _tamper_ev1,
        _tamper_code,
        _tamper_versions,
        _tamper_prepared,
        _bad_centers,
        _missing_stats,
    ],
)
def test_fail_closed(env: dict[str, Any], tamper: Any) -> None:
    tamper(env)
    with pytest.raises(primary.PrimaryError):
        _run(env)
    _no_leftovers(env)


def test_existing_output(env: dict[str, Any]) -> None:
    env["output"].mkdir()
    with pytest.raises(robustness.RobustnessError, match="already exists"):
        _run(env)
    assert not any(env["output"].iterdir())


def test_cli_dispatch(monkeypatch: pytest.MonkeyPatch) -> None:
    seen: list[tuple[Any, ...]] = []
    monkeypatch.setattr(robustness, "run_robustness", lambda *a: seen.append(a))
    args = ["--prepared", "a", "--primary", "b", "--mapping", "c"]
    args += ["--protocol", "d", "--ev1", "e", "--output", "f"]
    assert cli.main(["robustness", *args]) == 0
    assert seen[0][-1] == "Rscript"

    def boom(*_: Any) -> None:
        raise robustness.RobustnessError("bad")

    monkeypatch.setattr(robustness, "run_robustness", boom)
    assert cli.main(["robustness", *args]) == 2
