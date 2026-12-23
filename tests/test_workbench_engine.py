"""Tests for the workbench R engine bridge (synthetic, R-free)."""

from __future__ import annotations

import stat
from pathlib import Path
from typing import Any

import pytest
from diag_fixture import DIAG, sidecar

from replicell.workbench import engine

HEADER = "\t".join(engine.COLUMNS)
GOOD = "0.5\t0.1\t10\t0.28\t0.72\t0.0005\t4.3.2\t4.0.16\t3.1-0"
SIDE = (
    "kind\\tindex\\tstatus\\ta\\tb\\tc\\td\\te\\n"
    "unadjusted\\t0\\tok\\t0.4\\t0.1\\t0.7\\tNA\\tNA\\n"
    "loo\\t0\\tcomplete\\t14\\t14\\t0\\t0.3\\t0.6\\n"
    "planning\\t0\\tok\\t0.9\\t0.1\\t0.4\\t0.75\\tNA\\n"
)
ROBUST = {
    "version": 1,
    "variants": [
        {
            "kind": "unadjusted",
            "index": 0,
            "status": "ok",
            "estimate": 0.4,
            "ci_low": 0.1,
            "ci_high": 0.7,
        }
    ],
    "loo": {
        "status": "complete",
        "total": 14,
        "valid": 14,
        "flips": 0,
        "min": 0.3,
        "max": 0.6,
    },
    "planning": {
        "mde80": 0.9,
        "power_small": 0.1,
        "power_medium": 0.4,
        "power_large": 0.75,
    },
}


class FakePrepared:
    def __init__(self, expected: str = "positive", df: int = 10) -> None:
        self.audit: dict[str, Any] = {
            "expected": expected,
            "df": df,
            "n_case": 7,
            "n_control": 7,
            "n_genes": 100,
            "covariates": ["age"],
        }
        self.written: Path | None = None

    def write(self, directory: Path) -> None:
        self.written = directory
        (directory / "counts.tsv").write_text("gene\tD001\nG000001\t3\n")


def _script(tmp_path: Path, body: str) -> Path:
    exe = tmp_path / "Rscript"
    exe.write_text("#!/bin/sh\n" + body)
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
    return exe


@pytest.fixture
def scripts(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    d = tmp_path / "stats"
    (d / "R").mkdir(parents=True)
    (d / "workbench.R").write_text("# fake\n")
    (d / "R" / "score.R").write_text("# fake\n")
    monkeypatch.setattr(engine, "WORKBENCH_SCRIPT", d / "workbench.R")
    monkeypatch.setattr(engine, "SCORE_SCRIPT", d / "R" / "score.R")
    return d


def _writer(tmp_path: Path, row: str, extra: str = "", side: str | None = SIDE) -> Path:
    content = f"{HEADER}\\n{row}\\n"
    diag = sidecar().replace("\t", "\\t").replace("\n", "\\n")
    write_side = f'printf "{diag}" > "$6"\n'
    write_side += "" if side is None else f'printf "{side}" > "$5"\n'
    return _script(
        tmp_path,
        f'[ "$1" = "--vanilla" ] || exit 9\n'
        f'[ -f "$3/counts.tsv" ] || exit 8\n'
        f'[ "$(dirname "$4")" = "$(dirname "$5")" ] || exit 6\n'
        f'[ "$#" -eq 6 ] || exit 5\n{extra}'
        f'printf "{content}" > "$4"\n{write_side}echo secret-donor >&2\n',
    )


def test_ready_true_and_false(tmp_path: Path, scripts: Path) -> None:
    assert engine.ready(_script(tmp_path, "exit 0\n"))
    assert not engine.ready(tmp_path / "missing")
    bad = tmp_path / "b"
    bad.mkdir()
    assert not engine.ready(_script(bad, "exit 1\n"))


def test_ready_requires_scripts(tmp_path: Path, scripts: Path) -> None:
    (scripts / "R" / "score.R").unlink()
    assert not engine.ready(_script(tmp_path, "exit 0\n"))


def test_fit_success_and_cleanup(tmp_path: Path, scripts: Path) -> None:
    prep = FakePrepared()
    out = engine.fit(prep, _writer(tmp_path, GOOD))
    assert out == {
        "estimate": 0.5,
        "se": 0.1,
        "df": 10,
        "ci_low": 0.28,
        "ci_high": 0.72,
        "p_value": 0.0005,
        "r_version": "4.3.2",
        "edger_version": "4.0.16",
        "sandwich_version": "3.1-0",
        "verdict": "supported",
        "robustness": ROBUST,
        "diagnostics": DIAG,
    }
    assert prep.written is not None and not prep.written.exists()


def test_fit_env_is_minimal(
    tmp_path: Path, scripts: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("AWS_SECRET_ACCESS_KEY", "fake")
    exe = _writer(tmp_path, GOOD, '[ -z "$AWS_SECRET_ACCESS_KEY" ] || exit 7\n')
    assert engine.fit(FakePrepared(), exe)["verdict"] == "supported"


@pytest.mark.parametrize(
    ("expected", "row", "verdict"),
    [
        ("negative", GOOD, "opposite"),
        (
            "positive",
            "0.1\t0.1\t10\t-0.1\t0.3\t0.3\t4.3.2\t4.0.16\t3.1-0",
            "inconclusive",
        ),
        (
            "negative",
            "-0.5\t0.1\t10\t-0.7\t-0.3\t0.01\t4.3.2\t4.0.16\t3.1-0",
            "supported",
        ),
    ],
)
def test_verdicts(expected: str, row: str, verdict: str) -> None:
    text = f"{HEADER}\n{row}\n"
    assert (
        engine.parse_output(text, {"expected": expected, "df": 10})["verdict"]
        == verdict
    )


@pytest.mark.parametrize(
    "text",
    [
        "",
        f"{HEADER}\n",
        f"{HEADER}\n{GOOD}\n{GOOD}\n",
        f"estimate\tse\n{GOOD}\n",
        f"{HEADER}\n{GOOD}\textra\n",
        f"{HEADER}\n{GOOD.replace('0.5', 'nan', 1)}\n",
        f"{HEADER}\n{GOOD.replace('0.5', 'Inf', 1)}\n",
        f"{HEADER}\n{GOOD.replace('\t0.1\t', '\t0\t', 1)}\n",
        f"{HEADER}\n{GOOD.replace('\t10\t', '\t9\t', 1)}\n",
        f"{HEADER}\n{GOOD.replace('\t10\t', '\t10.5\t', 1)}\n",
        f"{HEADER}\n{GOOD.replace('0.28', '0.9')}\n",
        f"{HEADER}\n{GOOD.replace('0.0005', '1.5')}\n",
        f"{HEADER}\n{GOOD.replace('4.3.2', 'abc')}\n",
        f"{HEADER}\n{GOOD.replace('3.1-0', '')}\n",
    ],
)
def test_parse_rejects(text: str) -> None:
    with pytest.raises(RuntimeError) as err:
        engine.parse_output(text, {"expected": "positive", "df": 10})
    assert "donor" not in str(err.value)


@pytest.mark.parametrize(
    "audit", [{"expected": "x", "df": 10}, {"expected": "positive", "df": True}, {}]
)
def test_parse_rejects_bad_audit(audit: dict[str, Any]) -> None:
    with pytest.raises(RuntimeError):
        engine.parse_output(f"{HEADER}\n{GOOD}\n", audit)


def test_fit_failures_are_controlled(tmp_path: Path, scripts: Path) -> None:
    with pytest.raises(RuntimeError, match="unavailable"):
        engine.fit(FakePrepared(), tmp_path / "missing")
    for i, body in enumerate(["echo donor-X >&2\nexit 1\n", "exit 0\n"]):
        d = tmp_path / f"f{i}"
        d.mkdir()
        with pytest.raises(RuntimeError) as err:
            engine.fit(FakePrepared(), _script(d, body))
        assert "donor" not in str(err.value)


def test_fit_timeout(
    tmp_path: Path, scripts: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(engine, "FIT_TIMEOUT_S", 0.2)
    with pytest.raises(RuntimeError, match="timed out"):
        engine.fit(FakePrepared(), _script(tmp_path, "exec /bin/sleep 5\n"))


def test_fit_missing_workbench_script(tmp_path: Path, scripts: Path) -> None:
    (scripts / "workbench.R").unlink()
    with pytest.raises(RuntimeError, match="unavailable"):
        engine.fit(FakePrepared(), _writer(tmp_path, GOOD))


@pytest.mark.parametrize(
    "side",
    [
        None,
        "",
        SIDE.replace("complete", "partial"),
        SIDE.replace("unadjusted", "omit"),
        SIDE.replace("\\t14\\t14", "\\t13\\t13"),
    ],
)
def test_fit_fails_closed_on_bad_sidecar(
    tmp_path: Path, scripts: Path, side: str | None
) -> None:
    with pytest.raises(RuntimeError) as err:
        engine.fit(FakePrepared(), _writer(tmp_path, GOOD, side=side))
    assert "donor" not in str(err.value)
