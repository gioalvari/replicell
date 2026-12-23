"""Tests for replicell.multistudy with synthetic stubs (no R, no patient data)."""

from __future__ import annotations

import csv
import json
import sys
import types
from pathlib import Path
from typing import Any

import pytest

from replicell import multistudy

DIGEST = "a" * 64
RT = {"r_version": "4.4.1", "edger_version": "4.0", "sandwich_version": "3.1"}


class FakeResult:
    """Mimics replicell.sdk.AnalysisResult (record / to_dict)."""

    def __init__(self, record: dict[str, Any]) -> None:
        self._record = dict(record)

    @property
    def record(self) -> dict[str, Any]:
        return dict(self._record)

    def to_dict(self) -> dict[str, Any]:
        return self.record


class Stub:
    def __init__(self, digest: str, fail: bool = False, rt: dict | None = None):
        self.digest, self.fail, self.rt, self.calls = digest, fail, rt or RT, 0

    def run(self, **kw: Any) -> FakeResult:
        self.calls += 1
        assert kw == {
            "protocol_sha256": self.digest,
            "confirmed": True,
            "rscript": None,
            "workspace": None,
        }
        if self.fail:
            raise RuntimeError("fit failed")
        return FakeResult(
            {
                "protocol_sha256": self.digest,
                "estimate": -0.5,
                "se": 0.1,
                "df": 10,
                "p_value": 0.01,
                "ci_low": 0.3,
                "ci_high": 0.7,
                "verdict": "replicated",
                "secret_path": "/private/x",
                **self.rt,
            }
        )


def _install(monkeypatch, studies, blockers=(), n_up=1):
    rows = [
        {
            "label": f"=S{i}" if i == 0 else f"S{i}",
            "protocol_sha256": s.digest,
            "n_case": 3,
            "n_control": 3,
            "cell_type": "T",
            "expected": "up",
            "covariates": [],
            "n_up": n_up,
            "n_down": 1,
            "signature_total": 2,
            "warnings": [],
        }
        for i, s in enumerate(studies)
    ]
    audit = {
        "version": 1,
        "method_version": "m1",
        "title": "t",
        "contrast": "c",
        "independence": "manual",
        "comparability": "partial proxy declared",
        "studies": rows,
        "blockers": list(blockers),
        "protocol_sha256": DIGEST,
    }
    ma = types.ModuleType("replicell.multi_audit")
    ma.snapshot = lambda path: (audit, studies)
    meta = types.ModuleType("replicell.meta")
    meta.synthesize = lambda rows: {
        "pooled": None,
        "leave_one_out": [
            {
                "omitted": "S1",
                "estimate": -0.4,
                "ci_low": -0.9,
                "ci_high": 0.1,
                "tau2": 0.0,
            }
        ],
        "notes": ["k=2"],
    }
    forest = types.ModuleType("replicell.forest")
    forest.render_forest = lambda r: ("<html></html>", "<svg/>")
    for name, mod in (("multi_audit", ma), ("meta", meta), ("forest", forest)):
        monkeypatch.setitem(sys.modules, f"replicell.{name}", mod)
        monkeypatch.setattr(f"replicell.{name}", mod, raising=False)
    return audit


def test_audit_and_run_exports(monkeypatch, tmp_path: Path) -> None:
    studies = [Stub("b" * 64), Stub("c" * 64)]
    _install(monkeypatch, studies)
    assert multistudy.audit_many("m.yaml")["protocol_sha256"] == DIGEST
    out = tmp_path / "out"
    res = multistudy.run_many(
        "m.yaml", protocol_sha256=DIGEST, confirmed=True, output=out
    )
    assert res["pooled"] is None and "secret_path" not in res["studies"][0]
    assert any("Research use only" in n for n in res["notes"])
    assert not any("Partial proxy" in n for n in res["notes"])
    assert oct(out.stat().st_mode & 0o777) == "0o700"
    names = {p.name for p in out.iterdir()}
    assert names == {
        "summary.json",
        "estimates.csv",
        "leave-one-out.csv",
        "report.html",
        "forest.svg",
        "SHA256SUMS",
    }
    assert all((p.stat().st_mode & 0o777) == 0o600 for p in out.iterdir())
    rows = list(csv.DictReader((out / "estimates.csv").open()))
    assert rows[0]["label"] == "'=S0"
    assert rows[0]["estimate"] == "-0.5"
    loo = (out / "leave-one-out.csv").read_text().splitlines()
    assert loo[0] == "omitted,estimate,ci_low,ci_high,tau2"
    assert loo[1] == "S1,-0.4,-0.9,0.1,0.0"
    assert json.loads((out / "summary.json").read_text())["protocol_sha256"] == DIGEST


@pytest.mark.parametrize(
    ("kw", "blockers"),
    [
        ({"protocol_sha256": "0" * 64, "confirmed": True}, ()),
        ({"protocol_sha256": DIGEST, "confirmed": 1}, ()),
        ({"protocol_sha256": DIGEST, "confirmed": True}, ("bad",)),
    ],
)
def test_refusals_before_fit(monkeypatch, tmp_path, kw, blockers) -> None:
    studies = [Stub("b" * 64), Stub("c" * 64)]
    _install(monkeypatch, studies, blockers)
    with pytest.raises(multistudy.MultiStudyError):
        multistudy.run_many("m", output=tmp_path / "o", **kw)
    assert all(s.calls == 0 for s in studies)
    assert not (tmp_path / "o").exists()


def test_existing_or_dangling_output(monkeypatch, tmp_path) -> None:
    studies = [Stub("b" * 64), Stub("c" * 64)]
    _install(monkeypatch, studies)
    link = tmp_path / "link"
    link.symlink_to(tmp_path / "missing")
    for out in (tmp_path, link):
        with pytest.raises(multistudy.MultiStudyError):
            multistudy.run_many("m", protocol_sha256=DIGEST, confirmed=True, output=out)
    assert studies[0].calls == 0


@pytest.mark.parametrize(
    "studies",
    [
        [Stub("b" * 64), Stub("c" * 64, fail=True)],
        [Stub("b" * 64), Stub("c" * 64, rt={**RT, "r_version": "4.3"})],
    ],
)
def test_fit_failure_or_runtime_mismatch(monkeypatch, tmp_path, studies) -> None:
    _install(monkeypatch, studies)
    with pytest.raises(multistudy.MultiStudyError):
        multistudy.run_many(
            "m", protocol_sha256=DIGEST, confirmed=True, output=tmp_path / "o"
        )
    assert not (tmp_path / "o").exists()


def test_digest_mismatch_from_fit(monkeypatch, tmp_path) -> None:
    s = Stub("b" * 64)
    s.run = lambda **kw: FakeResult({"protocol_sha256": "z", **RT})  # type: ignore[method-assign]
    _install(monkeypatch, [s, Stub("c" * 64)])
    with pytest.raises(multistudy.MultiStudyError):
        multistudy.run_many(
            "m", protocol_sha256=DIGEST, confirmed=True, output=tmp_path / "o"
        )


def test_export_error_cleans_up(monkeypatch, tmp_path) -> None:
    _install(monkeypatch, [Stub("b" * 64), Stub("c" * 64)])

    def boom(path, text):
        raise OSError("disk")

    monkeypatch.setattr(multistudy, "_write", boom)
    with pytest.raises(OSError):
        multistudy.run_many(
            "m", protocol_sha256=DIGEST, confirmed=True, output=tmp_path / "o"
        )
    assert not (tmp_path / "o").exists()


def test_partial_proxy_from_counts(monkeypatch, tmp_path) -> None:
    _install(monkeypatch, [Stub("b" * 64), Stub("c" * 64)], n_up=0)
    res = multistudy.run_many(
        "m", protocol_sha256=DIGEST, confirmed=True, output=tmp_path / "o"
    )
    assert any("Partial proxy" in n for n in res["notes"])


@pytest.mark.parametrize("bad", ["", "  ", None])
def test_empty_runtime_rejected(monkeypatch, tmp_path, bad) -> None:
    rt = {**RT, "edger_version": bad}
    _install(monkeypatch, [Stub("b" * 64, rt=rt), Stub("c" * 64, rt=rt)])
    with pytest.raises(multistudy.MultiStudyError):
        multistudy.run_many(
            "m", protocol_sha256=DIGEST, confirmed=True, output=tmp_path / "o"
        )
    assert not (tmp_path / "o").exists()


def test_fit_error_does_not_leak(monkeypatch, tmp_path) -> None:
    s = Stub("c" * 64)

    def run(**kw):
        raise RuntimeError("/private/patient/secret-id")

    s.run = run  # type: ignore[method-assign]
    _install(monkeypatch, [Stub("b" * 64), s])
    with pytest.raises(multistudy.MultiStudyError) as info:
        multistudy.run_many(
            "m", protocol_sha256=DIGEST, confirmed=True, output=tmp_path / "o"
        )
    assert "secret-id" not in str(info.value)
    assert info.value.__cause__ is None and info.value.__suppress_context__
