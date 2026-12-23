"""Equivalence and refusal tests for server-side multi-study snapshots."""

from __future__ import annotations

import sys
import types
from pathlib import Path
from typing import Any

import pytest

from replicell import multi_audit, multistudy
from replicell.sdk import Study
from tests.test_multi_audit import _manifest, _study

FIELDS = {
    "title": "Synthetic multi",
    "contrast": "case minus control",
    "independence": "reviewed",
    "comparability": "reviewed",
}
RT = {"r_version": "4.4.1", "edger_version": "4.0", "sandwich_version": "3.1"}


def _loaded(root: Path, cfgs: list[tuple[str, str]]) -> list[tuple[str, Study]]:
    return [(lab, Study.from_yaml(root / cfg)) for lab, cfg in cfgs]


@pytest.fixture
def pair(tmp_path: Path) -> list[tuple[str, str]]:
    return [
        ("alpha", _study(tmp_path, "a", prefix="a", seed=1)),
        ("beta", _study(tmp_path, "b", prefix="b", seed=2)),
    ]


def test_equivalent_to_manifest(tmp_path: Path, pair: list) -> None:
    agg, _ = multi_audit.snapshot(_manifest(tmp_path, pair))
    agg2, studies = multi_audit.snapshot_studies(_loaded(tmp_path, pair), **FIELDS)
    assert agg2 == agg and len(studies) == 2


def test_equivalent_blockers(tmp_path: Path) -> None:
    cfgs = [
        ("alpha", _study(tmp_path, "a", prefix="x", seed=1)),
        ("beta", _study(tmp_path, "b", prefix="X", seed=2)),
    ]
    agg, _ = multi_audit.snapshot(_manifest(tmp_path, cfgs, independence="unknown"))
    agg2, _ = multi_audit.snapshot_studies(
        _loaded(tmp_path, cfgs), **{**FIELDS, "independence": "unknown"}
    )
    assert agg2 == agg
    assert "donor_id_collision" in agg2["blockers"]


@pytest.mark.parametrize(
    ("mutate", "msg"),
    [
        (lambda e: [("Bad", e[0][1]), e[1]], "label"),
        (lambda e: [e[0], ("alpha", e[1][1])], "duplicated"),
        (lambda e: [e[0]], "entries"),
        (lambda e: [e[0], ("beta", object())], "invalid"),
        (lambda e: [e[0], ["beta", e[1][1]]], "pair"),
    ],
)
def test_refuses_bad_entries(tmp_path: Path, pair: list, mutate, msg: str) -> None:
    with pytest.raises(ValueError, match=msg):
        multi_audit.snapshot_studies(mutate(_loaded(tmp_path, pair)), **FIELDS)


def test_refuses_bad_fields(tmp_path: Path, pair: list) -> None:
    with pytest.raises(ValueError, match="independence"):
        multi_audit.snapshot_studies(
            _loaded(tmp_path, pair), **{**FIELDS, "independence": "yes"}
        )


class _Res:
    def __init__(self, rec: dict[str, Any]) -> None:
        self._rec = rec

    def to_dict(self) -> dict[str, Any]:
        return dict(self._rec)


class _Fake:
    def __init__(self, digest: str) -> None:
        self.digest, self.calls = digest, 0

    def run(self, **kw: Any) -> _Res:
        self.calls += 1
        return _Res(
            {
                "protocol_sha256": kw["protocol_sha256"],
                "estimate": -0.2,
                "se": 0.1,
                "df": 8,
                "p_value": 0.04,
                "ci_low": -0.4,
                "ci_high": 0.0,
                "verdict": "replicated",
                **RT,
            }
        )


def _audit(blockers: tuple[str, ...] = ()) -> tuple[dict[str, Any], list[_Fake]]:
    studies = [_Fake("b" * 64), _Fake("c" * 64)]
    rows = [
        {
            "label": lab,
            "protocol_sha256": s.digest,
            "n_up": 1,
            "n_down": 1,
            "signature_total": 2,
            "expected": "positive",
        }
        for lab, s in zip(("alpha", "beta"), studies, strict=True)
    ]
    audit = {"protocol_sha256": "a" * 64, "blockers": list(blockers), "studies": rows}
    return audit, studies


@pytest.fixture
def fakes(monkeypatch) -> None:
    meta = types.ModuleType("replicell.meta")
    meta.synthesize = lambda rows: {"pooled": None, "leave_one_out": [], "notes": []}
    forest = types.ModuleType("replicell.forest")
    forest.render_forest = lambda r: ("<html></html>", "<svg/>")
    for name, mod in (("meta", meta), ("forest", forest)):
        monkeypatch.setitem(sys.modules, f"replicell.{name}", mod)
        monkeypatch.setattr(f"replicell.{name}", mod, raising=False)


def test_run_snapshot_in_memory(fakes, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    audit, studies = _audit()
    res = multistudy.run_snapshot(
        audit, studies, protocol_sha256="a" * 64, confirmed=True
    )
    assert [r["estimate"] for r in res["studies"]] == [-0.2, -0.2]
    assert list(tmp_path.iterdir()) == []
    texts = multistudy.export_texts(res)
    assert set(texts) == {
        "summary.json",
        "estimates.csv",
        "leave-one-out.csv",
        "report.html",
        "forest.svg",
    }
    assert texts["leave-one-out.csv"].strip() == "omitted,estimate,ci_low,ci_high,tau2"


@pytest.mark.parametrize(
    ("kw", "blockers"),
    [
        ({"protocol_sha256": "0" * 64, "confirmed": True}, ()),
        ({"protocol_sha256": "a" * 64, "confirmed": "yes"}, ()),
        ({"protocol_sha256": "a" * 64, "confirmed": True}, ("declared_overlap",)),
    ],
)
def test_run_snapshot_refuses_before_fit(fakes, kw, blockers) -> None:
    audit, studies = _audit(blockers)
    with pytest.raises(multistudy.MultiStudyError):
        multistudy.run_snapshot(audit, studies, **kw)
    assert all(s.calls == 0 for s in studies)


def test_run_snapshot_inconsistent(fakes) -> None:
    audit, studies = _audit()
    with pytest.raises(multistudy.MultiStudyError):
        multistudy.run_snapshot(
            audit, studies[:1], protocol_sha256="a" * 64, confirmed=True
        )
    assert studies[0].calls == 0
