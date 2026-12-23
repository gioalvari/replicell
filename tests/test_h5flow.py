"""Tests for the v0.6 H5AD flow (collaborators mocked, no data, no R)."""

from __future__ import annotations

import contextlib
import io
import sys
import types
from pathlib import Path
from typing import Any

import pytest
from diag_fixture import DIAG

from replicell.workbench import h5flow
from replicell.workbench.h5flow import StaleLock, execute

RS = Path("/nonexistent/Rscript")


class FakeStudy:
    def __init__(self, label: str, inner: str = "a" * 64) -> None:
        self._counts = "x" * 10
        self._donors = "y"
        self.inner = inner
        self.label = label

    def audit(self) -> dict[str, Any]:
        return {
            "protocol_sha256": self.inner,
            "n_case": 3,
            "n_control": 4,
            "n_up": 2,
            "n_down": 2,
            "signature_total": 5,
            "warnings": ["w"],
            "covariates": [],
        }

    def run(self, **kw: Any) -> Any:
        assert kw["workspace"] is None and kw["protocol_sha256"] == self.inner

        class Res:
            def export(self, d: Path) -> Path:
                d.mkdir()
                (d / "result.json").write_text('{"estimate": 1.0}')
                (d / "summary.csv").write_text("estimate\n1.0\n")
                return d

        return Res()


class Catalog:
    def __init__(self) -> None:
        self.opened: list[str] = []

    @contextlib.contextmanager
    def open_file(self, fid: str) -> Any:
        self.opened.append(fid)
        yield io.BytesIO(b"")


@pytest.fixture
def mods(monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    state: dict[str, Any] = {"inner": "a" * 64, "fit_error": None}

    h5 = types.ModuleType("replicell.workbench.h5study")

    def build_study(stream: Any, **kw: Any) -> FakeStudy:
        if kw["spec"]["layer"] == "bad":
            raise ValueError("/secret/path donor123")
        return FakeStudy(kw["spec"]["label"], state["inner"])

    h5.build_study = build_study  # type: ignore[attr-defined]
    ps = types.ModuleType("replicell.paired_score")

    def pair_audit(study: FakeStudy) -> dict[str, Any]:
        return {**study.audit(), "n_pairs": state.get("n_pairs", 8)}

    def fit_pairs(study: FakeStudy, rscript: Path) -> dict[str, Any]:
        if state["fit_error"]:
            raise state["fit_error"]
        return {
            "estimate": 0.5,
            "se": 0.1,
            "ci_low": 0.3,
            "ci_high": 0.7,
            "df": 7,
            "p_value": 0.01,
            "sign_p_value": 0.07,
            "loo_min": 0.4,
            "loo_max": 0.6,
            "loo_flips": 0,
            "n_pairs": 8,
            "verdict": "supported",
            "r_version": "4.4",
            "edger_version": "4",
            "diagnostics": DIAG,
        }

    ps.pair_audit = pair_audit  # type: ignore[attr-defined]
    ps.fit_pairs = fit_pairs  # type: ignore[attr-defined]
    ma = types.ModuleType("replicell.multi_audit")

    def snapshot_studies(entries: list[Any], **kw: Any) -> Any:
        rows = [{"label": lab, **st.audit()} for lab, st in entries]
        return (
            {"protocol_sha256": "b" * 64, "studies": rows, "blockers": []},
            [st for _, st in entries],
        )

    ma.snapshot_studies = snapshot_studies  # type: ignore[attr-defined]
    ms = types.ModuleType("replicell.multistudy")
    ms.run_snapshot = lambda a, s, **kw: {"pooled": None}  # type: ignore[attr-defined]
    ms.export_texts = lambda r: {"summary.json": "{}"}  # type: ignore[attr-defined]
    for name, mod in (
        ("replicell.workbench.h5study", h5),
        ("replicell.paired_score", ps),
        ("replicell.multi_audit", ma),
        ("replicell.multistudy", ms),
    ):
        monkeypatch.setitem(sys.modules, name, mod)
    return state


def spec(i: int = 0, **kw: Any) -> dict[str, Any]:
    base = {
        "id": f"id{i}",
        "label": f"cohort-{i}",
        "layer": "raw.X",
        "gene_key": None,
        "donor": "donor_id",
        "group": "diagnosis",
        "case": "T2D",
        "control": "ND",
        "cell_type_key": "cell_type",
        "covariates": [],
    }
    base.update(kw)
    return base


def body(n: int = 1, design: str = "independent", **kw: Any) -> dict[str, Any]:
    b = {
        "title": "Example",
        "contrast": "Disease minus healthy",
        "expected": "positive",
        "cell_type": "beta",
        "design": design,
        "signature": "gene\tdirection\nA\tup\n",
        "independence": "reviewed",
        "comparability": "reviewed",
        "studies": [spec(i) for i in range(n)],
    }
    b.update(kw)
    return b


def go(b: dict[str, Any], run: bool = False, project: str = "p") -> dict[str, Any]:
    return execute(Catalog(), b, project=project, rscript=RS, run=run)


def test_single_audit_and_run(mods: dict[str, Any]) -> None:
    a = go(body())
    assert a["kind"] == "single" and a["blockers"] == []
    assert a["studies"][0]["n_case"] == 3
    r = go(body(confirmed=True, protocol_sha256=a["protocol_sha256"]), run=True)
    assert r["result"] == {"estimate": 1.0}
    assert set(r["files"]) == {"result.json", "summary.csv"}


def test_digest_binds_project_and_inner(mods: dict[str, Any]) -> None:
    a = go(body())
    assert go(body(), project="q")["protocol_sha256"] != a["protocol_sha256"]
    with pytest.raises(StaleLock):
        go(
            body(confirmed=True, protocol_sha256=a["protocol_sha256"]),
            run=True,
            project="q",
        )
    mods["inner"] = "c" * 64
    with pytest.raises(StaleLock):
        go(body(confirmed=True, protocol_sha256=a["protocol_sha256"]), run=True)


def test_blocked_and_defaults(mods: dict[str, Any]) -> None:
    b = body()
    del b["independence"], b["comparability"]
    a = go(b)
    assert "independence_unverified" in a["blockers"]
    with pytest.raises(ValueError, match="blockers"):
        go(dict(b, confirmed=True, protocol_sha256=a["protocol_sha256"]), run=True)


@pytest.mark.parametrize(
    "mutate",
    [
        lambda b: b.update(extra=1),
        lambda b: b.update(confirmed=True),
        lambda b: b.update(title="x" * 101),
        lambda b: b.update(expected="up"),
        lambda b: b["studies"].append(spec(0, label="other")),
        lambda b: b["studies"].append(spec(1, label="cohort-0")),
        lambda b: b["studies"][0].update(label="Bad"),
        lambda b: b["studies"][0].update(case="ND"),
        lambda b: b["studies"][0].update(covariates=["donor_id"]),
        lambda b: b["studies"][0].pop("gene_key"),
        lambda b: b.update(studies=[spec(i) for i in range(31)]),
    ],
)
def test_strict_validation(mods: dict[str, Any], mutate: Any) -> None:
    b = body()
    mutate(b)
    with pytest.raises(ValueError):
        go(b)


def test_errors_scrubbed(mods: dict[str, Any]) -> None:
    b = body()
    b["studies"][0]["layer"] = "bad"
    with pytest.raises(ValueError) as exc:
        go(b)
    assert "secret" not in str(exc.value) and "id0" not in str(exc.value)


def test_run_requires_confirmation(mods: dict[str, Any]) -> None:
    a = go(body())
    with pytest.raises(ValueError):
        go(body(confirmed=False, protocol_sha256=a["protocol_sha256"]), run=True)
    with pytest.raises(ValueError):
        go(body(confirmed=True, protocol_sha256="z"), run=True)


def test_multi(mods: dict[str, Any]) -> None:
    a = go(body(2))
    assert a["kind"] == "multi" and len(a["studies"]) == 2
    r = go(body(2, confirmed=True, protocol_sha256=a["protocol_sha256"]), run=True)
    assert r["files"] == {"summary.json": "{}"}


def test_paired(mods: dict[str, Any]) -> None:
    a = go(body(design="paired"))
    assert a["kind"] == "paired" and a["studies"][0]["n_case"] == 8
    r = go(
        body(design="paired", confirmed=True, protocol_sha256=a["protocol_sha256"]),
        run=True,
    )
    assert r["result"]["contrast"] == "Disease minus healthy"
    assert r["files"]["summary.csv"].splitlines()[0].startswith("n_pairs,estimate")
    with pytest.raises(ValueError):
        go(body(2, design="paired"))
    b = body(design="paired")
    b["studies"][0]["covariates"] = ["age"]
    with pytest.raises(ValueError):
        go(b)
    mods["n_pairs"] = 5
    with pytest.raises(ValueError):
        go(body(design="paired"))


def test_paired_engine_error(mods: dict[str, Any]) -> None:
    a = go(body(design="paired"))
    mods["fit_error"] = OSError("/path")
    with pytest.raises(RuntimeError) as exc:
        go(
            body(design="paired", confirmed=True, protocol_sha256=a["protocol_sha256"]),
            run=True,
        )
    assert "/path" not in str(exc.value)


def test_footprint_cap(mods: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(h5flow, "MAX_FOOTPRINT", 15)
    with pytest.raises(ValueError, match="size limit"):
        go(body(2))
