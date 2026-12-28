"""Opt-in end-to-end test of the local workbench API (FastAPI + R engine).

Runs only when ``REPLICELL_TEST_RSCRIPT`` points to an Rscript with edgeR and
sandwich. Inputs are the fully synthetic demo files in
``workbench/public/demo``; expected values come from ``docs/workbench-demo.md``.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

import pytest

RSCRIPT_ENV = os.environ.get("REPLICELL_TEST_RSCRIPT")
pytestmark = pytest.mark.skipif(
    not RSCRIPT_ENV, reason="REPLICELL_TEST_RSCRIPT not set"
)

ROOT = Path(__file__).resolve().parents[1]
DEMO = ROOT / "workbench" / "public" / "demo"
BASE = "http://127.0.0.1:8765"
HEADERS = {"Origin": BASE, "X-Replicell": "local"}
TOL = 1e-6
EXPECTED = {
    "estimate": 0.3076629737,
    "se": 0.1576172712,
    "p_value": 0.07032767105,
    "ci_low": -0.0289918194,
    "ci_high": 0.6443177667,
}


def _payload() -> dict[str, Any]:
    return {
        "counts": (DEMO / "counts.tsv").read_text(encoding="utf-8"),
        "donors": (DEMO / "donors.tsv").read_text(encoding="utf-8"),
        "signature": (DEMO / "signature.tsv").read_text(encoding="utf-8"),
        "title": "Synthetic demo",
        "cell_type": "Demo cells",
        "expected": "positive",
    }


@pytest.fixture
def client(tmp_path: Path) -> Any:
    from fastapi.testclient import TestClient

    from replicell.workbench.api import create_app

    archive = tmp_path / "archive"
    static = tmp_path / "static"
    archive.mkdir()
    static.mkdir()
    (archive / "Replicell.html").write_text("<html>stub</html>", encoding="utf-8")
    (archive / "T2D.html").write_text("<html>stub</html>", encoding="utf-8")
    (static / "index.html").write_text("<html>stub</html>", encoding="utf-8")
    app = create_app(
        workspace=tmp_path / "workspace",
        rscript=Path(str(RSCRIPT_ENV)),
        archive=archive,
        static=static,
    )
    with TestClient(app, base_url=BASE) as test_client:
        yield test_client


def _no_donor_ids(text: str) -> None:
    assert "demo_" not in text


def test_demo_audit_run_history_and_lock(client: Any, tmp_path: Path) -> None:
    status = client.get("/api/status").json()
    assert status["engine_ready"] is True

    payload = _payload()
    audit_resp = client.post("/api/audit", json=payload, headers=HEADERS)
    assert audit_resp.status_code == 200, audit_resp.text
    _no_donor_ids(audit_resp.text)
    audit = audit_resp.json()
    assert (audit["n_case"], audit["n_control"]) == (13, 11)
    assert (audit["n_genes"], audit["n_up"], audit["n_down"]) == (232, 6, 6)
    assert audit["signature_total"] == 12
    assert audit["missing_genes"] == []
    assert audit["covariates"] == ["age"]
    assert audit["df"] == 21
    for key in ("estimate", "se", "p_value", "verdict"):
        assert key not in audit
    lock = audit["protocol_sha256"]

    # Edited input with the old lock must be rejected before fitting.
    edited = dict(payload, title="Synthetic demo edited")
    mismatch = client.post(
        "/api/run",
        json={**edited, "protocol_sha256": lock, "confirmed": True},
        headers=HEADERS,
    )
    assert mismatch.status_code == 409
    _no_donor_ids(mismatch.text)

    run_resp = client.post(
        "/api/run",
        json={**payload, "protocol_sha256": lock, "confirmed": True},
        headers=HEADERS,
    )
    assert run_resp.status_code == 200, run_resp.text
    _no_donor_ids(run_resp.text)
    run = run_resp.json()
    assert run["df"] == pytest.approx(14.649453, abs=TOL)
    for key, value in EXPECTED.items():
        assert run[key] == pytest.approx(value, abs=TOL), key
    assert run["verdict"] == "inconclusive"
    assert run["protocol_sha256"] == lock
    for key in ("id", "created_utc", "r_version", "edger_version", "sandwich_version"):
        assert run[key]

    history_resp = client.get("/api/runs")
    assert history_resp.status_code == 200
    _no_donor_ids(history_resp.text)
    history = history_resp.json()
    assert len(history) == 1
    assert history[0]["id"] == run["id"]
    assert history[0]["estimate"] == pytest.approx(EXPECTED["estimate"], abs=TOL)

    # Nothing persisted in the workspace may contain raw donor identifiers.
    workspace = tmp_path / "workspace"
    for path in workspace.rglob("*"):
        if path.is_file():
            data = path.read_bytes()
            assert b"demo_" not in data, path.name
            if path.suffix == ".json":
                json.loads(data)


def test_post_requires_local_headers(client: Any) -> None:
    resp = client.post("/api/audit", json=_payload())
    assert resp.status_code in (400, 403)
    resp = client.post(
        "/api/audit",
        json=_payload(),
        headers={"Origin": "http://evil.example", "X-Replicell": "local"},
    )
    assert resp.status_code in (400, 403)
