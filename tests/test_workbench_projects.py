"""Synthetic tests for browser subprojects (no R, no real data)."""

from __future__ import annotations

import json
import stat
from pathlib import Path

import pytest
from diag_fixture import DIAG
from fastapi.testclient import TestClient

from replicell.workbench import api

BASE = "http://127.0.0.1:8765"
HEADERS = {"Origin": BASE, "X-Replicell": "local", "Content-Type": "application/json"}
SHA = "a" * 64
BODY = {
    "counts": "gene\tD1\nG\t1\n",
    "donors": "donor,group\nRAWDONOR,case\n",
    "signature": "gene,direction\nG,up\n",
    "title": "My run",
    "cell_type": "Beta cells",
    "expected": "positive",
}
RUN = BODY | {"protocol_sha256": SHA, "confirmed": True}
AUDIT = {
    "title": "My run",
    "cell_type": "Beta cells",
    "expected": "positive",
    "n_case": 5,
    "n_control": 5,
    "n_genes": 100,
    "n_up": 3,
    "n_down": 2,
    "signature_total": 6,
    "missing_genes": [],
    "covariates": ["age"],
    "df": 7,
    "warnings": [],
    "protocol_sha256": SHA,
}
ROB = {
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
        "total": 10,
        "valid": 10,
        "flips": 0,
        "min": 0.4,
        "max": 0.6,
    },
    "planning": {
        "mde80": 0.9,
        "power_small": 0.1,
        "power_medium": 0.3,
        "power_large": 0.6,
    },
}
FIT = {
    "estimate": 0.5,
    "se": 0.1,
    "df": 7,
    "ci_low": 0.26,
    "ci_high": 0.74,
    "p_value": 0.002,
    "verdict": "supported",
    "r_version": "4.5.3",
    "edger_version": "4.10.7",
    "sandwich_version": "3.1.3",
    "robustness": ROB,
    "diagnostics": DIAG,
}


class Prepared:
    def __init__(self, payload: dict) -> None:
        self.audit = dict(AUDIT, title=payload["title"])


def _client(ws: Path, monkeypatch: pytest.MonkeyPatch, tmp: Path) -> TestClient:
    monkeypatch.setattr(api, "_prepare", Prepared)
    monkeypatch.setattr(api, "_fit", lambda p, r: dict(FIT))
    monkeypatch.setattr(api, "_ready", lambda r: True)
    app = api.create_app(
        workspace=ws, rscript=tmp / "R", archive=tmp / "none", static=tmp / "none"
    )
    return TestClient(app, base_url=BASE)


@pytest.fixture
def client(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> TestClient:
    return _client(tmp_path / "ws", monkeypatch, tmp_path)


def _post(c: TestClient, path: str, body: object, project: str | None = None):
    h = HEADERS | ({"X-Replicell-Project": project} if project is not None else {})
    return c.post(path, content=json.dumps(body), headers=h)


def _runs(c: TestClient, project: str | None = None):
    h = {"X-Replicell-Project": project} if project is not None else {}
    return c.get("/api/runs", headers=h)


def test_create_list_and_isolation(client: TestClient, tmp_path: Path) -> None:
    assert client.get("/api/projects").json() == {"projects": []}
    for name in ("zeta", "alpha-1"):
        r = _post(client, "/api/projects", {"name": name})
        assert r.status_code == 201 and r.json() == {"name": name}
    assert client.get("/api/projects").json() == {"projects": ["alpha-1", "zeta"]}
    root = tmp_path / "ws/projects"
    assert stat.S_IMODE(root.stat().st_mode) == 0o700
    assert stat.S_IMODE((root / "zeta").stat().st_mode) == 0o700

    default = _post(client, "/api/run", RUN).json()
    zeta = _post(client, "/api/run", RUN | {"title": "Z"}, "zeta").json()
    assert _runs(client).json() == [default]  # legacy default unchanged
    assert _runs(client, "zeta").json() == [zeta]
    assert _runs(client, "alpha-1").json() == []
    assert (tmp_path / f"ws/runs/{default['id']}.json").is_file()
    assert (root / f"zeta/runs/{zeta['id']}.json").is_file()
    assert "RAWDONOR" not in json.dumps(zeta)


def test_conflicts_and_invalid_names(client: TestClient) -> None:
    assert _post(client, "/api/projects", {"name": "p"}).status_code == 201
    r = _post(client, "/api/projects", {"name": "p"})
    assert r.status_code == 409
    for bad in ("default", "", "A", "1a", "a/b", "../x", "a" * 41, 5, None):
        assert _post(client, "/api/projects", {"name": bad}).status_code == 400
    assert _post(client, "/api/projects", {"name": "q", "x": 1}).status_code == 422
    assert _post(client, "/api/projects", {}).status_code == 422
    h = {k: v for k, v in HEADERS.items() if k != "X-Replicell"}
    r = client.post("/api/projects", content=json.dumps({"name": "r"}), headers=h)
    assert r.status_code == 403
    h = HEADERS | {"Origin": "http://evil.test"}
    r = client.post("/api/projects", content=json.dumps({"name": "r"}), headers=h)
    assert r.status_code == 403
    assert client.get("/api/projects").json() == {"projects": ["p"]}


@pytest.mark.parametrize(
    ("name", "status"),
    [("nope", 404), ("default", 400), ("../ws", 400), ("A", 400), ("", 400)],
)
def test_bad_selection(client: TestClient, name: str, status: int) -> None:
    assert _runs(client, name).status_code == status
    assert _post(client, "/api/run", RUN, name).status_code == status
    assert _post(client, "/api/audit", BODY, name).status_code == status
    assert _runs(client).json() == []


def test_audit_validates_selection(client: TestClient) -> None:
    _post(client, "/api/projects", {"name": "p"})
    assert _post(client, "/api/audit", BODY, "p").json() == AUDIT
    assert _post(client, "/api/audit", BODY).json() == AUDIT


def test_symlinks_refused(client: TestClient, tmp_path: Path) -> None:
    outside = tmp_path / "outside"
    (outside / "runs").mkdir(parents=True)
    _post(client, "/api/projects", {"name": "real"})
    root = tmp_path / "ws/projects"
    (root / "evil").symlink_to(outside, target_is_directory=True)
    assert _runs(client, "evil").status_code == 400
    assert _post(client, "/api/run", RUN, "evil").status_code == 400
    (root / "real/runs").mkdir()
    (root / "half").mkdir()
    (root / "half/runs").symlink_to(outside, target_is_directory=True)
    assert _runs(client, "half").status_code == 400
    assert client.get("/api/projects").json() == {"projects": ["real"]}
    assert list((outside / "runs").iterdir()) == []


def test_symlinked_root_refused(tmp_path: Path, monkeypatch) -> None:
    ws = tmp_path / "ws"
    ws.mkdir()
    (tmp_path / "elsewhere").mkdir()
    (ws / "projects").symlink_to(tmp_path / "elsewhere", target_is_directory=True)
    c = _client(ws, monkeypatch, tmp_path)
    assert c.get("/api/projects").status_code == 400
    assert _post(c, "/api/projects", {"name": "x"}).status_code == 400
    assert list((tmp_path / "elsewhere").iterdir()) == []


def test_two_workspaces_isolated(tmp_path: Path, monkeypatch) -> None:
    a = _client(tmp_path / "a", monkeypatch, tmp_path)
    b = _client(tmp_path / "b", monkeypatch, tmp_path)
    _post(a, "/api/projects", {"name": "shared"})
    assert b.get("/api/projects").json() == {"projects": []}
    assert _runs(b, "shared").status_code == 404
    _post(a, "/api/run", RUN, "shared")
    assert _post(b, "/api/projects", {"name": "shared"}).status_code == 201
    assert _runs(b, "shared").json() == []


def test_late_response_uses_request_project(client, monkeypatch) -> None:
    _post(client, "/api/projects", {"name": "one"})
    _post(client, "/api/projects", {"name": "two"})

    def slow_fit(prepared: Prepared, rscript: Path) -> dict:
        # Another request selects a different project mid-run.
        assert _runs(client, "two").json() == []
        return dict(FIT)

    monkeypatch.setattr(api, "_fit", slow_fit)
    rec = _post(client, "/api/run", RUN, "one").json()
    assert _runs(client, "one").json() == [rec]
    assert _runs(client, "two").json() == [] and _runs(client).json() == []


def test_run_lock_and_confirmation_with_project(client: TestClient) -> None:
    _post(client, "/api/projects", {"name": "p"})
    r = _post(client, "/api/run", RUN | {"confirmed": False}, "p")
    assert r.status_code == 422
    lock = client.app.state.run_lock
    lock.acquire()
    try:
        assert _post(client, "/api/run", RUN, "p").status_code == 429
    finally:
        lock.release()
    assert _runs(client, "p").json() == []
