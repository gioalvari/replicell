"""Synthetic tests for the H5AD workbench routes (catalog and flow mocked)."""

from __future__ import annotations

import json
import sys
import threading
import types
from pathlib import Path
from typing import Any

import pytest
from fastapi.testclient import TestClient

from replicell.workbench import api

BASE = "http://127.0.0.1:8765"
HEADERS = {"Origin": BASE, "X-Replicell": "local", "Content-Type": "application/json"}
SHA = "c" * 64
HIDDEN_PATH = "/private/secret/cohort.h5ad"
FILES = [{"id": "opaque1", "name": "cohort-a.h5ad", "size": 10, "path": HIDDEN_PATH}]
INSPECT = {
    "n_obs": 3,
    "n_vars": 2,
    "obs_keys": ["donor_id"],
    "layers": [{"name": "raw.X", "n_vars": 2, "var_keys": ["gene"]}],
}
REQ = {"title": "Synthetic", "studies": [{"id": "opaque1", "label": "cohort-a"}]}


class FakeCatalog:
    def __init__(self, root: Path | None) -> None:
        self.enabled = root is not None
        self.thread: str | None = None

    def list_files(self) -> list[dict[str, Any]]:
        return [dict(f) for f in FILES]

    def inspect(self, file_id: str) -> dict[str, Any]:
        self.thread = threading.current_thread().name
        if file_id != "opaque1":
            raise ValueError(f"no such file {HIDDEN_PATH}")
        return dict(INSPECT)


class FlowError(ValueError):
    pass


class StaleLock(Exception):  # noqa: N818 - mirrors h5flow
    pass


@pytest.fixture
def flow(monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    state: dict[str, Any] = {"calls": [], "raise": None}
    mod = types.ModuleType("replicell.workbench.h5flow")

    def execute(
        catalog: Any, body: dict, *, project: str, rscript: Path, run: bool
    ) -> dict:
        state["calls"].append((body, project, rscript, run))
        state["thread"] = threading.current_thread().name
        if state["raise"] is not None:
            raise state["raise"]
        return {"kind": "single", "protocol_sha256": SHA, "run": run}

    mod.execute = execute  # type: ignore[attr-defined]
    mod.StaleLock = StaleLock  # type: ignore[attr-defined]
    mod.FlowError = FlowError  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "replicell.workbench.h5flow", mod)
    monkeypatch.setattr(api, "_make_catalog", FakeCatalog)
    return state


def _client(tmp_path: Path, h5ad_dir: Path | None) -> TestClient:
    static = tmp_path / "dist"
    static.mkdir(exist_ok=True)
    app = api.create_app(
        workspace=tmp_path / "ws",
        rscript=tmp_path / "R",
        archive=tmp_path,
        static=static,
        h5ad_dir=h5ad_dir,
    )
    return TestClient(app, base_url=BASE)


@pytest.fixture
def client(tmp_path: Path, flow: dict) -> TestClient:
    return _client(tmp_path, tmp_path)


def _post(c: TestClient, path: str, body: object, headers: dict | None = None):
    data = body if isinstance(body, (bytes, str)) else json.dumps(body)
    return c.post(path, content=data, headers=headers or HEADERS)


def test_list_no_paths(client: TestClient, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(api, "_anndata_available", lambda: True)
    r = _post(client, "/api/h5ad/list", {})
    assert r.status_code == 200
    assert r.json() == {
        "enabled": True,
        "available": True,
        "files": [{"id": "opaque1", "name": "cohort-a.h5ad", "size": 10}],
    }
    assert HIDDEN_PATH not in r.text
    assert _post(client, "/api/h5ad/list", {"path": "/etc"}).status_code == 422


def test_disabled(tmp_path: Path, flow: dict) -> None:
    c = _client(tmp_path, None)
    body = _post(c, "/api/h5ad/list", {}).json()
    assert body["enabled"] is False and body["files"] == []
    assert isinstance(body["available"], bool)
    assert _post(c, "/api/h5ad/inspect", {"id": "opaque1"}).status_code == 404
    assert _post(c, "/api/h5ad/audit", REQ).status_code == 404
    assert flow["calls"] == []


def test_inspect(client: TestClient) -> None:
    r = _post(client, "/api/h5ad/inspect", {"id": "opaque1"})
    assert r.status_code == 200 and r.json() == INSPECT
    bad = _post(client, "/api/h5ad/inspect", {"id": "other"})
    assert bad.status_code == 422 and HIDDEN_PATH not in bad.text
    for body in ({}, {"id": 3}, {"id": ""}, {"id": "x" * 129}, {"id": "a", "p": 1}):
        assert _post(client, "/api/h5ad/inspect", body).status_code == 422


def test_audit_and_run_delegate(client: TestClient, flow: dict) -> None:
    r = _post(client, "/api/h5ad/audit", REQ)
    assert r.status_code == 200 and r.json()["run"] is False
    r = _post(client, "/api/h5ad/run", REQ | {"confirmed": True})
    assert r.status_code == 200 and r.json()["run"] is True
    (b1, p1, rs, run1), (_, _, _, run2) = flow["calls"]
    assert b1 == REQ and p1 == "default" and isinstance(rs, Path)
    assert (run1, run2) == (False, True)
    assert flow["thread"] != threading.main_thread().name


@pytest.mark.parametrize(
    ("exc", "status"),
    [
        (StaleLock(), 409),
        (FlowError("Study 1: fixed safe hint."), 422),
        (ValueError(f"bad value T2D in {HIDDEN_PATH}"), 422),
        (RuntimeError(f"R failed {HIDDEN_PATH}"), 503),
    ],
)
def test_error_mapping(
    client: TestClient, flow: dict, exc: Exception, status: int
) -> None:
    flow["raise"] = exc
    r = _post(client, "/api/h5ad/run", REQ)
    assert r.status_code == status
    assert set(r.json()) == {"detail"}
    assert HIDDEN_PATH not in r.text and "T2D" not in r.text


def test_busy_lock(client: TestClient, flow: dict) -> None:
    lock = client.app.state.run_lock  # type: ignore[attr-defined]
    assert lock.acquire(blocking=False)
    try:
        for path, body in (
            ("/api/h5ad/inspect", {"id": "opaque1"}),
            ("/api/h5ad/audit", REQ),
            ("/api/h5ad/run", REQ),
        ):
            assert _post(client, path, body).status_code == 429
    finally:
        lock.release()
    assert flow["calls"] == []
    assert _post(client, "/api/h5ad/list", {}).status_code == 200


def test_headers_and_bounds(client: TestClient, flow: dict) -> None:
    for route in ("list", "inspect", "audit", "run"):
        path = f"/api/h5ad/{route}"
        assert (
            _post(client, path, {}, HEADERS | {"Origin": "http://evil"}).status_code
            == 403
        )
        no_x = {k: v for k, v in HEADERS.items() if k != "X-Replicell"}
        assert _post(client, path, {}, no_x).status_code == 403
        text = HEADERS | {"Content-Type": "text/plain"}
        assert _post(client, path, {}, text).status_code == 415
        r = client.post(path, content=b"{}", headers=HEADERS | {"Host": "evil.com"})
        assert r.status_code == 400
        assert _post(client, path, "[1]").status_code in (400, 422)
        assert _post(client, path, b"\xff").status_code == 400
        big = HEADERS | {"Content-Length": str(api.MAX_BODY + 1)}
        assert _post(client, path, b"{}", big).status_code == 413
    assert flow["calls"] == []


def test_projects(client: TestClient, flow: dict) -> None:
    sel = HEADERS | {"X-Replicell-Project": "Bad Name"}
    assert _post(client, "/api/h5ad/audit", REQ, sel).status_code == 400
    sel = HEADERS | {"X-Replicell-Project": "missing"}
    assert _post(client, "/api/h5ad/audit", REQ, sel).status_code == 404
    assert _post(client, "/api/projects", {"name": "alpha"}).status_code == 201
    sel = HEADERS | {"X-Replicell-Project": "alpha"}
    assert _post(client, "/api/h5ad/audit", REQ, sel).status_code == 200
    assert [c[1] for c in flow["calls"]] == ["alpha"]


def test_status_unchanged(client: TestClient, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(api, "_ready", lambda r: False)
    assert set(client.get("/api/status").json()) == {"engine_ready", "archive_ready"}
