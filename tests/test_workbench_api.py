"""Synthetic tests for the workbench API (no R, no real data)."""

from __future__ import annotations

import json
import stat
import subprocess
import sys
import types
from pathlib import Path

import pytest
from diag_fixture import DIAG
from fastapi.testclient import TestClient

from replicell.workbench import __main__ as cli
from replicell.workbench import api
from replicell.workbench.history import MAX_RUNS, History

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
    "missing_genes": ["X1"],
    "covariates": ["age"],
    "df": 7,
    "warnings": [],
    "protocol_sha256": SHA,
}
PRIMARY = {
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
        },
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
FIT = PRIMARY | {"robustness": ROB, "diagnostics": DIAG}
# Contract-valid but semantically wrong variants (rejected by the real validator).
BAD_ROBUSTNESS = (
    ROB | {"variants": [ROB["variants"][0] | {"ci_low": 0.5}]},  # CI excludes est.
    ROB | {"variants": [ROB["variants"][0] | {"kind": "omit"}]},
    ROB | {"variants": []},  # one covariate requires the unadjusted variant
    ROB | {"loo": ROB["loo"] | {"flips": 1}},  # flip without opposite-sign extreme
    ROB | {"loo": ROB["loo"] | {"status": "partial"}},
    ROB | {"planning": ROB["planning"] | {"power_small": 0.7}},  # not monotone
    ROB | {"planning": ROB["planning"] | {"mde80": 0.5}},  # inconsistent with power
    ROB | {"version": 2},
)


def test_real_validator_accepts_fixture() -> None:
    from replicell.workbench.robustness import valid_robustness

    assert valid_robustness(ROB, AUDIT, PRIMARY["estimate"]) is True
    for bad in BAD_ROBUSTNESS:
        assert valid_robustness(bad, AUDIT, PRIMARY["estimate"]) is False


class Prepared:
    def __init__(self, payload: dict) -> None:
        self.audit = dict(AUDIT, title=payload["title"])
        if "TAMPER" in payload["counts"]:
            self.audit["protocol_sha256"] = "b" * 64


@pytest.fixture
def env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> dict:
    state = {"ready": True, "fit": dict(FIT), "calls": 0}

    def prepare(payload: dict) -> Prepared:
        if "BAD" in payload["counts"]:
            raise ValueError("Counts: each donor library must be positive.")
        return Prepared(payload)

    def fit(prepared: Prepared, rscript: Path) -> dict:
        state["calls"] += 1
        if isinstance(state["fit"], Exception):
            raise state["fit"]
        return state["fit"]

    monkeypatch.setattr(api, "_prepare", prepare)
    monkeypatch.setattr(api, "_fit", fit)
    monkeypatch.setattr(api, "_ready", lambda r: state["ready"])
    archive, static = tmp_path / "archive", tmp_path / "dist"
    archive.mkdir()
    static.mkdir()
    (archive / "Replicell.html").write_text('<a href="T2D.html#study/t2d">T2D</a>')
    (archive / "T2D.html").write_text("<p>t2d</p>")
    (archive / "secret.html").write_text("no")
    (static / "index.html").write_text("<div id=app></div>")
    (static / "demo").mkdir()
    (static / "demo/counts.tsv").write_text("gene\tD1\n")
    (tmp_path / "outside.txt").write_text("outside")
    ws = tmp_path / "ws"
    app = api.create_app(
        workspace=ws, rscript=tmp_path / "R", archive=archive, static=static
    )
    state["client"] = TestClient(app, base_url=BASE)
    state["ws"] = ws
    return state


def _post(env: dict, path: str, body: object, headers: dict | None = None):
    data = body if isinstance(body, (bytes, str)) else json.dumps(body)
    return env["client"].post(path, content=data, headers=headers or HEADERS)


def test_full_flow(env: dict) -> None:
    assert env["client"].get("/api/status").json() == {
        "engine_ready": True,
        "archive_ready": True,
    }
    audit = _post(env, "/api/audit", BODY)
    assert audit.status_code == 200 and audit.json() == AUDIT
    run = _post(env, "/api/run", BODY | {"protocol_sha256": SHA, "confirmed": True})
    assert run.status_code == 200, run.text
    rec = run.json()
    assert rec["robustness"] == ROB
    assert rec["verdict"] == "supported" and rec["n_case"] == 5
    assert len(rec["id"]) == 32 and rec["created_utc"].endswith("Z")
    runs = env["client"].get("/api/runs").json()
    assert runs == [rec]
    ws = env["ws"]
    assert stat.S_IMODE(ws.stat().st_mode) == 0o700
    files = list((ws / "runs").iterdir())
    assert [f.name for f in files] == [f"{rec['id']}.json"]
    assert stat.S_IMODE(files[0].stat().st_mode) == 0o600
    text = files[0].read_text()
    assert "RAWDONOR" not in text and "gene\t" not in text


@pytest.mark.parametrize(
    ("change", "status", "word"),
    [
        ({"protocol_sha256": "b" * 64}, 409, "changed"),
        ({"counts": "TAMPER"}, 409, "changed"),
        ({"confirmed": "true"}, 422, "Confirm"),
        ({"confirmed": False}, 422, "Confirm"),
        ({"protocol_sha256": "../x"}, 422, "audit"),
    ],
)
def test_run_lock(env: dict, change: dict, status: int, word: str) -> None:
    body = BODY | {"protocol_sha256": SHA, "confirmed": True} | change
    r = _post(env, "/api/run", body)
    assert r.status_code == status and word in r.json()["detail"]
    assert env["calls"] == 0


def test_engine_failures(env: dict) -> None:
    body = BODY | {"protocol_sha256": SHA, "confirmed": True}
    env["ready"] = False
    r = _post(env, "/api/run", body)
    assert r.status_code == 503 and "R engine" in r.json()["detail"]
    assert env["client"].get("/api/status").json()["engine_ready"] is False
    env["ready"] = True
    env["fit"] = RuntimeError("/private/path donor RAWDONOR")
    r = _post(env, "/api/run", body)
    assert (
        r.status_code == 503 and "RAWDONOR" not in r.text and "/private" not in r.text
    )
    env["fit"] = dict(FIT, ci_low=0.9)
    assert _post(env, "/api/run", body).status_code == 503
    env["fit"] = dict(FIT, df=FIT["df"] + 1)
    assert _post(env, "/api/run", body).status_code == 503
    for bad in (
        PRIMARY,  # legacy-shaped new fit: robustness required
        FIT | {"donor": "RAWDONOR"},
        FIT | {"robustness": ROB | {"donors": ["RAWDONOR"]}},
        FIT | {"robustness": ROB | {"loo": ROB["loo"] | {"labels": ["D1"]}}},
        FIT | {"robustness": ROB | {"variants": [ROB["variants"][0] | {"x": 1}]}},
        FIT | {"robustness": ROB | {"loo": ROB["loo"] | {"total": 9}}},
        FIT | {"robustness": None},
        *(FIT | {"robustness": b} for b in BAD_ROBUSTNESS),
    ):
        env["fit"] = bad
        r = _post(env, "/api/run", body)
        assert r.status_code == 503 and "RAWDONOR" not in r.text
    assert env["client"].get("/api/runs").json() == []


def test_input_errors(env: dict) -> None:
    r = _post(env, "/api/audit", BODY | {"counts": "BAD"})
    assert r.status_code == 422 and "library" in r.json()["detail"]
    for bad in (
        {"title": ""},
        {"title": "x" * 101},
        {"cell_type": "a\nb"},
        {"expected": "up"},
        {"donors": ""},
        {"counts": 5},
    ):
        assert _post(env, "/api/audit", BODY | bad).status_code == 422
    assert _post(env, "/api/audit", BODY | {"extra": 1}).status_code == 422
    assert _post(env, "/api/audit", b"{not json").status_code == 400
    assert _post(env, "/api/audit", b'{"a": NaN}').status_code == 400
    assert _post(env, "/api/audit", b"\xff\xfe").status_code == 400
    assert _post(env, "/api/audit", [1]).status_code == 400


def test_invalid_audit_from_validator(env: dict, monkeypatch) -> None:
    class Odd:
        audit = {"title": "x"}

    monkeypatch.setattr(api, "_prepare", lambda p: Odd())
    assert _post(env, "/api/audit", BODY).status_code == 503

    def missing(p: dict) -> None:
        raise ImportError("no module")

    monkeypatch.setattr(api, "_prepare", missing)
    r = _post(env, "/api/audit", BODY)
    assert r.status_code == 503 and "not installed" in r.json()["detail"]


def test_size_limit(env: dict, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(api, "MAX_BODY", 100)
    r = _post(env, "/api/audit", BODY | {"counts": "x" * 200})
    assert r.status_code == 413

    def chunks():
        yield b"{" + b" " * 150 + b"}"

    h = {k: v for k, v in HEADERS.items()}
    r = env["client"].post("/api/audit", content=chunks(), headers=h)
    assert r.status_code == 413


@pytest.mark.parametrize(
    ("headers", "status"),
    [
        ({"Origin": "http://evil.test"}, 403),
        ({"Origin": "http://localhost:8765"}, 403),
        ({"Origin": None}, 403),
        ({"X-Replicell": None}, 403),
        ({"Sec-Fetch-Site": "cross-site"}, 403),
        ({"Content-Type": "text/plain"}, 415),
    ],
)
def test_origin_and_headers(env: dict, headers: dict, status: int) -> None:
    h = {k: v for k, v in (HEADERS | headers).items() if v is not None}
    assert _post(env, "/api/audit", BODY, h).status_code == status


def test_host_allowlist(env: dict) -> None:
    r = env["client"].get("/api/status", headers={"Host": "evil.test"})
    assert r.status_code == 400
    r = env["client"].get("/api/status", headers={"Host": "localhost:9"})
    assert r.status_code == 200
    assert env["client"].put("/api/audit").status_code == 405
    assert env["client"].get("/docs").text == "<div id=app></div>"
    assert env["client"].get("/openapi.json").text == "<div id=app></div>"


def test_static_and_archive(env: dict) -> None:
    c = env["client"]
    r = c.get("/")
    assert (
        r.status_code == 200
        and "frame-ancestors 'none'" in r.headers["content-security-policy"]
    )
    assert r.headers["x-content-type-options"] == "nosniff"
    assert c.get("/demo/counts.tsv").text == "gene\tD1\n"
    assert c.get("/some/route").text == "<div id=app></div>"
    r = c.get("/..%2Foutside.txt")
    assert r.status_code == 404 and "outside" not in r.text
    assert c.get("/api/nothing").status_code == 404
    page = c.get("/archive/Replicell.html")
    assert page.status_code == 200 and 'href="T2D.html#study/t2d"' in page.text
    assert "connect-src" not in page.headers["content-security-policy"]
    assert c.get("/archive/T2D.html").text == "<p>t2d</p>"
    assert c.get("/archive/secret.html").status_code == 404
    r = c.get("/archive/..%2F..%2Foutside.txt")
    assert "outside" not in r.text


def test_archive_and_static_missing(tmp_path: Path) -> None:
    app = api.create_app(
        workspace=tmp_path / "w",
        rscript=tmp_path / "R",
        archive=tmp_path / "none",
        static=tmp_path / "none",
    )
    c = TestClient(app, base_url=BASE)
    assert c.get("/api/status").json() == {
        "engine_ready": False,
        "archive_ready": False,
    }
    r = c.get("/archive/T2D.html")
    assert r.status_code == 404 and "not installed" in r.json()["detail"]
    assert c.get("/").status_code == 503


def test_symlink_escape(env: dict, tmp_path: Path) -> None:
    (tmp_path / "dist/link.txt").symlink_to(tmp_path / "outside.txt")
    assert env["client"].get("/link.txt").status_code == 404


def test_history_robustness(tmp_path: Path) -> None:
    h = History(tmp_path)
    created = [f"2026-12-{d:02d}T10:00:00Z" for d in range(1, 29)] * 2
    for c in created:
        h.save(AUDIT, FIT, c)
    (h.dir / "notes.txt").write_text("x")
    (h.dir / ("0" * 32 + ".json")).write_text("{broken")
    (h.dir / ("1" * 32 + ".json")).write_text(json.dumps({"id": "1" * 32}))
    out = h.list()
    assert len(out) == MAX_RUNS and out[0]["created_utc"] == "2026-12-28T10:00:00Z"
    with pytest.raises(ValueError):
        h.save(AUDIT | {"title": ""}, FIT, created[0])
    with pytest.raises(ValueError):
        h.save(AUDIT, FIT | {"verdict": "maybe"}, created[0])
    for bad in BAD_ROBUSTNESS:
        with pytest.raises(ValueError):
            h.save(AUDIT, FIT | {"robustness": bad}, created[0])
    assert len(h.list()) == MAX_RUNS


def _legacy(run_id: str, created: str) -> dict:
    return {"id": run_id, "created_utc": created, **AUDIT, **PRIMARY}


def test_history_legacy_and_v3(tmp_path: Path, monkeypatch) -> None:
    h = History(tmp_path)
    legacy = h.dir / ("2" * 32 + ".json")
    raw = json.dumps(_legacy("2" * 32, "2026-12-01T00:00:00Z"))
    legacy.write_text(raw)
    new = h.save(AUDIT, FIT, "2026-12-02T00:00:00Z")
    out = h.list()
    assert [r["id"] for r in out] == [new["id"], "2" * 32]
    assert "robustness" not in out[1] and out[0]["robustness"] == ROB
    assert legacy.read_text() == raw  # never rewritten
    bad = _legacy("3" * 32, "2026-12-03T00:00:00Z") | {
        "robustness": ROB | {"donors": ["RAWDONOR"]}
    }
    (h.dir / ("3" * 32 + ".json")).write_text(json.dumps(bad))
    extra = _legacy("4" * 32, "2026-12-04T00:00:00Z") | {"donor_ids": ["D1"]}
    (h.dir / ("4" * 32 + ".json")).write_text(json.dumps(extra))
    assert [r["id"] for r in h.list()] == [new["id"], "2" * 32]
    with pytest.raises(ValueError):
        h.save(AUDIT, PRIMARY, "2026-12-05T00:00:00Z")  # new runs need robustness
    monkeypatch.setitem(sys.modules, "replicell.workbench.robustness", None)
    assert [r["id"] for r in h.list()] == ["2" * 32]  # fail closed without validator


def test_validator_exception_fails_closed(monkeypatch) -> None:
    mod = types.ModuleType("replicell.workbench.robustness")

    def boom(*a):
        raise RuntimeError("x")

    mod.valid_robustness = boom
    monkeypatch.setitem(sys.modules, "replicell.workbench.robustness", mod)
    from replicell.workbench.history import check_robustness

    assert check_robustness(ROB, AUDIT, 0.5) is False


def test_unexpected_error_is_generic(env: dict, monkeypatch) -> None:
    def boom(p: dict) -> None:
        raise KeyError("/secret/path")

    monkeypatch.setattr(api, "_prepare", boom)
    c = TestClient(env["client"].app, base_url=BASE, raise_server_exceptions=False)
    r = c.post("/api/audit", content=json.dumps(BODY), headers=HEADERS)
    assert r.status_code == 500 and "secret" not in r.text


def test_busy(env: dict) -> None:
    lock = env["client"].app.state.run_lock
    lock.acquire()
    try:
        body = BODY | {"protocol_sha256": SHA, "confirmed": True}
        assert _post(env, "/api/run", body).status_code == 429
    finally:
        lock.release()


def test_lazy_wrappers_without_modules(monkeypatch) -> None:
    monkeypatch.setitem(sys.modules, "replicell.workbench.inputs", None)
    monkeypatch.setitem(sys.modules, "replicell.workbench.engine", None)
    import replicell.workbench as pkg

    for name in ("inputs", "engine"):
        monkeypatch.delattr(pkg, name, raising=False)
    with pytest.raises(ImportError):
        api._prepare({})
    with pytest.raises(ImportError):
        api._fit(None, Path("R"))
    assert api._ready(Path("R")) is False


def test_cli_help_and_args(tmp_path: Path, monkeypatch) -> None:
    out = subprocess.run(  # noqa: S603
        [sys.executable, "-m", "replicell.workbench", "--help"],
        capture_output=True,
        text=True,
        check=True,
        timeout=60,
    )
    for flag in ("--port", "--workspace", "--rscript", "--archive", "--static"):
        assert flag in out.stdout
    with pytest.raises(SystemExit, match="port"):
        cli.main(["--port", "80"])
    with pytest.raises(SystemExit, match="outside"):
        cli.main(["--workspace", str(cli.REPO / "ws-never")])
    called = {}
    import uvicorn

    monkeypatch.setattr(uvicorn, "run", lambda app, **kw: called.update(kw))
    assert cli.main(["--workspace", str(tmp_path / "w"), "--port", "9000"]) == 0
    assert called["host"] == "127.0.0.1" and called["access_log"] is False
    assert called["port"] == 9000
