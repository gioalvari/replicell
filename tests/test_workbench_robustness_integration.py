"""Opt-in end-to-end robustness test of the local workbench API (v0.3).

Runs only when ``REPLICELL_TEST_RSCRIPT`` points to an Rscript with edgeR and
sandwich. Inputs are the fully synthetic demo files (unchanged); the
two-adjustment case adds a deterministic synthetic column in memory. Expected
values are independent references from ``docs/robustness-demo.md``.
"""

from __future__ import annotations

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

UNADJ = (0.26214225457913753, -0.060008612631488711, 0.58429312178976378)
DEMO_PRIMARY = (0.3076629736948116, -0.028991819354144022, 0.64431776674376717)
CASES: dict[str, dict[str, Any]] = {
    "k1": {
        "covariates": ["age"],
        "df": 21,
        "primary": DEMO_PRIMARY,
        "variants": [("unadjusted", 0, UNADJ)],
        "loo": (0.2287451625221269, 0.38342359241571894),
        "planning": (
            1.2755974194065047,
            0.072535792689138678,
            0.19628710221495638,
            0.42080778353087911,
        ),
    },
    "k2": {
        "covariates": ["age", "z2"],
        "df": 20,
        "primary": (0.30644827215337617, -0.026399234001700023, 0.6392957783084523),
        "variants": [
            ("unadjusted", 0, UNADJ),
            (
                "omit",
                1,
                (0.2591428142832235, -0.066992793423346131, 0.58527842198979307),
            ),
            ("omit", 2, DEMO_PRIMARY),
        ],
        "loo": (0.23286743975291746, 0.38026934095955667),
        "planning": (
            1.2791810992657979,
            0.072420416805083043,
            0.19551146447264944,
            0.41897575232830686,
        ),
    },
}


def _donors(case: str) -> str:
    text = (DEMO / "donors.tsv").read_text(encoding="utf-8")
    if case == "k1":
        return text
    lines = text.rstrip("\n").split("\n")
    out = [lines[0] + "\tz2"]
    for i, line in enumerate(lines[1:], start=1):
        out.append(f"{line}\t{(7 * i) % 11 - 5}")
    return "\n".join(out) + "\n"


def _payload(case: str) -> dict[str, Any]:
    return {
        "counts": (DEMO / "counts.tsv").read_text(encoding="utf-8"),
        "donors": _donors(case),
        "signature": (DEMO / "signature.tsv").read_text(encoding="utf-8"),
        "title": f"Synthetic robustness {case}",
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


@pytest.mark.parametrize("case", ["k1", "k2"])
def test_robustness_matches_reference(client: Any, case: str) -> None:
    exp = CASES[case]
    payload = _payload(case)
    audit_resp = client.post("/api/audit", json=payload, headers=HEADERS)
    assert audit_resp.status_code == 200, audit_resp.text
    audit = audit_resp.json()
    assert audit["covariates"] == exp["covariates"]
    assert audit["df"] == exp["df"]
    assert "robustness" not in audit

    run_resp = client.post(
        "/api/run",
        json={
            **payload,
            "protocol_sha256": audit["protocol_sha256"],
            "confirmed": True,
        },
        headers=HEADERS,
    )
    assert run_resp.status_code == 200, run_resp.text
    assert "demo_" not in run_resp.text
    run = run_resp.json()
    for key, value in zip(
        ("estimate", "ci_low", "ci_high"), exp["primary"], strict=True
    ):
        assert run[key] == pytest.approx(value, abs=TOL), key

    rob = run["robustness"]
    assert set(rob) == {"version", "variants", "loo", "planning"}
    assert rob["version"] == 1
    assert len(rob["variants"]) == len(exp["variants"])
    for got, (kind, index, nums) in zip(rob["variants"], exp["variants"], strict=True):
        assert (got["kind"], got["index"], got["status"]) == (kind, index, "ok")
        for key, value in zip(("estimate", "ci_low", "ci_high"), nums, strict=True):
            assert got[key] == pytest.approx(value, abs=TOL), (kind, index, key)

    loo = rob["loo"]
    assert (loo["status"], loo["total"], loo["valid"], loo["flips"]) == (
        "complete",
        24,
        24,
        0,
    )
    assert loo["min"] == pytest.approx(exp["loo"][0], abs=TOL)
    assert loo["max"] == pytest.approx(exp["loo"][1], abs=TOL)

    keys = ("mde80", "power_small", "power_medium", "power_large")
    for key, value in zip(keys, exp["planning"], strict=True):
        assert rob["planning"][key] == pytest.approx(value, abs=TOL), key

    history = client.get("/api/runs").json()
    assert history[0]["id"] == run["id"]
