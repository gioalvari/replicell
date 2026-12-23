"""Opt-in end-to-end test of the v0.6 H5AD workbench flow (synthetic data only).

Runs only when ``REPLICELL_TEST_RSCRIPT`` points to an Rscript with edgeR and
sandwich. Uses the in-memory FastAPI ``TestClient`` and the deterministic
fixture of ``tests/h5_demo_fixture.py`` (identical raw counts to the v0.5
``init_many`` demo). Follows ``docs/h5ad-contract.md``.
"""

from __future__ import annotations

import hashlib
import math
import os
import re
import sys
from pathlib import Path
from typing import Any

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from h5_demo_fixture import (  # noqa: E402
    CASE,
    CELL_TYPE,
    COHORTS,
    CONTROL,
    LAYER,
    N_PAIRS,
    PAIRED,
    build,
)

RSCRIPT_ENV = os.environ.get("REPLICELL_TEST_RSCRIPT")
pytestmark = pytest.mark.skipif(
    not RSCRIPT_ENV, reason="REPLICELL_TEST_RSCRIPT not set"
)

BASE = "http://127.0.0.1:8765"
HEADERS = {"Origin": BASE, "X-Replicell": "local"}
RAW_ID = re.compile(r"SYN[A-EP]\d{3}")
TOL = 1e-6
SAFE_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.fixture(scope="module")
def fixture(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Any]:
    return build(tmp_path_factory.mktemp("h5") / "data")


@pytest.fixture(scope="module")
def reference(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Any]:
    """v0.5 result on the first three init_many cohorts."""
    from replicell import audit_many
    from replicell.multi_demo import init_many
    from replicell.multistudy import run_many

    root = tmp_path_factory.mktemp("v05")
    manifest = init_many(root / "many")
    lines = manifest.read_text(encoding="utf-8").splitlines()
    keep = [ln for ln in lines if not re.search(r"cohort-[de]", ln)]
    manifest.write_text("\n".join(keep) + "\n", encoding="utf-8")
    audit = audit_many(manifest)
    assert audit["blockers"] == []
    return run_many(
        manifest,
        protocol_sha256=audit["protocol_sha256"],
        confirmed=True,
        output=root / "out",
        rscript=str(RSCRIPT_ENV),
    )


@pytest.fixture
def client(tmp_path: Path, fixture: dict[str, Any]) -> Any:
    from fastapi.testclient import TestClient

    from replicell.workbench.api import create_app

    archive = tmp_path / "archive"
    static = tmp_path / "static"
    archive.mkdir()
    static.mkdir()
    for name in ("Replicell.html", "T2D.html"):
        (archive / name).write_text("<html>stub</html>", encoding="utf-8")
    (static / "index.html").write_text("<html>stub</html>", encoding="utf-8")
    app = create_app(
        workspace=tmp_path / "workspace",
        rscript=Path(str(RSCRIPT_ENV)),
        archive=archive,
        static=static,
        h5ad_dir=Path(fixture["dir"]),
    )
    with TestClient(app, base_url=BASE) as test_client:
        yield test_client


def _post(client: Any, route: str, body: dict[str, Any], **hdr: str) -> Any:
    return client.post(route, json=body, headers={**HEADERS, **hdr})


def _ids(client: Any) -> dict[str, str]:
    resp = _post(client, "/api/h5ad/list", {})
    assert resp.status_code == 200, resp.text
    data = resp.json()
    assert data["enabled"] is True and data["available"] is True
    assert "/" not in resp.text.replace("\\/", "")  # no paths
    names = {f["name"]: f["id"] for f in data["files"]}
    assert set(names) == {f"{c}.h5ad" for c in COHORTS} | {f"{PAIRED}.h5ad"}
    return {n.removesuffix(".h5ad"): i for n, i in names.items()}


def _study(fid: str, label: str, *, covariates: list[str]) -> dict[str, Any]:
    return {
        "id": fid,
        "label": label,
        "layer": LAYER,
        "gene_key": None,
        "donor": "donor",
        "group": "group",
        "case": CASE,
        "control": CONTROL,
        "cell_type_key": "cell_type",
        "covariates": covariates,
    }


def _request(
    fx: dict[str, Any], studies: list[dict[str, Any]], design: str
) -> dict[str, Any]:
    return {
        "title": "Synthetic H5AD",
        "contrast": "case minus control",
        "expected": "positive",
        "cell_type": CELL_TYPE,
        "design": design,
        "signature": fx["signature_text"],
        "independence": "reviewed",
        "comparability": "reviewed",
        "studies": studies,
    }


def _clean(text: str) -> None:
    assert not RAW_ID.search(text), "raw donor IDs leaked"


def _check_files(files: dict[str, str]) -> None:
    assert files
    for name, text in files.items():
        assert SAFE_NAME.fullmatch(name) and "/" not in name
        assert isinstance(text, str) and text
        _clean(text)


def _audit_run(
    client: Any, req: dict[str, Any], **hdr: str
) -> tuple[dict[str, Any], dict[str, Any]]:
    resp = _post(client, "/api/h5ad/audit", req, **hdr)
    assert resp.status_code == 200, resp.text
    _clean(resp.text)
    audit = resp.json()
    assert audit["blockers"] == []
    lock = audit["protocol_sha256"]
    assert re.fullmatch(r"[0-9a-f]{64}", lock)
    resp = _post(
        client,
        "/api/h5ad/run",
        {**req, "confirmed": True, "protocol_sha256": lock},
        **hdr,
    )
    assert resp.status_code == 200, resp.text
    _clean(resp.text)
    run = resp.json()
    assert run["protocol_sha256"] == lock
    assert run["kind"] == audit["kind"]
    _check_files(run["files"])
    return audit, run


def _close(a: object, b: object) -> None:
    assert isinstance(a, float | int) and isinstance(b, float | int)
    assert math.isclose(float(a), float(b), rel_tol=TOL, abs_tol=TOL)


def test_fixture_shape(fixture: dict[str, Any]) -> None:
    import anndata as ad
    import numpy as np
    from scipy import sparse

    names = sorted(p.name for p in Path(fixture["dir"]).iterdir())
    assert names == [*(f"{c}.h5ad" for c in COHORTS), "paired.h5ad", "signature.tsv"]
    for key, path in fixture["files"].items():
        adata = ad.read_h5ad(path)
        assert list(adata.obs.columns) == ["donor", "group", "cell_type", "age"]
        assert set(adata.obs["group"]) == {CASE, CONTROL}
        assert set(adata.obs["cell_type"]) == {CELL_TYPE}
        raw = adata.layers[LAYER]
        assert sparse.issparse(raw) and raw.format == "csr"
        assert np.array_equal(raw.data, np.round(raw.data))
        x = adata.X.toarray() if sparse.issparse(adata.X) else adata.X
        assert not np.array_equal(x, np.round(x))
        sizes = adata.obs.groupby(["donor", "group"], observed=True).size()
        assert set(sizes.tolist()) == {2}
        if key == PAIRED:
            per = adata.obs.groupby("donor", observed=True)["group"].nunique()
            assert (per == 2).sum() == N_PAIRS >= 10


def test_single_multi_paired(
    client: Any, fixture: dict[str, Any], reference: dict[str, Any]
) -> None:
    before = {k: _sha(p) for k, p in fixture["files"].items()}
    ids = _ids(client)
    ref = {r["label"]: r for r in reference["studies"]}

    resp = _post(client, "/api/h5ad/inspect", {"id": ids["cohort-a"]})
    assert resp.status_code == 200, resp.text
    _clean(resp.text)
    meta = resp.json()
    assert meta["n_obs"] == fixture["cohorts"]["cohort-a"]["n_cells"]
    assert set(meta["obs_keys"]) >= {"donor", "group", "cell_type", "age"}
    assert LAYER in {lay["name"] for lay in meta["layers"]}

    runs0 = client.get("/api/runs", headers=HEADERS).json()

    # Single.
    single = _request(
        fixture,
        [_study(ids["cohort-a"], "cohort-a", covariates=["age"])],
        "independent",
    )
    audit, run = _audit_run(client, single)
    assert audit["kind"] == "single"
    row = audit["studies"][0]
    cohort = fixture["cohorts"]["cohort-a"]
    assert (row["n_case"], row["n_control"]) == (cohort["n_case"], cohort["n_control"])
    assert {"result.json", "summary.csv"} <= set(run["files"])
    res = run["result"]
    for key in ("estimate", "se", "ci_low", "ci_high", "df", "p_value", "verdict"):
        assert key in res
    for key in ("estimate", "ci_low", "ci_high"):
        _close(res[key], ref["cohort-a"][key])

    # Multi: first three cohorts, must match v0.5.
    runs1 = client.get("/api/runs", headers=HEADERS).json()
    multi = _request(
        fixture,
        [_study(ids[c], c, covariates=["age"]) for c in COHORTS],
        "independent",
    )
    audit, run = _audit_run(client, multi)
    assert audit["kind"] == "multi"
    res = run["result"]
    assert [s["label"] for s in res["studies"]] == list(COHORTS)
    for s in res["studies"]:
        assert (s["n_case"], s["n_control"]) == (
            ref[s["label"]]["n_case"],
            ref[s["label"]]["n_control"],
        )
        for key in ("estimate", "ci_low", "ci_high"):
            _close(s[key], ref[s["label"]][key])
    pooled = res["pooled"]
    assert pooled is not None
    for key in ("estimate", "ci_low", "ci_high", "i2_percent", "tau2"):
        _close(pooled[key], reference["pooled"][key])
    assert client.get("/api/runs", headers=HEADERS).json() == runs1

    # Paired.
    paired = _request(fixture, [_study(ids[PAIRED], "paired", covariates=[])], "paired")
    audit, run = _audit_run(client, paired)
    assert audit["kind"] == "paired"
    row = audit["studies"][0]
    assert row["n_case"] == row["n_control"] == N_PAIRS
    res = run["result"]
    assert res["n_pairs"] == N_PAIRS
    assert res["df"] == N_PAIRS - 1
    for key in ("sign_p_value", "loo_min", "loo_max", "loo_flips", "verdict"):
        assert key in res
    assert res["ci_low"] < res["estimate"] < res["ci_high"]
    from scipy import stats

    tcrit = stats.t.ppf(0.975, res["df"])
    _close(res["ci_high"] - res["estimate"], tcrit * res["se"])
    t = res["estimate"] / res["se"]
    _close(res["p_value"], 2 * stats.t.sf(abs(t), res["df"]))
    assert res["loo_min"] <= res["estimate"] <= res["loo_max"]
    assert {"result.json", "summary.csv"} <= set(run["files"])
    assert client.get("/api/runs", headers=HEADERS).json() == runs1
    assert isinstance(runs0, list)

    after = {k: _sha(p) for k, p in fixture["files"].items()}
    assert after == before


def test_stale_and_project_rejected(client: Any, fixture: dict[str, Any]) -> None:
    ids = _ids(client)
    req = _request(
        fixture,
        [_study(ids[c], c, covariates=["age"]) for c in COHORTS[:2]],
        "independent",
    )
    resp = _post(client, "/api/h5ad/audit", req)
    assert resp.status_code == 200, resp.text
    lock = resp.json()["protocol_sha256"]
    runs = client.get("/api/runs", headers=HEADERS).json()

    edited = {**req, "title": "Edited after audit"}
    resp = _post(
        client,
        "/api/h5ad/run",
        {**edited, "confirmed": True, "protocol_sha256": lock},
    )
    assert resp.status_code == 409, resp.text

    resp = _post(client, "/api/projects", {"name": "other"})
    assert resp.status_code == 201, resp.text
    resp = _post(
        client,
        "/api/h5ad/run",
        {**req, "confirmed": True, "protocol_sha256": lock},
        **{"X-Replicell-Project": "other"},
    )
    assert resp.status_code == 409, resp.text

    unknown = {**req, "independence": "unknown"}
    resp = _post(client, "/api/h5ad/audit", unknown)
    assert resp.status_code == 200, resp.text
    blocked = resp.json()
    assert blocked["blockers"]
    resp = _post(
        client,
        "/api/h5ad/run",
        {**unknown, "confirmed": True, "protocol_sha256": blocked["protocol_sha256"]},
    )
    assert resp.status_code in (409, 422), resp.text
    assert client.get("/api/runs", headers=HEADERS).json() == runs


def test_actionable_safe_errors(client: Any, fixture: dict[str, Any]) -> None:
    ids = _ids(client)
    study = _study(ids["cohort-a"], "cohort-a", covariates=["age"])
    good = _request(fixture, [study], "independent")
    cases = [
        ({**good, "studies": [{**study, "layer": "X"}]}, "not raw counts"),
        ({**good, "studies": [{**study, "control": "nope"}]}, "case and control"),
        ({**good, "cell_type": "alpha"}, "no cells match"),
        (
            {**good, "signature": "gene\tdirection\nNOPE1\tup\nNOPE2\tdown\n"},
            "signature genes",
        ),
    ]
    for req, expected in cases:
        resp = _post(client, "/api/h5ad/audit", req)
        assert resp.status_code == 422, resp.text
        assert expected in resp.json()["detail"]
        assert "nope" not in resp.text.lower()
        _clean(resp.text)
