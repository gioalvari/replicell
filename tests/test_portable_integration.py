"""Opt-in end-to-end acceptance tests for the v0.4 portable toolkit.

Runs only when ``REPLICELL_TEST_RSCRIPT`` points to an Rscript with edgeR and
sandwich. Every input is the fully synthetic demo (``workbench/public/demo``),
or single-cell-like rows built in memory from it. Expected numbers are the
independent references in ``docs/robustness-demo.md`` (demo, ``age`` only).
Only aggregates are compared; locks are not expected to match across
representations.
"""

from __future__ import annotations

import csv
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
TOL = 1e-6
PRIMARY = {
    "estimate": 0.3076629736948116,
    "se": 0.15761727117510407,
    "p_value": 0.07032767105,
    "ci_low": -0.028991819354144022,
    "ci_high": 0.64431776674376717,
}
UNADJ = (0.26214225457913753, -0.060008612631488711, 0.58429312178976378)
LOO = (0.2287451625221269, 0.38342359241571894)
PLANNING = {
    "mde80": 1.2755974194065047,
    "power_small": 0.072535792689138678,
    "power_medium": 0.19628710221495638,
    "power_large": 0.42080778353087911,
}
CELL_TYPE = "Demo cells"
OTHER_TYPE = "Unrelated cells"


def _rscript() -> Path:
    return Path(str(RSCRIPT_ENV))


def _check_record(rec: dict[str, Any], *, saved: bool = True) -> None:
    """Assert the flat aggregate record matches the independent reference."""
    assert rec["df"] == pytest.approx(14.649453, abs=TOL)
    assert (rec["n_case"], rec["n_control"]) == (13, 11)
    for key, value in PRIMARY.items():
        assert rec[key] == pytest.approx(value, abs=TOL), key
    assert rec["verdict"] == "inconclusive"
    if saved:  # exports may omit run identifiers
        assert rec["id"] and rec["created_utc"]
    rob = rec["robustness"]
    assert rob["version"] == 1
    assert len(rob["variants"]) == 1
    var = rob["variants"][0]
    assert (var["kind"], var["index"], var["status"]) == ("unadjusted", 0, "ok")
    for key, value in zip(("estimate", "ci_low", "ci_high"), UNADJ, strict=True):
        assert var[key] == pytest.approx(value, abs=TOL), key
    loo = rob["loo"]
    assert (loo["status"], loo["total"], loo["valid"], loo["flips"]) == (
        "complete",
        24,
        24,
        0,
    )
    assert loo["min"] == pytest.approx(LOO[0], abs=TOL)
    assert loo["max"] == pytest.approx(LOO[1], abs=TOL)
    for key, value in PLANNING.items():
        assert rob["planning"][key] == pytest.approx(value, abs=TOL), key


def _no_ids_in_tree(path: Path) -> None:
    for item in path.rglob("*"):
        if item.is_file() and item.suffix != ".tsv" and item.suffix != ".h5ad":
            assert b"demo_" not in item.read_bytes(), item.name


def _no_ids_in_outputs(path: Path) -> None:
    for item in path.rglob("*"):
        if item.is_file():
            assert b"demo_" not in item.read_bytes(), item.name


# --------------------------------------------------------------------- SDK


def test_sdk_from_files_with_signature_object(tmp_path: Path) -> None:
    from replicell import Signature, Study

    sig = Signature.from_file(DEMO / "signature.tsv")
    assert "XSG0100" in sig.text
    study = Study.from_files(
        counts=DEMO / "counts.tsv",
        donors=DEMO / "donors.tsv",
        signature=sig,
        title="Synthetic demo",
        cell_type=CELL_TYPE,
        expected="positive",
    )
    audit = study.audit()
    assert audit["covariates"] == ["age"]
    assert "estimate" not in audit
    lock = audit["protocol_sha256"]

    with pytest.raises((ValueError, RuntimeError)):
        study.run(protocol_sha256=lock, confirmed=False, rscript=_rscript())
    with pytest.raises((ValueError, RuntimeError)):
        study.run(protocol_sha256="0" * 64, confirmed=True, rscript=_rscript())

    # No workspace: no persistence anywhere under tmp_path.
    cwd_before = sorted(tmp_path.rglob("*"))
    result = study.run(protocol_sha256=lock, confirmed=True, rscript=_rscript())
    assert sorted(tmp_path.rglob("*")) == cwd_before
    _check_record(result.record)
    as_dict = result.to_dict()
    assert as_dict["estimate"] == pytest.approx(PRIMARY["estimate"], abs=TOL)
    assert "demo_" not in json.dumps(as_dict)

    out = tmp_path / "export"
    result.export(out)
    assert {p.name for p in out.iterdir()} == {"result.json", "summary.csv"}
    exported = json.loads((out / "result.json").read_text(encoding="utf-8"))
    _check_record(exported, saved=False)
    with (out / "summary.csv").open(encoding="utf-8", newline="") as fh:
        assert list(csv.reader(fh))
    _no_ids_in_outputs(out)
    with pytest.raises((ValueError, RuntimeError, FileExistsError)):
        result.export(out)

    # Explicit workspace persists to that workspace only.
    ws = tmp_path / "ws"
    saved = study.run(
        protocol_sha256=lock, confirmed=True, rscript=_rscript(), workspace=ws
    )
    _check_record(saved.record)
    assert any(ws.rglob("*.json"))
    _no_ids_in_outputs(ws)


# ------------------------------------------------------------------ AnnData


def _demo_tables() -> tuple[
    list[str], list[str], list[list[int]], list[dict[str, str]]
]:
    with (DEMO / "counts.tsv").open(encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    donors_ids = rows[0][1:]
    genes = [r[0] for r in rows[1:]]
    mat = [[int(v) for v in r[1:]] for r in rows[1:]]  # genes x donors
    with (DEMO / "donors.tsv").open(encoding="utf-8", newline="") as fh:
        meta = list(csv.DictReader(fh, delimiter="\t"))
    assert [m["donor"] for m in meta] == donors_ids
    return donors_ids, genes, mat, meta


def _make_adata() -> Any:
    """Two integer cells per donor summing to the demo pseudobulk, plus decoys."""
    ad = pytest.importorskip("anndata")
    np = pytest.importorskip("numpy")
    pd = pytest.importorskip("pandas")
    donors, genes, mat, meta = _demo_tables()
    counts = np.asarray(mat, dtype=np.int64).T  # donors x genes
    first = counts // 3
    second = counts - first
    decoy = counts + 7  # unrelated population; would change the result
    blocks, obs_rows = [], []
    for d, info in enumerate(meta):
        group = "disease" if info["group"] == "case" else "healthy"
        for part, block, ctype in (
            ("a", first, CELL_TYPE),
            ("b", second, CELL_TYPE),
            ("x", decoy, OTHER_TYPE),
        ):
            blocks.append(block[d])
            obs_rows.append(
                {
                    "cell": f"c{d:02d}{part}",
                    "donor_id": donors[d],
                    "disease": group,
                    "age": float(info["age"]),
                    "cell_type": ctype,
                }
            )
    raw = np.vstack(blocks).astype(np.float32)
    assert np.array_equal(
        raw[0::3] + raw[1::3], counts.astype(np.float32)
    )  # split sums back to demo
    lib = raw.sum(axis=1, keepdims=True)
    norm = np.log1p(raw / lib * 1e4)  # non-integer X must not be used
    obs = pd.DataFrame(obs_rows).set_index("cell")
    var = pd.DataFrame(
        {"feature_name": genes}, index=[f"g{i:04d}" for i in range(len(genes))]
    )
    adata = ad.AnnData(X=norm, obs=obs, var=var)
    adata.layers["counts"] = raw
    return adata


ADATA_KW: dict[str, Any] = {
    "donor": "donor_id",
    "group": "disease",
    "cell_type_key": "cell_type",
    "case": "disease",
    "control": "healthy",
    "layer": "counts",
    "covariates": ("age",),
    "gene_key": "feature_name",
}


def test_anndata_in_memory_and_h5ad_yaml(tmp_path: Path) -> None:
    adata = _make_adata()
    from replicell import Study
    from replicell.anndata_input import pseudobulk_texts

    counts_txt, donors_txt = pseudobulk_texts(adata, cell_type=CELL_TYPE, **ADATA_KW)
    assert "XSG0100" in counts_txt and "age" in donors_txt

    with pytest.raises((ValueError, RuntimeError)):
        pseudobulk_texts(adata, cell_type=CELL_TYPE, **{**ADATA_KW, "layer": "X"})

    study = Study.from_anndata(
        adata,
        signature=DEMO / "signature.tsv",
        title="Synthetic demo",
        cell_type=CELL_TYPE,
        expected="positive",
        **ADATA_KW,
    )
    # Snapshot: later mutation must not affect the constructed study.
    adata.layers["counts"][:] = 0
    audit = study.audit()
    assert audit["covariates"] == ["age"]
    result = study.run(
        protocol_sha256=audit["protocol_sha256"],
        confirmed=True,
        rscript=_rscript(),
    )
    _check_record(result.record)
    assert "demo_" not in json.dumps(result.to_dict())

    # H5AD through YAML, paths relative to the config, from another cwd.
    adata2 = _make_adata()
    proj = tmp_path / "h5proj"
    proj.mkdir()
    adata2.write_h5ad(proj / "cohort.h5ad")
    (proj / "signature.tsv").write_bytes((DEMO / "signature.tsv").read_bytes())
    (proj / "replicell.yaml").write_text(
        "version: 1\n"
        "title: Synthetic demo\n"
        f"cell_type: {CELL_TYPE}\n"
        "expected: positive\n"
        "signature: signature.tsv\n"
        "data:\n"
        "  h5ad: cohort.h5ad\n"
        "  layer: counts\n"
        "  donor: donor_id\n"
        "  group: disease\n"
        "  cell_type_key: cell_type\n"
        "  case: disease\n"
        "  control: healthy\n"
        "  covariates: [age]\n"
        "  gene_key: feature_name\n",
        encoding="utf-8",
    )
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    old = Path.cwd()
    os.chdir(elsewhere)
    try:
        ystudy = Study.from_yaml(proj / "replicell.yaml")
        yaudit = ystudy.audit()
        ws = tmp_path / "ws_h5"
        yres = ystudy.run(
            protocol_sha256=yaudit["protocol_sha256"],
            confirmed=True,
            rscript=_rscript(),
            workspace=ws,
        )
    finally:
        os.chdir(old)
    _check_record(yres.record)
    assert list(elsewhere.iterdir()) == []
    _no_ids_in_outputs(ws)


# ---------------------------------------------------------------------- CLI


def _cli(args: list[str], capsys: pytest.CaptureFixture[str]) -> tuple[int, str]:
    from replicell.cli import main

    code = main(args)
    return code, capsys.readouterr().out


def test_cli_init_validate_run_report(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], monkeypatch: Any
) -> None:
    proj = tmp_path / "proj"
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)

    code, _ = _cli(["init", str(proj)], capsys)
    assert code == 0
    config = proj / "replicell.yaml"
    assert config.is_file()
    assert (proj / ".gitignore").is_file()
    before = (proj / "replicell.yaml").read_bytes()
    try:
        again = _cli(["init", str(proj)], capsys)[0]
    except (SystemExit, ValueError, FileExistsError, RuntimeError):
        again = 1
    assert again != 0  # never overwrite an existing project
    assert (proj / "replicell.yaml").read_bytes() == before

    code, out = _cli(["validate", str(config)], capsys)
    assert code == 0
    audit = json.loads(out)
    assert audit["covariates"] == ["age"]
    assert "demo_" not in out
    lock = audit["protocol_sha256"]

    code, out = _cli(
        ["run", str(config), "--lock", lock, "--confirm", "--rscript", str(_rscript())],
        capsys,
    )
    assert code == 0
    _check_record(json.loads(out))
    assert "demo_" not in out
    assert (proj / ".replicell").is_dir()
    _no_ids_in_outputs(proj / ".replicell")
    assert list(elsewhere.iterdir()) == []

    report = tmp_path / "report"
    code, _ = _cli(["report", str(config), "--output", str(report)], capsys)
    assert code == 0
    exported = json.loads((report / "result.json").read_text(encoding="utf-8"))
    _check_record(exported, saved=False)
    _no_ids_in_outputs(report)
    _no_ids_in_tree(proj)
    assert list(elsewhere.iterdir()) == []
