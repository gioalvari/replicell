"""Synthetic tests for the portable SDK (no R, no real data, no optional deps)."""

from __future__ import annotations

import csv
import json
import stat
import sys
from pathlib import Path

import numpy as np
import pytest
from diag_fixture import DIAG

import replicell
from replicell import sdk
from replicell.workbench import engine

N_GENES = 150
DONORS = [f"donor{i}" for i in range(10)]


def _counts() -> str:
    rng = np.random.default_rng(0)
    mat = rng.integers(1, 50, size=(N_GENES, len(DONORS)))
    rows = ["\t".join(["gene", *DONORS])]
    rows += ["\t".join([f"g{g}", *map(str, mat[g])]) for g in range(N_GENES)]
    return "\n".join(rows) + "\n"


def _donors() -> str:
    rows = ["donor\tgroup"]
    rows += [f"{d}\t{'case' if i < 5 else 'control'}" for i, d in enumerate(DONORS)]
    return "\n".join(rows) + "\n"


SIG = "gene,direction\ng0,up\ng1,up\ng2,up\ng3,down\ng4,down\nabsent,down\n"


@pytest.fixture
def files(tmp_path: Path) -> dict[str, Path]:
    out = {}
    for name, text in (("counts", _counts()), ("donors", _donors()), ("sig", SIG)):
        p = tmp_path / f"{name}.tsv"
        p.write_text(text, encoding="utf-8")
        out[name] = p
    return out


@pytest.fixture
def study(files: dict[str, Path]) -> sdk.Study:
    return sdk.Study.from_files(
        counts=files["counts"],
        donors=files["donors"],
        signature=files["sig"],
        title="Synthetic",
        cell_type="Synthetic cells",
        expected="positive",
    )


def _fake_fit(prepared: object, rscript: Path) -> dict:
    audit = prepared.audit  # type: ignore[attr-defined]
    n = audit["n_case"] + audit["n_control"]
    return {
        "estimate": 0.5,
        "se": 0.1,
        "df": audit["df"],
        "ci_low": 0.26,
        "ci_high": 0.74,
        "p_value": 0.002,
        "verdict": "supported",
        "r_version": "4.5.3",
        "edger_version": "4.10.7",
        "sandwich_version": "3.1.3",
        "diagnostics": DIAG,
        "robustness": {
            "version": 1,
            "variants": [],
            "loo": {
                "status": "complete",
                "total": n,
                "valid": n,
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
        },
    }


@pytest.fixture
def fitted(monkeypatch: pytest.MonkeyPatch) -> list:
    calls: list = []

    def fit(prepared: object, rscript: Path) -> dict:
        calls.append(rscript)
        return _fake_fit(prepared, rscript)

    monkeypatch.setattr(engine, "fit", fit)
    monkeypatch.setattr(sdk, "_resolve_rscript", lambda v: Path("/fake/Rscript"))
    return calls


def test_top_level_lazy_exports() -> None:
    assert replicell.__version__ == "0.7.0"
    assert replicell.Study is sdk.Study
    assert replicell.Signature is sdk.Signature
    assert replicell.AnalysisResult is sdk.AnalysisResult
    with pytest.raises(AttributeError):
        _ = replicell.Nope  # type: ignore[attr-defined]


def test_import_does_not_load_optional_modules() -> None:
    import subprocess

    code = (
        "import sys, replicell; replicell.Study; "
        "bad = [m for m in ('anndata', 'replicell.anndata_input', "
        "'replicell.project', 'replicell.runtime', 'fastapi') if m in sys.modules]; "
        "assert not bad, bad"
    )
    subprocess.run([sys.executable, "-c", code], check=True)  # noqa: S603


def test_signature_from_file(files: dict[str, Path]) -> None:
    assert sdk.Signature.from_file(files["sig"]).text == SIG
    with pytest.raises(ValueError, match="file not found"):
        sdk.Signature.from_file(files["sig"].parent / "nope.tsv")
    with pytest.raises(ValueError):
        sdk.Signature(1)  # type: ignore[arg-type]


def test_audit_fresh_copy(study: sdk.Study) -> None:
    a = study.audit()
    a["warnings"].append("x")
    b = study.audit()
    assert "x" not in b["warnings"]
    assert len(b["protocol_sha256"]) == 64
    assert b["missing_genes"] == ["absent"]


def test_snapshot_independent_of_files(study: sdk.Study, files: dict) -> None:
    before = study.audit()["protocol_sha256"]
    files["counts"].write_text("garbage\n", encoding="utf-8")
    assert study.audit()["protocol_sha256"] == before


def test_signature_object_accepted(files: dict[str, Path]) -> None:
    s = sdk.Study.from_files(
        counts=files["counts"],
        donors=files["donors"],
        signature=sdk.Signature(SIG),
        title="T",
        cell_type="C",
        expected="negative",
    )
    assert s.audit()["expected"] == "negative"


def test_invalid_labels_and_inputs(files: dict[str, Path]) -> None:
    with pytest.raises(ValueError, match="expected"):
        sdk.Study.from_files(
            counts=files["counts"],
            donors=files["donors"],
            signature=files["sig"],
            title="T",
            cell_type="C",
            expected="maybe",
        )
    marker = "donor-MARKER-777"
    bad = files["donors"].parent / "bad.tsv"
    bad.write_text(f"donor\tgroup\n{marker}\tcase\n", encoding="utf-8")
    s = sdk.Study.from_files(
        counts=files["counts"],
        donors=bad,
        signature=files["sig"],
        title="T",
        cell_type="C",
        expected="positive",
    )
    with pytest.raises(ValueError) as exc:
        s.audit()
    assert marker not in str(exc.value)


def test_missing_ids_rejected(files: dict[str, Path]) -> None:
    p = files["donors"].parent / "short.tsv"
    p.write_text("\n".join(_donors().splitlines()[:-1]) + "\n", encoding="utf-8")
    s = sdk.Study.from_files(
        counts=files["counts"],
        donors=p,
        signature=files["sig"],
        title="T",
        cell_type="C",
        expected="positive",
    )
    with pytest.raises(ValueError, match="same donor IDs") as exc:
        s.audit()
    assert "donor9" not in str(exc.value)


def test_run_requires_confirmation_and_lock(study: sdk.Study, fitted: list) -> None:
    sha = study.audit()["protocol_sha256"]
    for bad in (False, 1, "yes", None):
        with pytest.raises(ValueError, match="confirm"):
            study.run(protocol_sha256=sha, confirmed=bad)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="audit first"):
        study.run(protocol_sha256="xyz", confirmed=True)
    with pytest.raises(ValueError, match="changed"):
        study.run(protocol_sha256="0" * 64, confirmed=True)
    assert fitted == []


def test_stale_lock_after_label_change(study: sdk.Study, fitted: list) -> None:
    sha = study.audit()["protocol_sha256"]
    other = sdk.Study(
        title="Other",
        cell_type=study.cell_type,
        expected=study.expected,
        _counts=study._counts,
        _donors=study._donors,
        _signature=study._signature,
    )
    with pytest.raises(ValueError, match="changed"):
        other.run(protocol_sha256=sha, confirmed=True)


def test_run_without_workspace_persists_nothing(
    study: sdk.Study, fitted: list, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.chdir(tmp_path)
    before = sorted(tmp_path.rglob("*"))
    res = study.run(protocol_sha256=study.audit()["protocol_sha256"], confirmed=True)
    assert sorted(tmp_path.rglob("*")) == before
    rec = res.record
    assert len(rec["id"]) == 32 and rec["verdict"] == "supported"
    assert "robustness" in rec
    rec["verdict"] = "x"
    assert res.to_dict()["verdict"] == "supported"
    assert fitted == [Path("/fake/Rscript")]
    assert "supported" in repr(res)


def test_run_with_workspace_saves_private(
    study: sdk.Study, fitted: list, tmp_path: Path
) -> None:
    ws = tmp_path / "ws"
    res = study.run(
        protocol_sha256=study.audit()["protocol_sha256"],
        confirmed=True,
        workspace=ws,
    )
    saved = ws / "runs" / f"{res.record['id']}.json"
    assert json.loads(saved.read_text()) == res.record
    assert stat.S_IMODE(ws.stat().st_mode) == 0o700
    assert stat.S_IMODE(saved.stat().st_mode) == 0o600


def test_workspace_rejects_file_and_symlink(
    study: sdk.Study, fitted: list, tmp_path: Path
) -> None:
    sha = study.audit()["protocol_sha256"]
    f = tmp_path / "file"
    f.write_text("x")
    with pytest.raises(ValueError, match="workspace"):
        study.run(protocol_sha256=sha, confirmed=True, workspace=f)
    link = tmp_path / "link"
    link.symlink_to(tmp_path)
    with pytest.raises(ValueError, match="symbolic"):
        study.run(protocol_sha256=sha, confirmed=True, workspace=link)


def test_existing_shared_workspace_unchanged(
    study: sdk.Study, fitted: list, tmp_path: Path
) -> None:
    ws = tmp_path / "shared"
    ws.mkdir()
    ws.chmod(0o755)
    sha = study.audit()["protocol_sha256"]
    with pytest.raises(ValueError, match="private workspace") as exc:
        study.run(protocol_sha256=sha, confirmed=True, workspace=ws)
    assert str(ws) not in str(exc.value)
    assert stat.S_IMODE(ws.stat().st_mode) == 0o755
    assert not (ws / "runs").exists()
    assert fitted == []


def test_existing_private_workspace_accepted(
    study: sdk.Study, fitted: list, tmp_path: Path
) -> None:
    ws = tmp_path / "private"
    ws.mkdir(mode=0o700)
    ws.chmod(0o700)
    study.run(
        protocol_sha256=study.audit()["protocol_sha256"], confirmed=True, workspace=ws
    )
    assert stat.S_IMODE(ws.stat().st_mode) == 0o700
    assert len(list((ws / "runs").glob("*.json"))) == 1


def test_runs_symlink_and_shared_runs_refused(
    study: sdk.Study, fitted: list, tmp_path: Path
) -> None:
    sha = study.audit()["protocol_sha256"]
    target = tmp_path / "elsewhere"
    target.mkdir(mode=0o700)
    ws = tmp_path / "ws"
    ws.mkdir(mode=0o700)
    ws.chmod(0o700)
    (ws / "runs").symlink_to(target)
    with pytest.raises(ValueError, match="symbolic"):
        study.run(protocol_sha256=sha, confirmed=True, workspace=ws)
    assert list(target.iterdir()) == []

    ws2 = tmp_path / "ws2"
    ws2.mkdir(mode=0o700)
    ws2.chmod(0o700)
    (ws2 / "runs").mkdir()
    (ws2 / "runs").chmod(0o755)
    with pytest.raises(ValueError, match="private workspace"):
        study.run(protocol_sha256=sha, confirmed=True, workspace=ws2)
    assert stat.S_IMODE((ws2 / "runs").stat().st_mode) == 0o755

    ws3 = tmp_path / "ws3"
    ws3.mkdir(mode=0o700)
    ws3.chmod(0o700)
    (ws3 / "runs").write_text("x")
    with pytest.raises(ValueError, match="not a directory"):
        study.run(protocol_sha256=sha, confirmed=True, workspace=ws3)
    with pytest.raises(ValueError, match="parent"):
        study.run(protocol_sha256=sha, confirmed=True, workspace=tmp_path / "a" / "b")
    assert fitted == []


def test_invalid_fit_fails_closed(
    study: sdk.Study, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    sha = study.audit()["protocol_sha256"]
    monkeypatch.setattr(sdk, "_resolve_rscript", lambda v: Path("/fake"))
    monkeypatch.setattr(engine, "fit", lambda p, r: {"estimate": 1})
    with pytest.raises(RuntimeError, match="invalid"):
        study.run(protocol_sha256=sha, confirmed=True, workspace=tmp_path / "w")
    assert not list((tmp_path / "w").rglob("*.json"))

    def boom(p: object, r: object) -> dict:
        raise KeyError("data-value")

    monkeypatch.setattr(engine, "fit", boom)
    with pytest.raises(RuntimeError) as exc:
        study.run(protocol_sha256=sha, confirmed=True)
    assert "data-value" not in str(exc.value)


def test_rscript_passed_through(
    study: sdk.Study, monkeypatch: pytest.MonkeyPatch
) -> None:
    seen: list = []
    monkeypatch.setattr(engine, "fit", _fake_fit)
    monkeypatch.setattr(sdk, "_resolve_rscript", lambda v: seen.append(v) or Path("/r"))
    study.run(
        protocol_sha256=study.audit()["protocol_sha256"],
        confirmed=True,
        rscript="/opt/R",
    )
    assert seen == ["/opt/R"]


def test_resolve_rscript_wraps_errors(monkeypatch: pytest.MonkeyPatch) -> None:
    mod = type(sys)("replicell.runtime")

    def resolve(value: object = None) -> Path:
        raise FileNotFoundError("/secret/path")

    mod.resolve_rscript = resolve  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "replicell.runtime", mod)
    with pytest.raises(RuntimeError) as exc:
        sdk._resolve_rscript("/x")
    assert "secret" not in str(exc.value)
    mod.resolve_rscript = lambda value=None: Path("/ok")  # type: ignore[attr-defined]
    assert sdk._resolve_rscript(None) == Path("/ok")


def _result(study: sdk.Study, monkeypatch: pytest.MonkeyPatch) -> sdk.AnalysisResult:
    monkeypatch.setattr(engine, "fit", _fake_fit)
    monkeypatch.setattr(sdk, "_resolve_rscript", lambda v: Path("/r"))
    return study.run(protocol_sha256=study.audit()["protocol_sha256"], confirmed=True)


def test_export_new_directory(
    study: sdk.Study, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    res = _result(study, monkeypatch)
    out = res.export(tmp_path / "report")
    data = json.loads((out / "result.json").read_text())
    assert "id" not in data and data["robustness"]["planning"]["mde80"] == 0.9
    assert data["robustness"]["loo"]["total"] == 10
    rows = list(csv.reader((out / "summary.csv").open()))
    assert rows[0] == list(sdk.SUMMARY_FIELDS)
    assert res.record["id"] not in (out / "summary.csv").read_text()
    assert dict(zip(rows[0], rows[1], strict=True))["n_missing_genes"] == "1"
    with pytest.raises(ValueError, match="exists"):
        res.export(out)
    with pytest.raises(ValueError, match="could not"):
        res.export(tmp_path / "no" / "parent")


def test_export_formula_safe(
    study: sdk.Study, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    rec = _result(study, monkeypatch).record
    rec["title"] = "=HYPERLINK(1)"
    rec["cell_type"] = "@cmd"
    rec["estimate"] = -0.5
    rec["ci_low"], rec["ci_high"] = -0.7, -0.3
    rec["robustness"]["loo"]["min"] = -0.6
    rec["robustness"]["loo"]["max"] = -0.4
    rec["verdict"] = "opposite"
    res = sdk.AnalysisResult(rec)
    out = res.export(tmp_path / "r")
    row = dict(zip(*csv.reader((out / "summary.csv").open()), strict=True))
    assert row["title"] == "'=HYPERLINK(1)"
    assert row["cell_type"] == "'@cmd"
    assert row["estimate"] == "-0.5"


def test_analysis_result_rejects_invalid() -> None:
    with pytest.raises(ValueError):
        sdk.AnalysisResult({"id": "x"})


def test_csv_cell() -> None:
    assert sdk._csv_cell(True) == "true"
    assert sdk._csv_cell(None) == ""
    assert sdk._csv_cell(float("nan")) == ""
    assert sdk._csv_cell(["a", "b"]) == "a;b"
    assert sdk._csv_cell("-x") == "'-x"


def test_from_anndata_in_memory(
    monkeypatch: pytest.MonkeyPatch, files: dict[str, Path]
) -> None:
    seen: dict = {}

    def fake(adata: object, **kw: object) -> tuple[str, str, str]:
        seen["adata"], seen["kw"] = adata, kw
        ids = _counts().splitlines()[0].replace(",", "\t").split("\t")[1:]
        cells = "donor\tcells\n" + "".join(f"{i}\t60\n" for i in ids)
        return _counts(), _donors(), cells

    monkeypatch.setattr(sdk, "_pseudobulk_tables", fake)
    obj = object()
    s = sdk.Study.from_anndata(
        obj,
        signature=files["sig"],
        title="T",
        cell_type="beta",
        expected="positive",
        donor="d",
        group="g",
        cell_type_key="ct",
        case="T2D",
        control="ND",
        layer="raw.X",
        covariates=["age"],
    )
    assert seen["adata"] is obj
    assert seen["kw"]["covariates"] == ("age",) and seen["kw"]["cell_type"] == "beta"
    assert seen["kw"]["gene_key"] is None
    assert s.audit()["n_case"] == 5
    with pytest.raises(ValueError, match="covariates"):
        sdk.Study.from_anndata(
            obj,
            signature=files["sig"],
            title="T",
            cell_type="beta",
            expected="positive",
            donor="d",
            group="g",
            cell_type_key="ct",
            case="a",
            control="b",
            layer="X",
            covariates="age",
        )


def test_from_anndata_path_and_bad_adapter(
    monkeypatch: pytest.MonkeyPatch, files: dict[str, Path], tmp_path: Path
) -> None:
    loaded = object()
    monkeypatch.setattr(sdk, "_read_h5ad", lambda p: loaded)
    monkeypatch.setattr(sdk, "_pseudobulk_tables", lambda a, **k: (1, 2, 3))
    kw = dict(
        signature=sdk.Signature(SIG),
        title="T",
        cell_type="beta",
        expected="positive",
        donor="d",
        group="g",
        cell_type_key="ct",
        case="a",
        control="b",
        layer="X",
    )
    with pytest.raises(RuntimeError, match="invalid"):
        sdk.Study.from_anndata(tmp_path / "x.h5ad", **kw)


def test_read_h5ad_missing(tmp_path: Path) -> None:
    pytest.importorskip("anndata")
    with pytest.raises(ValueError, match="not found"):
        sdk._read_h5ad(tmp_path / "x.h5ad")


def test_pseudobulk_bridge_without_adapter(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setitem(sys.modules, "replicell.anndata_input", None)
    with pytest.raises(RuntimeError, match="anndata"):
        sdk._pseudobulk_tables(object())


def test_from_yaml_delegates(monkeypatch: pytest.MonkeyPatch, study: sdk.Study) -> None:
    monkeypatch.setattr(sdk, "_load_study", lambda p: study)
    assert sdk.Study.from_yaml("replicell.yaml") is study
    monkeypatch.setattr(sdk, "_load_study", lambda p: object())
    with pytest.raises(RuntimeError):
        sdk.Study.from_yaml("replicell.yaml")


def test_read_text_errors(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="path"):
        sdk._read_text(3, "counts")
    p = tmp_path / "bin"
    p.write_bytes(b"\xff\xfe")
    with pytest.raises(ValueError, match="UTF-8"):
        sdk._read_text(p, "counts")
