"""Synthetic tests for the 48-donor Bandesh input builder (mocked components)."""

from __future__ import annotations

import hashlib
import json
import stat
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import openpyxl
import pytest

from replicell import bandesh_inputs as bi
from replicell import cli, cohort, features, primary, pseudobulk

GROUPS = {"ND": 2, "PD": 1, "T2D": 2}
GENES = ["ENSG00000000001", "ENSG00000000002", "ENSG00000000003"]
# key -> diagnosis; sorted keys define D001.. for ND/T2D and PD after them.
DONORS = {"ka": "ND", "kb": "T2D", "kc": "PD", "kd": "ND", "ke": "T2D"}
SHARED = ["ka", "kb", "kd", "ke"]
CELLS = ["ka", "kb", "kc", "kd", "ke", "ka", "kc"]


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _meta(key: str) -> dict[str, object]:
    return {
        "diagnosis": DONORS[key],
        "age": 50,
        "sex": "female",
        "chemistry": "v3",
        "bmi": 25.0,
        "n_cells": CELLS.count(key),
    }


def _counts() -> np.ndarray:
    keys = sorted(DONORS)
    order = SHARED + ["kc"]
    return np.array(
        [[10 * (keys.index(k) + 1) + g for k in order] for g in range(len(GENES))],
        dtype=np.int64,
    )


def _shared_rows() -> list[dict[str, str]]:
    return [
        {
            "pseudonym": f"D{i + 1:03d}",
            "diagnosis": DONORS[k],
            "age": "50",
            "sex": "female",
            "chemistry": "v3",
            "bmi_ev1": "25.0",
            "bmi_h5ad": "25.0",
            "n_cells": str(CELLS.count(k)),
        }
        for i, k in enumerate(SHARED)
    ]


@pytest.fixture
def env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    h5ad = tmp_path / "x.h5ad"
    with h5py.File(h5ad, "w") as h5:
        h5.create_dataset("raw/var/feature_name", data=np.array([b"A", b"B", b"C"]))
    ev1 = tmp_path / "ev1.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = cohort.EV1_SHEET
    ws.append(["title"])
    ws.append(["Donor ID", "Ancestry"])
    for key, label in zip(sorted(DONORS), ["E", "AA", "E", "H", "AA"], strict=True):
        ws.append([key, label])
    wb.save(ev1)
    for role, path in (("h5ad", h5ad), ("ev1", ev1)):
        monkeypatch.setitem(cli.EXPECTED_SHA256, role, _sha(path))

    prepared = tmp_path / "prepared"
    prepared.mkdir()
    rows = _shared_rows()
    header = "\t".join(["stable_ensg", *(r["pseudonym"] for r in rows)])
    mat = _counts()[:, : len(SHARED)]
    lines = [
        header,
        *("\t".join([g, *map(str, m)]) for g, m in zip(GENES, mat, strict=True)),
    ]
    (prepared / "counts.tsv").write_text("\n".join(lines) + "\n")
    dlines = ["\t".join(cli.DONOR_COLUMNS)]
    dlines += ["\t".join(r[c] for c in cli.DONOR_COLUMNS) for r in rows]
    (prepared / "donors.tsv").write_text("\n".join(dlines) + "\n")
    manifest = {
        "protocol_version": cli.PROTOCOL_VERSION,
        "input_sha256": dict(cli.EXPECTED_SHA256),
        "mapping_summary": dict(primary.EXPECTED_MAPPING),
        **primary.EXPECTED_PREPARED,
        "output_sha256": {n: _sha(prepared / n) for n in ("counts.tsv", "donors.tsv")},
    }
    (prepared / "manifest.json").write_text(json.dumps(manifest))

    keys = np.array(CELLS, dtype=object)
    groups = np.array([SHARED.index(k) if k in SHARED else -1 for k in CELLS])
    monkeypatch.setattr(bi, "N_CELLS", len(CELLS))
    monkeypatch.setattr(bi, "N_GENES", len(GENES))
    monkeypatch.setattr(bi, "GROUP_COUNTS", GROUPS)
    monkeypatch.setattr(bi, "N_SHARED", len(SHARED))
    monkeypatch.setattr(bi, "N_TOTAL", len(DONORS))
    monkeypatch.setattr(cohort, "build_cohort", lambda h5, ev1: (rows, groups))
    monkeypatch.setattr(
        cohort, "_h5ad_donors", lambda h5: ({k: _meta(k) for k in DONORS}, keys)
    )
    monkeypatch.setattr(
        cohort, "_ev1_donors", lambda ev1: {k: _meta(k) for k in DONORS}
    )

    def aggregate(h5: Any, g: np.ndarray, n: int) -> tuple[list[str], np.ndarray]:
        assert n == len(DONORS) and (g >= 0).all()
        assert g.tolist() == [0, 1, 4, 2, 3, 0, 4]
        return list(GENES), _counts()

    monkeypatch.setattr(pseudobulk, "aggregate_counts", aggregate)
    monkeypatch.setattr(features, "_read_strings", lambda node, label: ["A", "B", "C"])
    return {
        "h5ad": h5ad,
        "ev1": ev1,
        "prepared": prepared,
        "output": tmp_path / "out",
    }


def _run(env: dict[str, Any]) -> dict[str, Any]:
    return bi.write_inputs(env["h5ad"], env["ev1"], env["prepared"], env["output"])


def test_happy_path(env: dict[str, Any]) -> None:
    manifest = _run(env)
    out = env["output"]
    assert stat.S_IMODE(out.stat().st_mode) == cli.DIR_MODE
    assert sorted(p.name for p in out.iterdir()) == [
        "counts.tsv",
        "donors.tsv",
        "gene_names.tsv",
        "manifest.json",
    ]
    counts = (out / "counts.tsv").read_text().splitlines()
    assert counts[0].split("\t")[1:] == ["D001", "D002", "D003", "D004", "D005"]
    donors = (out / "donors.tsv").read_text().splitlines()
    assert donors[0].split("\t") == list(bi.OUT_COLUMNS)
    assert donors[5].split("\t")[:2] == ["D005", "PD"]
    assert [d.split("\t")[-1] for d in donors[1:]] == ["E", "AA", "H", "AA", "E"]
    assert manifest["ancestry_counts"] == {"AA": 2, "E": 2, "H": 1}
    assert manifest["output_sha256"]["counts.tsv"] == bi.sha256_file(out / "counts.tsv")
    text = (out / "manifest.json").read_text()
    assert '"ka"' not in text and str(env["prepared"]) not in text


def _tamper_counts(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    bad = _counts()
    bad[0, 0] += 1
    monkeypatch.setattr(pseudobulk, "aggregate_counts", lambda *a: (list(GENES), bad))


def _tamper_ev1(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    env["ev1"].write_bytes(env["ev1"].read_bytes() + b"x")


def _discordant(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    def donors(ev1: Path) -> dict[str, dict[str, object]]:
        out = {k: _meta(k) for k in DONORS}
        out["kc"]["sex"] = "male"
        return out

    monkeypatch.setattr(cohort, "_ev1_donors", donors)


def _groups(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(bi, "GROUP_COUNTS", {"ND": 2, "PD": 2, "T2D": 1})


def _existing(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    env["output"].mkdir()


def _inside_repo(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(bi, "REPO_ROOT", env["output"].parent)


def _cohort_error(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    def fail(*_: Any) -> None:
        raise ValueError("Unexpected diagnosis counts")

    monkeypatch.setattr(cohort, "build_cohort", fail)


@pytest.mark.parametrize(
    "tamper",
    [
        _tamper_counts,
        _tamper_ev1,
        _discordant,
        _groups,
        _existing,
        _inside_repo,
        _cohort_error,
    ],
)
def test_fail_closed(
    env: dict[str, Any], monkeypatch: pytest.MonkeyPatch, tamper: Any
) -> None:
    tamper(env, monkeypatch)
    existed = env["output"].exists()
    with pytest.raises(cli.PrepareError) as info:
        _run(env)
    assert "ka" not in str(info.value)
    assert env["output"].exists() == existed
    assert not list(env["output"].parent.glob(".replicell-*"))


def test_ancestry_missing(tmp_path: Path) -> None:
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = cohort.EV1_SHEET
    ws.append(["Donor ID", "Ancestry"])
    ws.append(["ka", "E"])
    ws.append(["kb", None])
    path = tmp_path / "e.xlsx"
    wb.save(path)
    with pytest.raises(bi.BandeshInputError):
        bi._ev1_ancestry(path, {"ka", "kb"})
    assert bi._ev1_ancestry(path, {"ka"}) == {"ka": "E"}


def test_main_exit_code(env: dict[str, Any]) -> None:
    env["output"].mkdir()
    args = ["--h5ad", str(env["h5ad"]), "--ev1", str(env["ev1"])]
    args += ["--prepared", str(env["prepared"]), "--output", str(env["output"])]
    assert bi.main(args) == 2
