"""Synthetic tests for replicell.fig2a_reference."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import openpyxl
import pytest

from replicell import fig2a_reference as fr


def _sheet(wb: openpyxl.Workbook, name: str, rows: list[tuple]) -> None:
    ws = wb.create_sheet(name)
    ws.append(("title",))
    ws.append(fr.HEADER)
    for r in rows:
        ws.append(r)
    ws.append((None,))


def _row(gid: str, lfc: float, p: float, fdr: float) -> tuple:
    return (gid, "protein_coding", lfc, 1.0, p, fdr, "T2D-ND")


def _make(tmp: Path, panel_lfc: float = 1.0) -> tuple[Path, Path]:
    ev = openpyxl.Workbook()
    ev.remove(ev.active)
    p = np.array([1e-6, 1e-5, 0.01, 0.5])
    q = fr.bh(p)
    _sheet(
        ev,
        "Beta",
        [
            _row("ENSG1:FTSJ3", -1.0, p[0], q[0]),
            _row("ENSG2:UP", 1.0, p[1], q[1]),
            _row("ENSG3:SMALL", 0.2, p[2], q[2]),
            _row("ENSG4:COASY", 2.0, p[3], q[3]),
        ],
    )
    ev7 = tmp / "ev7.xlsx"
    ev.save(ev7)
    pw = openpyxl.Workbook()
    pw.remove(pw.active)
    _sheet(pw, "BLUE", [_row("FTSJ3", -1.0, p[0], q[0])])
    _sheet(pw, "PURPLE", [_row("UP", panel_lfc, p[1], q[1])])
    panel = tmp / "panel.xlsx"
    pw.save(panel)
    return ev7, panel


def test_bh_matches_reference() -> None:
    out = fr.bh(np.array([0.01, 0.04, 0.03, 0.2]))
    assert np.allclose(out, [0.04, 0.16 / 3, 0.16 / 3, 0.2])


def test_run_clean(tmp_path: Path) -> None:
    ev7, panel = _make(tmp_path)
    m = fr.run(ev7, panel, tmp_path / "out")
    lines = (tmp_path / "out" / "ev7.tsv").read_text().splitlines()
    assert lines[0] == "stable_ensg\tgene\tlog2fc\tp_value\tfdr\tselected"
    assert lines[1].startswith("ENSG1\tFTSJ3\t-1.0") and lines[1].endswith("TRUE")
    assert m["counts"]["selected"] == 2
    assert m["panel_comparison"]["discrepancies"] == []
    assert m["bh_check"]["n_relative_difference_gt_1e-6"] == 0
    assert m["exploratory"]["FTSJ3"]["direction_t2d_minus_nd"] == "negative"
    assert m["exploratory"]["RINT1"] == {"status": "0 matches"}
    assert not m["sources"]["ev7"]["match"]
    json.loads((tmp_path / "out" / "manifest.json").read_text())


def test_discrepancy_reported(tmp_path: Path) -> None:
    ev7, panel = _make(tmp_path, panel_lfc=1.5)
    m = fr.run(ev7, panel, tmp_path / "out")
    issues = [d["issue"] for d in m["panel_comparison"]["discrepancies"]]
    assert issues == ["log2fc differs"]


def test_refuses_existing_output(tmp_path: Path) -> None:
    ev7, panel = _make(tmp_path)
    with pytest.raises(FileExistsError):
        fr.run(ev7, panel, tmp_path)


def test_non_finite_rejected(tmp_path: Path) -> None:
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    _sheet(wb, "Beta", [_row("ENSG1:A", float("nan"), 0.1, 0.1)])
    path = tmp_path / "x.xlsx"
    wb.save(path)
    with pytest.raises(ValueError):
        fr.read_sheet(path, "Beta")
