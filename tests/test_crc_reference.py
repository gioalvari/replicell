"""Synthetic tests for replicell.crc_reference."""

from __future__ import annotations

import json
import stat
from pathlib import Path

import openpyxl
import pytest

from replicell import crc_reference as cr

NORMAL = {"cB1": (0.06, 73), "cB2": (0.08, 94), "cB3": (0.05, 49)}


def _rows(overrides: dict | None = None) -> list[list]:
    rows = []
    for s, tum in (
        ("MMRp_vs_Normal", (0.02, 0.09, 0.01)),
        ("MMRd_vs_Normal", (0.01, 0.02, 0.004)),
    ):
        for c, t in zip(cr.CLUSTERS, tum, strict=True):
            f, n = NORMAL[c]
            fdr = 0.2 if (s, c) == ("MMRp_vs_Normal", "cB2") else 0.01
            rows.append(["Immune", s, c, "ann", 10, n, t, f, 0.01, 0.3, fdr])
    rows.append(["Immune", "MMRp_vs_MMRd", "cB1", "x", 1, 1, 0.1, 0.2, 0.1, 0.5, 0.5])
    rows.append(
        ["Myeloid", "MMRp_vs_Normal", "cM01", "x", 1, 1, 0.1, 0.2, 0.1, 0.5, 0.5]
    )
    for (i, j), v in (overrides or {}).items():
        rows[i][j] = v
    return rows


def _book(tmp: Path, rows: list[list], title: str = cr.LEGEND_TITLE) -> Path:
    wb = openpyxl.Workbook()
    wb.active.title = cr.LEGEND_SHEET
    wb.active.append([title])
    ws = wb.create_sheet(cr.SHEET)
    ws.append(list(cr.HEADER))
    for r in rows:
        ws.append(r)
    path = tmp / "src.xlsx"
    wb.save(path)
    return path


def test_run(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    src = _book(tmp_path, _rows())
    monkeypatch.setattr(cr, "SOURCE_SHA256", cr.sha256(src))
    out = tmp_path / "reference.json"
    res = cr.run(src, out)
    assert stat.S_IMODE(out.stat().st_mode) == 0o600
    assert res["strata"] == {
        "MMRp_vs_Normal": {
            "n_clusters": 3,
            "n_lower_in_tumour": 2,
            "n_ksfdr_lt_0.05": 2,
        },
        "MMRd_vs_Normal": {
            "n_clusters": 3,
            "n_lower_in_tumour": 3,
            "n_ksfdr_lt_0.05": 3,
        },
    }
    text = out.read_text()
    assert "ann" not in text and "0.06" not in text
    assert json.loads(text)["source"]["doi"] == cr.SOURCE_DOI
    with pytest.raises(cr.ReferenceError, match="overwrite"):
        cr.run(src, out)
    assert cr.main(["--source", str(src), "--output", str(tmp_path / "b.json")]) == 0


def test_hash_mismatch(tmp_path: Path) -> None:
    with pytest.raises(cr.ReferenceError, match="SHA256"):
        cr.run(_book(tmp_path, _rows()), tmp_path / "o.json")
    assert not (tmp_path / "o.json").exists()


@pytest.mark.parametrize(
    ("rows", "title", "msg"),
    [
        (_rows({(0, 6): float("nan")}), cr.LEGEND_TITLE, "non-finite"),
        (_rows({(0, 6): "x"}), cr.LEGEND_TITLE, "non-finite"),
        (_rows({(0, 6): 1.5}), cr.LEGEND_TITLE, "0..1"),
        (_rows({(0, 10): 1.5}), cr.LEGEND_TITLE, "KSFDR"),
        (_rows({(3, 7): 0.07}), cr.LEGEND_TITLE, "reference"),
        (_rows({(1, 2): "cB1"}), cr.LEGEND_TITLE, "duplicate"),
        (_rows()[1:], cr.LEGEND_TITLE, "six"),
        (_rows(), "Other title", "legend"),
    ],
)
def test_invalid(tmp_path: Path, rows: list, title: str, msg: str) -> None:
    with pytest.raises(cr.ReferenceError, match=msg):
        cr.read_rows(_book(tmp_path, rows, title))


def test_bad_header(tmp_path: Path) -> None:
    wb = openpyxl.Workbook()
    wb.active.title = cr.LEGEND_SHEET
    wb.active.append([cr.LEGEND_TITLE])
    wb.create_sheet(cr.SHEET).append(["CellType", "Other"])
    path = tmp_path / "h.xlsx"
    wb.save(path)
    with pytest.raises(cr.ReferenceError, match="header"):
        cr.read_rows(path)
    wb2 = openpyxl.Workbook()
    wb2.save(tmp_path / "s.xlsx")
    with pytest.raises(cr.ReferenceError, match="sheets"):
        cr.read_rows(tmp_path / "s.xlsx")
