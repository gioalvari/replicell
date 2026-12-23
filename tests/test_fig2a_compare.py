"""Synthetic tests for replicell.fig2a_compare."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from replicell import fig2a_compare as fc


def _tsv(path: Path, header: str, rows: list[str]) -> Path:
    path.write_text("\n".join([header, *rows]) + "\n")
    return path


EV7_H = "stable_ensg\tgene\tlog2fc\tp_value\tfdr\tselected"
REFIT_H = "gene\tlog2fc\tp_value\tfdr\tselected"
SEC_H = "stable_ensg\tdirection\ttestable\tlog2fc\tp_value\tfdr"


def _inputs(tmp: Path, refit_rows: list[str] | None = None) -> tuple[Path, ...]:
    ev7 = _tsv(
        tmp / "ev7.tsv",
        EV7_H,
        [
            "ENSG1\tFTSJ3\t-0.3\t0.003\t0.07\tFALSE",
            "ENSG2\tUP\t1.0\t1.23e-08\t0.001\tTRUE",
            "ENSG3\tDOWN\t-1.0\t1e-6\t0.01\tTRUE",
            "ENSG3\tOTHER\t0.1\t0.5\t0.9\tFALSE",
        ],
    )
    refit = _tsv(
        tmp / "refit.tsv",
        REFIT_H,
        refit_rows
        or [
            "ENSG1:FTSJ3\t-0.2\t0.004\t0.05\tFALSE",
            "UP\t1.1\t1.2345e-08\t0.00100001\tTRUE",
            "DOWN\t1.0\t1e-6\t0.05\tTRUE",
            "NEW\t2.0\t1e-9\t0.001\tTRUE",
        ],
    )
    sec = _tsv(tmp / "sec.tsv", SEC_H, ["ENSG1\tdown\tTRUE\t-0.25\t0.01\t0.2"])
    return ev7, refit, sec


def test_run(tmp_path: Path) -> None:
    ev7, refit, sec = _inputs(tmp_path)
    s = fc.run(ev7, refit, sec, tmp_path / "out")
    assert s["denominators"]["common_genes"] == 3
    assert s["denominators"]["refit_only"] == 1
    assert s["selection"] == {
        "ev7_selected": 2,
        "refit_selected": 3,
        "both": 2,
        "both_sign_flip": 1,
        "ev7_only": 0,
        "ev7_only_absent_in_refit": 0,
        "refit_only": 1,
    }
    assert s["deltas_common"]["p_value_beyond_rounding"] == 1  # FTSJ3
    mism = (tmp_path / "out" / "selection_mismatches.tsv").read_text().splitlines()
    assert [m.split("\t")[0] for m in mism[1:]] == ["DOWN", "NEW"]
    five = (tmp_path / "out" / "five_genes.tsv").read_text().splitlines()
    ftsj3 = dict(zip(fc.FIVE_HEADER, five[1].split("\t"), strict=True))
    assert ftsj3["stable_ensg"] == "ENSG1"
    assert ftsj3["replicell_log2fc"] == "-0.25"
    assert ftsj3["refit_opposite"] == "TRUE"
    assert five[2].split("\t")[1] == "NA"
    json.loads((tmp_path / "out" / "summary.json").read_text())


def test_pair_mismatch_not_aligned(tmp_path: Path) -> None:
    ev7, refit, sec = _inputs(tmp_path, ["ENSG9:FTSJ3\t-0.2\t0.004\t0.5\tFALSE"])
    s = fc.run(ev7, refit, sec, tmp_path / "out")
    assert s["denominators"]["common_genes"] == 0


@pytest.mark.parametrize(
    "row",
    [
        "UP\tnan\t0.1\t0.1\tFALSE",
        "UP\t1.0\t0.1\t0.04\tFALSE",
        "UP\t1.0\t0.1\t0.04\tyes",
    ],
)
def test_bad_refit(tmp_path: Path, row: str) -> None:
    ev7, refit, sec = _inputs(tmp_path, [row])
    with pytest.raises(ValueError):
        fc.run(ev7, refit, sec, tmp_path / "out")


def test_duplicate_and_existing(tmp_path: Path) -> None:
    ev7, refit, sec = _inputs(tmp_path, ["UP\t1\t0.1\t0.5\tFALSE"] * 2)
    with pytest.raises(ValueError):
        fc.run(ev7, refit, sec, tmp_path / "out")
    with pytest.raises(FileExistsError):
        fc.run(ev7, refit, sec, tmp_path)
