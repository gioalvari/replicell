"""Synthetic tests for replicell.centers."""

from __future__ import annotations

import random
from pathlib import Path

import openpyxl
import pytest

from replicell.centers import common_center_flags

HEAD = [
    "Donor ID",
    "Diabetes status",
    "Age (years)",
    "Sex",
    "BMI (kg/m2)",
    "10X scRNA-seq Chemistry",
    "Source Center",
]
# (id, dx, age, sex, chem, centre)
DONORS = [
    ("S-01", "ND", 40, "Female", "V2", "Alpha  Lab"),
    ("S-02", "T2D", 50, "Male", "V3", "alpha lab"),
    ("S-03", "ND", 45, "Male", "V3", "Beta Univ"),
    ("S-04", "PD", 55, "Female", "V2", "Beta Univ"),
    ("S-05", "T2D", 60, "Female", "V2", "Gamma"),
    ("S-06", "ND", 35, "Male", "V2", "Gamma Center"),
]


def _ev1(path: Path, donors: list[tuple], shuffle: bool = False) -> Path:
    rows = list(donors)
    if shuffle:
        random.Random(0).shuffle(rows)  # noqa: S311 - deterministic test order
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Donor_Demographics"
    ws.append(["Table EV1"])
    ws.append(HEAD)
    for d, dx, age, sex, chem, c in rows:
        ws.append([d, dx, age, sex, 25.0, chem, c])
    ws.append([])
    ws.append([None, "Diabetes status- ND: non-diabetic"])
    ws.append([None, "NR: not reported"])
    wb.save(path)
    return path


def _tsv(path: Path, donors: list[tuple]) -> Path:
    inc = sorted(
        (d for d in donors if d[1] != "PD"), key=lambda d: d[0].replace("-", "")
    )
    lines = ["pseudonym\tdiagnosis\tage\tsex\tchemistry"]
    for i, (_, dx, age, sex, chem, _) in enumerate(inc):
        lines.append(f"D{i + 1:03d}\t{dx}\t{age}\t{sex.lower()}\t{chem.lower()}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


@pytest.mark.parametrize("shuffle", [False, True])
def test_flags(tmp_path: Path, shuffle: bool) -> None:
    out = common_center_flags(
        _ev1(tmp_path / "e.xlsx", DONORS, shuffle), _tsv(tmp_path / "d.tsv", DONORS)
    )
    # alpha lab: ND+T2D; beta univ: ND+PD only; "gamma" != "gamma center".
    assert out == {
        "D001": True,
        "D002": True,
        "D003": False,
        "D004": False,
        "D005": False,
    }


def test_covariate_mismatch_fails(tmp_path: Path) -> None:
    tsv = _tsv(tmp_path / "d.tsv", DONORS)
    tsv.write_text(tsv.read_text().replace("\t40\t", "\t41\t"))
    with pytest.raises(ValueError, match="'age'") as exc:
        common_center_flags(_ev1(tmp_path / "e.xlsx", DONORS), tsv)
    assert "S-0" not in str(exc.value)


def test_pseudonym_mismatch_fails(tmp_path: Path) -> None:
    tsv = _tsv(tmp_path / "d.tsv", DONORS[:-1])
    with pytest.raises(ValueError, match="biject"):
        common_center_flags(_ev1(tmp_path / "e.xlsx", DONORS), tsv)


def test_missing_center_fails_without_id(tmp_path: Path) -> None:
    bad = [*DONORS[:-1], ("S-06", "ND", 35, "Male", "V2", "  ")]
    with pytest.raises(ValueError, match="centre missing") as exc:
        common_center_flags(
            _ev1(tmp_path / "e.xlsx", bad), _tsv(tmp_path / "d.tsv", bad)
        )
    assert "S-06" not in str(exc.value)
