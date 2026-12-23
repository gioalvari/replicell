"""Verify reported B-cell compositional directions in Pelka et al. 2021 Table S2C.

Reads only aggregate rows (Immune; MMRp_vs_Normal and MMRd_vs_Normal; clusters
cB1-cB3) and writes a small aggregate ``reference.json``. The source table and
its identifiers are not redistributed.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path

import openpyxl

SOURCE_SHA256 = "a875d6ad98108d7c994c91eca13a68e7376581cd5d8563be368f776241096709"
SOURCE_DOI = "10.1016/j.cell.2021.08.003"
LEGEND_SHEET = "Table legend"
LEGEND_TITLE = "Supplemental Table 2 -- Immune cell summary"
SHEET = "C. Compositional differences"
HEADER = (
    "CellType",
    "Condition",
    "Cluster",
    "Annotation",
    "MedianCount_group1",
    "MedianCount_group2",
    "MedianFreq_group1",
    "MedianFreq_group2",
    "KSpval",
    "AUC_ROC",
    "KSFDR",
)
STRATA = ("MMRp_vs_Normal", "MMRd_vs_Normal")
CLUSTERS = ("cB1", "cB2", "cB3")
FDR_MAX = 0.05
CAVEAT = (
    "Verifies directions reported in the published aggregate table (tumour "
    "group1 vs normal group2 median frequencies and reported KS FDR). It does not "
    "reproduce a raw-data fit and does not sum cluster medians. The source table "
    "and its identifiers are not redistributed."
)
Rec = dict[str, object]


class ReferenceError(ValueError):
    """Raised when the source table fails validation."""


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise ReferenceError(msg)


def sha256(path: Path) -> str:
    """Return the SHA256 hex digest of a file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _num(value: object, where: str) -> float:
    ok = isinstance(value, (int, float)) and not isinstance(value, bool)
    _check(ok and math.isfinite(value), f"non-finite {where}")  # type: ignore[arg-type]
    return float(value)  # type: ignore[arg-type]


def read_rows(path: Path) -> dict[tuple[str, str], Rec]:
    """Return the six validated (stratum, cluster) rows."""
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        _check(LEGEND_SHEET in wb.sheetnames and SHEET in wb.sheetnames, "sheets")
        first = next(wb[LEGEND_SHEET].iter_rows(max_row=1, values_only=True))
        _check(first[0] == LEGEND_TITLE, "legend title differs")
        rows = wb[SHEET].iter_rows(values_only=True)
        header = tuple(next(rows)[: len(HEADER)])
        _check(header == HEADER, "sheet C header differs")
        out: dict[tuple[str, str], Rec] = {}
        for raw in rows:
            r = raw[: len(HEADER)]
            if r[0] != "Immune" or r[1] not in STRATA or r[2] not in CLUSTERS:
                continue
            key = (str(r[1]), str(r[2]))
            _check(key not in out, f"duplicate row {key}")
            w = f"{key[0]}/{key[1]}"
            rec: Rec = {
                "freq_tumour": _num(r[6], f"{w} MedianFreq_group1"),
                "freq_normal": _num(r[7], f"{w} MedianFreq_group2"),
                "count_normal": _num(r[5], f"{w} MedianCount_group2"),
                "fdr": _num(r[10], f"{w} KSFDR"),
            }
            for k in ("freq_tumour", "freq_normal"):
                _check(0 <= rec[k] <= 1, f"{w}: {k} outside 0..1")  # type: ignore[operator]
            _check(0 <= rec["fdr"] <= 1, f"{w}: KSFDR outside 0..1")  # type: ignore[operator]
            out[key] = rec
    finally:
        wb.close()
    _check(len(out) == len(STRATA) * len(CLUSTERS), "expected six Immune B rows")
    for c in CLUSTERS:
        refs = {
            (out[(s, c)]["freq_normal"], out[(s, c)]["count_normal"]) for s in STRATA
        }
        _check(len(refs) == 1, f"{c}: normal reference differs between strata")
    return out


def summarise(rows: dict[tuple[str, str], Rec]) -> dict[str, Rec]:
    """Aggregate counts per stratum (no per-row values)."""
    return {
        s: {
            "n_clusters": len(CLUSTERS),
            "n_lower_in_tumour": sum(
                rows[(s, c)]["freq_tumour"] < rows[(s, c)]["freq_normal"]  # type: ignore[operator]
                for c in CLUSTERS
            ),
            "n_ksfdr_lt_0.05": sum(rows[(s, c)]["fdr"] < FDR_MAX for c in CLUSTERS),  # type: ignore[operator]
        }
        for s in STRATA
    }


def run(source: Path, output: Path) -> Rec:
    """Verify the source and write the aggregate reference JSON (no overwrite)."""
    _check(not output.exists(), "output exists; refusing to overwrite")
    digest = sha256(source)
    _check(digest == SOURCE_SHA256, "source SHA256 differs from frozen value")
    result: Rec = {
        "source": {"doi": SOURCE_DOI, "table": "S2C", "sha256": digest},
        "rows": "Immune; MMRp_vs_Normal, MMRd_vs_Normal; clusters cB1, cB2, cB3",
        "comparison": "MedianFreq_group1 (tumour) < MedianFreq_group2 (normal)",
        "strata": summarise(read_rows(source)),
        "caveat": CAVEAT,
        "code_sha256": sha256(Path(__file__)),
    }
    fd = os.open(output, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "w", encoding="utf-8") as handle:
        handle.write(json.dumps(result, indent=2) + "\n")
    return result


def main(argv: list[str] | None = None) -> int:
    """Command-line entry point."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    run(args.source, args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
