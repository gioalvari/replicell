"""Extract the Bandesh EV7 beta-cell edgeR table and check it against Figure 2A.

Reads the published Dataset EV7 (sheet ``Beta``) and the Figure 2A panel workbook
(sheets ``BLUE``/``PURPLE``), verifies checksums, finiteness, the selection
threshold and BH-adjusted FDR, and writes ``ev7.tsv`` plus ``manifest.json``.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import math
import platform
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import openpyxl

LOGGER = logging.getLogger(__name__)

EV7_SHA256 = "5e45f894018f012dd797d50d0e86b1a3c9f825486e073209e9b7182292c8aa3b"
PANEL_SHA256 = "1b873234e0b540bc3e28bacc1d9f97f160b3cb7aa3e37887f917c2bed07a1c3a"
EV7_SHEET = "Beta"
PANEL_SHEETS = ("BLUE", "PURPLE")
HEADER = (
    "GeneID",
    "BioType",
    "logFC_edgeR",
    "avg_logCPM_edgeR",
    "PValue_edgeR",
    "FDR_edgeR",
    "Comp",
)
COMP = "T2D-ND"
FDR_MAX = 0.05
LFC_MIN = 0.585
EXPLORATORY = ("FTSJ3", "RINT1", "COASY", "SLC35A2", "SLC31A1")
REL_TOL = 1e-6


@dataclass(frozen=True)
class Row:
    """One differential-expression row.

    Parameters
    ----------
    gene_id : str
        Original identifier string, preserved verbatim.
    log2fc, p_value, fdr : float
        edgeR statistics.
    """

    gene_id: str
    log2fc: float
    p_value: float
    fdr: float

    @property
    def stable_ensg(self) -> str:
        """Return the identifier part before the first colon ('' if none)."""
        return self.gene_id.split(":", 1)[0] if ":" in self.gene_id else ""

    @property
    def symbol(self) -> str:
        """Return the symbol after the first colon, or the whole identifier."""
        return self.gene_id.split(":", 1)[1] if ":" in self.gene_id else self.gene_id


def sha256(path: Path) -> str:
    """Return the SHA256 hex digest of a file."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _finite(value: object, where: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"non-numeric value {value!r} at {where}")
    out = float(value)
    if not math.isfinite(out):
        raise ValueError(f"non-finite value at {where}")
    return out


def read_sheet(path: Path, sheet: str) -> list[Row]:
    """Read a sheet with a title row, a header row and data until blank rows.

    Parameters
    ----------
    path : Path
        Workbook path.
    sheet : str
        Sheet name.

    Returns
    -------
    list of Row
    """
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        rows = wb[sheet].iter_rows(values_only=True)
        next(rows)
        header = tuple(next(rows)[: len(HEADER)])
        if header != HEADER:
            raise ValueError(f"{path.name}:{sheet} header {header!r}")
        out: list[Row] = []
        for idx, raw in enumerate(rows, start=3):
            vals = tuple(raw[: len(HEADER)])
            if all(v is None or (isinstance(v, str) and not v.strip()) for v in raw):
                continue
            where = f"{sheet}!row{idx}"
            if not isinstance(vals[0], str) or not vals[0].strip():
                raise ValueError(f"bad GeneID at {where}")
            if vals[6] != COMP:
                raise ValueError(f"unexpected Comp {vals[6]!r} at {where}")
            out.append(
                Row(
                    vals[0],
                    _finite(vals[2], where),
                    _finite(vals[4], where),
                    _finite(vals[5], where),
                )
            )
    finally:
        wb.close()
    ids = [r.gene_id for r in out]
    if len(set(ids)) != len(ids):
        raise ValueError(f"duplicate GeneID in {sheet}")
    return out


def bh(p_values: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values (as R ``p.adjust``)."""
    n = p_values.size
    order = np.argsort(p_values)[::-1]
    ranked = p_values[order] * n / np.arange(n, 0, -1)
    adj = np.minimum(1.0, np.minimum.accumulate(ranked))
    out = np.empty(n)
    out[order] = adj
    return out


def _rel(a: float, b: float) -> float:
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


def _display_rounded(full: float, shown: float) -> bool:
    """Return whether ``shown`` is ``full`` rounded to 3 sig. or 9 decimals."""
    return shown in (float(f"{full:.3g}"), round(full, 9))


def selected(row: Row, lfc: float = LFC_MIN, strict_fdr: bool = True) -> bool:
    """Return whether a row passes the FDR and absolute log2FC thresholds."""
    fdr_ok = row.fdr < FDR_MAX if strict_fdr else row.fdr <= FDR_MAX
    return fdr_ok and abs(row.log2fc) >= lfc


def compare_panel(ev7: list[Row], panel: dict[str, list[Row]]) -> dict[str, object]:
    """Compare EV7 selections with the panel sheets by symbol, sign and values."""
    by_symbol: dict[str, list[Row]] = {}
    for r in ev7:
        by_symbol.setdefault(r.symbol, []).append(r)
    discrepancies: list[dict[str, object]] = []
    matched: set[str] = set()
    sheet_signs: dict[str, dict[str, int]] = {}
    max_rel = {"log2fc": 0.0, "fdr": 0.0, "p_value": 0.0}
    for sheet, rows in panel.items():
        signs = {"positive": 0, "negative": 0}
        for pr in rows:
            signs["positive" if pr.log2fc > 0 else "negative"] += 1
            hits = by_symbol.get(pr.symbol, [])
            if len(hits) != 1:
                discrepancies.append(
                    {
                        "sheet": sheet,
                        "gene": pr.symbol,
                        "issue": f"{len(hits)} EV7 hits",
                    }
                )
                continue
            er = hits[0]
            matched.add(er.gene_id)
            for field in max_rel:
                rel = _rel(getattr(pr, field), getattr(er, field))
                max_rel[field] = max(max_rel[field], rel)
                if rel > REL_TOL and not _display_rounded(
                    getattr(pr, field), getattr(er, field)
                ):
                    discrepancies.append(
                        {
                            "sheet": sheet,
                            "gene": pr.symbol,
                            "issue": f"{field} differs",
                            "panel": getattr(pr, field),
                            "ev7": getattr(er, field),
                        }
                    )
            if not selected(er):
                discrepancies.append(
                    {"sheet": sheet, "gene": pr.symbol, "issue": "not selected in EV7"}
                )
        sheet_signs[sheet] = signs
    for r in ev7:
        if selected(r) and r.gene_id not in matched:
            discrepancies.append(
                {
                    "sheet": None,
                    "gene": r.gene_id,
                    "issue": "EV7 selected, absent in panel",
                }
            )
    return {
        "panel_counts": {k: len(v) for k, v in panel.items()},
        "panel_signs": sheet_signs,
        "matched": len(matched),
        "max_relative_difference": max_rel,
        "tolerance": "rel<=1e-6 or EV7 = panel rounded to 3 sig. digits/9 decimals",
        "discrepancies": discrepancies,
    }


def exploratory(ev7: list[Row]) -> dict[str, object]:
    """Locate the fixed exploratory genes by unique exact symbol."""
    out: dict[str, object] = {}
    for gene in EXPLORATORY:
        hits = [r for r in ev7 if r.symbol == gene]
        if len(hits) != 1:
            out[gene] = {"status": f"{len(hits)} matches"}
            continue
        r = hits[0]
        direction = (
            "zero" if r.log2fc == 0 else ("negative" if r.log2fc < 0 else "positive")
        )
        out[gene] = {
            "stable_ensg": r.stable_ensg,
            "log2fc": r.log2fc,
            "p_value": r.p_value,
            "fdr": r.fdr,
            "selected": selected(r),
            "direction_t2d_minus_nd": direction,
        }
    return out


def run(ev7_path: Path, panel_path: Path, output: Path) -> dict[str, object]:
    """Verify inputs and write ``ev7.tsv`` and ``manifest.json`` to a new dir."""
    if output.exists():
        raise FileExistsError(f"output exists: {output}")
    hashes = {"ev7": sha256(ev7_path), "panel": sha256(panel_path)}
    hash_ok = {
        "ev7": hashes["ev7"] == EV7_SHA256,
        "panel": hashes["panel"] == PANEL_SHA256,
    }
    ev7 = read_sheet(ev7_path, EV7_SHEET)
    panel = {s: read_sheet(panel_path, s) for s in PANEL_SHEETS}
    syntax = sorted(r.gene_id for r in ev7 if not r.stable_ensg.startswith("ENSG"))
    ensgs = [r.stable_ensg for r in ev7 if r.stable_ensg]
    p = np.array([r.p_value for r in ev7])
    fdr = np.array([r.fdr for r in ev7])
    rel = np.abs(bh(p) - fdr) / np.maximum(np.maximum(bh(p), fdr), 1e-300)
    sensitivity = {
        f"lfc>={lfc_name},fdr{'<' if strict else '<='}0.05": sum(
            selected(r, lfc, strict) for r in ev7
        )
        for lfc_name, lfc in (("0.585", LFC_MIN), ("log2(1.5)", math.log2(1.5)))
        for strict in (True, False)
    }
    output.mkdir(parents=True)
    tsv = output / "ev7.tsv"
    with tsv.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("stable_ensg\tgene\tlog2fc\tp_value\tfdr\tselected\n")
        for r in ev7:
            handle.write(
                f"{r.stable_ensg}\t{r.symbol}\t{r.log2fc!r}\t{r.p_value!r}\t"
                f"{r.fdr!r}\t{'TRUE' if selected(r) else 'FALSE'}\n"
            )
    manifest: dict[str, object] = {
        "sources": {
            "ev7": {
                "file": ev7_path.name,
                "sheet": EV7_SHEET,
                "sha256": hashes["ev7"],
                "expected": EV7_SHA256,
                "match": hash_ok["ev7"],
            },
            "panel": {
                "file": panel_path.name,
                "sheets": list(PANEL_SHEETS),
                "sha256": hashes["panel"],
                "expected": PANEL_SHA256,
                "match": hash_ok["panel"],
            },
        },
        "threshold": {"fdr_lt": FDR_MAX, "abs_log2fc_ge": LFC_MIN},
        "counts": {
            "tested": len(ev7),
            "selected": sum(selected(r) for r in ev7),
            "selected_up": sum(selected(r) and r.log2fc > 0 for r in ev7),
            "selected_down": sum(selected(r) and r.log2fc < 0 for r in ev7),
            "non_ensg_ids": len(syntax),
            "duplicate_ensg": len(ensgs) - len(set(ensgs)),
        },
        "non_ensg_ids": syntax[:50],
        "threshold_sensitivity": sensitivity,
        "bh_check": {
            "max_relative_difference": float(rel.max()),
            "n_relative_difference_gt_1e-6": int((rel > REL_TOL).sum()),
        },
        "panel_comparison": compare_panel(ev7, panel),
        "exploratory": exploratory(ev7),
        "outputs": {"ev7.tsv": sha256(tsv)},
        "code": {
            "module": __name__,
            "sha256": sha256(Path(__file__)),
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "openpyxl": openpyxl.__version__,
            "numpy": np.__version__,
        },
    }
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    LOGGER.info("wrote %s", output)
    return manifest


def main(argv: list[str] | None = None) -> int:
    """Command-line entry point."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ev7", type=Path, required=True)
    parser.add_argument("--panel", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO)
    run(args.ev7, args.panel, args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
