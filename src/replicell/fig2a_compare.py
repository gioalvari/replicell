"""Compare the published EV7 beta-cell table with a pseudobulk refit.

Inputs are the ``ev7.tsv`` written by :mod:`replicell.fig2a_reference`, a refit
TSV (``gene,log2fc,p_value,fdr,selected``) and the secondary-analysis TSV
(``stable_ensg,direction,testable,log2fc,p_value,fdr``). Genes are aligned by
exact symbol (or exact ``ENSG:SYMBOL`` pair), without aliases or case folding.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
import sys
from pathlib import Path

import numpy as np

FDR_MAX = 0.05
LFC_MIN = 0.585
REL_TOL = 1e-6
SOURCE_LOG2FC = {  # DOI 10.2337/figshare.23925765, table 9
    "FTSJ3": 0.886188899,
    "RINT1": 0.855112388,
    "COASY": 0.531768236,
    "SLC35A2": 0.591213503,
    "SLC31A1": 0.559442852,
}
SOURCE_DOI = "10.2337/figshare.23925765"
NUMERIC = ("log2fc", "p_value", "fdr")
Rec = dict[str, object]


def sha256(path: Path) -> str:
    """Return the SHA256 hex digest of a file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _bool(value: str, where: str) -> bool:
    if value not in ("TRUE", "FALSE"):
        raise ValueError(f"bad selected {value!r} at {where}")
    return value == "TRUE"


def _num(value: str, where: str) -> float:
    out = float(value)
    if not math.isfinite(out):
        raise ValueError(f"non-finite value at {where}")
    return out


def read_tsv(path: Path, columns: tuple[str, ...]) -> list[dict[str, str]]:
    """Read a TSV and require the given columns."""
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    missing = set(columns) - set(rows[0] if rows else {})
    if missing:
        raise ValueError(f"{path.name} lacks columns {sorted(missing)}")
    return rows


def passes(rec: Rec, strict: bool, lfc: float = LFC_MIN) -> bool:
    """Return whether a record passes ``|log2fc|>=lfc`` and the FDR cutoff."""
    fdr = float(rec["fdr"])  # type: ignore[arg-type]
    ok = fdr < FDR_MAX if strict else fdr <= FDR_MAX
    return ok and abs(float(rec["log2fc"])) >= lfc  # type: ignore[arg-type]


def load_ev7(path: Path) -> dict[str, Rec]:
    """Load ev7.tsv keyed by unique symbol and check its selection rule."""
    out: dict[str, Rec] = {}
    cols = ("stable_ensg", "gene", *NUMERIC, "selected")
    for i, row in enumerate(read_tsv(path, cols), start=2):
        where = f"{path.name}:{i}"
        rec: Rec = {k: _num(row[k], where) for k in NUMERIC}
        rec |= {"stable_ensg": row["stable_ensg"], "gene": row["gene"]}
        rec["selected"] = _bool(row["selected"], where)
        if rec["selected"] != passes(rec, strict=True):
            raise ValueError(f"selected inconsistent with threshold at {where}")
        if row["gene"] in out:
            raise ValueError(f"duplicate symbol {row['gene']!r} in {path.name}")
        out[row["gene"]] = rec
    return out


def load_refit(path: Path, ev7: dict[str, Rec]) -> dict[str, Rec]:
    """Load the refit keyed by EV7 symbol; ``ENSG:SYMBOL`` must match exactly.

    Pairs that do not match the EV7 pair are kept under their raw identifier.
    """
    out: dict[str, Rec] = {}
    for i, row in enumerate(read_tsv(path, ("gene", *NUMERIC, "selected")), 2):
        where = f"{path.name}:{i}"
        rec: Rec = {k: _num(row[k], where) for k in NUMERIC}
        rec["selected"] = _bool(row["selected"], where)
        if rec["selected"] != passes(rec, strict=False):
            raise ValueError(f"selected inconsistent with threshold at {where}")
        key = row["gene"]
        if ":" in key:
            ensg, symbol = key.split(":", 1)
            hit = ev7.get(symbol)
            if hit is not None and hit["stable_ensg"] == ensg:
                key = symbol
        if key in out:
            raise ValueError(f"duplicate gene {row['gene']!r} in {path.name}")
        out[key] = rec
    return out


def _stats(values: list[float]) -> dict[str, float | None]:
    if not values:
        return {"median": None, "max": None}
    return {"median": float(np.median(values)), "max": float(np.max(values))}


def _rounded(full: float, shown: float) -> bool:
    return math.isclose(full, shown, rel_tol=REL_TOL) or shown in (
        float(f"{full:.3g}"),
        round(full, 9),
    )


def _fmt(value: object) -> str:
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    return repr(value) if isinstance(value, float) else str(value)


def _write(path: Path, header: list[str], rows: list[list[object]]) -> None:
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join(_fmt(v) for v in row) + "\n")


def compare(ev7: dict[str, Rec], refit: dict[str, Rec]) -> tuple[Rec, list]:
    """Return the summary and selection-mismatch rows."""
    common = sorted(set(ev7) & set(refit))
    lfc_e = np.array([ev7[g]["log2fc"] for g in common], dtype=float)
    lfc_r = np.array([refit[g]["log2fc"] for g in common], dtype=float)
    pearson = float(np.corrcoef(lfc_e, lfc_r)[0, 1]) if len(common) > 1 else None
    deltas: Rec = {"log2fc_abs": _stats(list(np.abs(lfc_e - lfc_r)))}
    for k in ("p_value", "fdr"):
        diffs = [abs(ev7[g][k] - refit[g][k]) for g in common]  # type: ignore[operator]
        beyond = [
            g
            for g in common
            if not _rounded(float(refit[g][k]), float(ev7[g][k]))  # type: ignore[arg-type]
        ]
        deltas[f"{k}_abs"] = _stats(diffs)
        deltas[f"{k}_beyond_rounding"] = len(beyond)
    cutoffs = {}
    for name, lfc in (("0.585", LFC_MIN), ("log2(1.5)", math.log2(1.5))):
        for strict in (True, False):
            label = f"abs_lfc>={name},fdr{'<' if strict else '<='}0.05"
            cutoffs[label] = {
                src: sum(passes(r, strict, lfc) for r in recs.values())
                for src, recs in (("ev7", ev7), ("refit", refit))
            }
    sel_e = {g for g, r in ev7.items() if r["selected"]}
    sel_r = {g for g, r in refit.items() if r["selected"]}
    both = sel_e & sel_r
    flips = sorted(
        g
        for g in both
        if (ev7[g]["log2fc"] > 0) != (refit[g]["log2fc"] > 0)  # type: ignore[operator]
    )
    mismatches = []
    for g in sorted(sel_e ^ sel_r | set(flips)):
        e, r = ev7.get(g), refit.get(g)
        mismatches.append(
            [
                g,
                e["stable_ensg"] if e else None,
                e["log2fc"] if e else None,
                e["fdr"] if e else None,
                e["selected"] if e else None,
                r["log2fc"] if r else None,
                r["fdr"] if r else None,
                r["selected"] if r else None,
                g in flips,
            ]
        )
    summary: Rec = {
        "denominators": {
            "ev7_genes": len(ev7),
            "refit_genes": len(refit),
            "common_genes": len(common),
            "ev7_only": len(set(ev7) - set(refit)),
            "refit_only": len(set(refit) - set(ev7)),
        },
        "coverage_of_ev7": len(common) / len(ev7) if ev7 else None,
        "log2fc_pearson_r_common": pearson,
        "deltas_common": deltas,
        "counts_by_cutoff": cutoffs,
        "selection": {
            "ev7_selected": len(sel_e),
            "refit_selected": len(sel_r),
            "both": len(both),
            "both_sign_flip": len(flips),
            "ev7_only": len(sel_e - sel_r),
            "ev7_only_absent_in_refit": len(sel_e - set(refit)),
            "refit_only": len(sel_r - sel_e),
        },
    }
    return summary, mismatches


def five_genes(
    ev7: dict[str, Rec], refit: dict[str, Rec], secondary: Path
) -> list[list[object]]:
    """Build the five-gene rows; secondary rows are matched by EV7 stable_ensg."""
    rows = read_tsv(secondary, ("stable_ensg", "direction", "testable", *NUMERIC))
    out = []
    for gene, src in SOURCE_LOG2FC.items():
        e, r = ev7.get(gene), refit.get(gene)
        ensg = e["stable_ensg"] if e else None
        hits = [x for x in rows if ensg and x["stable_ensg"] == ensg]
        if len(hits) > 1:
            raise ValueError(f"{gene}: {ensg} not unique in {secondary.name}")
        s = hits[0] if hits else None
        rep_lfc = _num(s["log2fc"], gene) if s else None
        rep_fdr = _num(s["fdr"], gene) if s else None

        def opp(v: object) -> bool | None:
            return None if v is None else float(v) < 0  # type: ignore[arg-type]

        out.append(
            [gene, ensg, src, rep_lfc, rep_fdr, opp(rep_lfc)]
            + [e[k] if e else None for k in (*NUMERIC, "selected")]
            + [opp(e["log2fc"] if e else None)]
            + [r[k] if r else None for k in (*NUMERIC, "selected")]
            + [opp(r["log2fc"] if r else None)]
        )
    return out


FIVE_HEADER = [
    "gene", "stable_ensg", "source_log2fc", "replicell_log2fc", "replicell_fdr",
    "replicell_opposite", "ev7_log2fc", "ev7_p_value", "ev7_fdr", "ev7_selected",
    "ev7_opposite", "refit_log2fc", "refit_p_value", "refit_fdr",
    "refit_selected", "refit_opposite",
]  # fmt: skip
MISMATCH_HEADER = [
    "gene", "stable_ensg", "ev7_log2fc", "ev7_fdr", "ev7_selected",
    "refit_log2fc", "refit_fdr", "refit_selected", "sign_flip",
]  # fmt: skip


def run(ev7_path: Path, refit_path: Path, secondary: Path, output: Path) -> Rec:
    """Run the comparison and write outputs to a new private directory."""
    if output.exists():
        raise FileExistsError(f"output exists: {output}")
    ev7 = load_ev7(ev7_path)
    refit = load_refit(refit_path, ev7)
    summary, mismatches = compare(ev7, refit)
    five = five_genes(ev7, refit, secondary)
    output.mkdir(parents=True, mode=0o700)
    _write(output / "selection_mismatches.tsv", MISMATCH_HEADER, mismatches)
    _write(output / "five_genes.tsv", FIVE_HEADER, five)
    summary["thresholds"] = {
        "abs_log2fc_ge": LFC_MIN,
        "ev7_fdr": "< 0.05",
        "refit_fdr": "<= 0.05",
        "alignment": "exact symbol or exact ENSG:SYMBOL pair; no aliases/case folding",
    }
    summary["five_genes_source"] = {"doi": SOURCE_DOI, "table": 9}
    summary["inputs"] = {
        n: {"file": str(p), "sha256": sha256(p)}
        for n, p in (("ev7", ev7_path), ("refit", refit_path), ("secondary", secondary))
    }
    summary["outputs"] = {
        f.name: sha256(f) for f in sorted(output.iterdir()) if f.suffix == ".tsv"
    }
    summary["code"] = {
        "module": __name__,
        "sha256": sha256(Path(__file__)),
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "platform": platform.platform(),
    }
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def main(argv: list[str] | None = None) -> int:
    """Command-line entry point."""
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("--ev7", "--refit", "--secondary", "--output"):
        parser.add_argument(name, type=Path, required=True)
    args = parser.parse_args(argv)
    run(args.ev7, args.refit, args.secondary, args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
