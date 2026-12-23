"""Assemble the single-file Replicell HTML report from validated aggregate results.

Only allowlisted aggregate fields are exported. Leave-one-out fits are pooled to
a range; no donor-level data are read into the payload.
"""

from __future__ import annotations

import argparse
import base64
import csv
import datetime as dt
import hashlib
import json
import math
import os
import re
from pathlib import Path

FIVE = ("FTSJ3", "RINT1", "COASY", "SLC35A2", "SLC31A1")
VERSIONS = ("3.34.1", "4.2.2", "4.10.7")
COHORT = {"nd": 17, "t2d": 17, "pd": 14, "cells": 63350, "total_cells": 99029}
N_SOURCE, N_MAPPED, N_TESTED = 79, 78, 22492
FDR_MAX, LFC_MIN = 0.05, 0.585
SENS = (
    "primary_check",
    "exact66",
    "bmi_ev1",
    "bmi_h5ad",
    "common_centers",
    "up_only",
    "down_only",
)
SAFE_STR = re.compile(r"^[^\x00-\x1f\x7f]{0,200}$")
ENSG = re.compile(r"^ENSG\d{11}$")
PNG_SIG = b"\x89PNG\r\n\x1a\n"
SLOT = re.compile(r"\{\{(STYLES|APP|DATA)\}\}")
Rec = dict[str, object]


class ReportError(ValueError):
    """Raised when an input fails validation."""


def sha256(path: Path) -> str:
    """Return the SHA256 hex digest of a file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise ReportError(msg)


def _num(value: object, where: str, null: bool = False) -> float | None:
    if null and value in (None, "NA", ""):
        return None
    try:
        out = float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        raise ReportError(f"non-numeric {where}") from None
    _check(math.isfinite(out) and not isinstance(value, bool), f"non-finite {where}")
    return out


def _int(value: object, where: str) -> int:
    out = _num(value, where)
    _check(out is not None and out == int(out), f"non-integer {where}")
    return int(out)  # type: ignore[arg-type]


def _str(value: object, where: str) -> str:
    _check(isinstance(value, str) and bool(SAFE_STR.match(value)), f"bad text {where}")
    return value  # type: ignore[return-value]


def _bool(value: str, where: str) -> bool:
    _check(value in ("TRUE", "FALSE"), f"bad boolean {where}")
    return value == "TRUE"


def _tsv(path: Path, cols: tuple[str, ...]) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
        _check(
            set(cols) <= set(reader.fieldnames or ()), f"{path.name}: missing columns"
        )
    return rows


def _manifest(path: Path) -> Rec:
    return json.loads(path.read_text(encoding="utf-8"))


def verify_hashes(data: Path, mapping: Path) -> dict[str, str]:
    """Verify fixed study inputs against recorded manifests; return hashes."""
    files = {
        "primary_result": data / "primary-v1/result.json",
        "primary_manifest": data / "primary-v1/manifest.json",
        "robustness_manifest": data / "robustness-v1/manifest.json",
        "sensitivities": data / "robustness-v1/sensitivities.tsv",
        "secondary": data / "robustness-v1/secondary.tsv",
        "prepare_manifest": data / "prepare-v1/manifest.json",
        "mapping": mapping,
        "ev7": data / "bandesh-ev7-v1/ev7.tsv",
        "ev7_manifest": data / "bandesh-ev7-v1/manifest.json",
        "five_genes": data / "bandesh-fig2a-v1/check-3.34.1/five_genes.tsv",
        "figure": data / "bandesh-fig2a-v1/final/Figure-2A.png",
        "bridge": data / "decomposition-v1/bridge.tsv",
        "donors": data / "prepare-v1/donors.tsv",
    }
    for v in VERSIONS:
        files[f"refit_{v}"] = data / f"bandesh-fig2a-v1/fit-{v}/refit.tsv"
    hashes = {k: sha256(p) for k, p in files.items()}
    prim, rob = (
        _manifest(files["primary_manifest"]),
        _manifest(files["robustness_manifest"]),
    )
    prep = _manifest(files["prepare_manifest"])
    for name, man in (("primary", prim), ("robustness", rob), ("prepare", prep)):
        _check(
            man["input_sha256"]["mapping"] == hashes["mapping"],  # type: ignore[index]
            f"mapping hash differs from {name} manifest",
        )
    _check(prim["result_sha256"] == hashes["primary_result"], "primary result hash")
    _check(
        rob["primary_sha256"]
        == {  # type: ignore[comparison-overlap]
            "manifest.json": hashes["primary_manifest"],
            "result.json": hashes["primary_result"],
        },
        "robustness primary hashes",
    )
    out = rob["output_sha256"]
    _check(
        out
        == {
            "secondary.tsv": hashes["secondary"],  # type: ignore[comparison-overlap]
            "sensitivities.tsv": hashes["sensitivities"],
        },
        "robustness output hashes",
    )
    ev7_out = _manifest(files["ev7_manifest"])["outputs"]
    _check(ev7_out == {"ev7.tsv": hashes["ev7"]}, "ev7 hash")  # type: ignore[comparison-overlap]
    _check(
        prep["output_sha256"]["donors.tsv"] == hashes["donors"],  # type: ignore[index]
        "donors.tsv hash differs from prepare manifest",
    )
    bridge_sums = (files["bridge"].parent / "SHA256SUMS").read_text(encoding="utf-8")
    _check(
        f"{hashes['bridge']}  bridge.tsv" in bridge_sums.splitlines(),
        "bridge.tsv hash differs from decomposition SHA256SUMS",
    )
    sums = files["figure"].parent / "SHA256SUMS"
    recorded = {}
    for line in sums.read_text(encoding="utf-8").splitlines():
        digest, _, name = line.partition("  ")
        recorded[name.split("bandesh-fig2a-v1/")[-1]] = digest
    for key, rel in [
        ("figure", "final/Figure-2A.png"),
        ("five_genes", "check-3.34.1/five_genes.tsv"),
    ] + [(f"refit_{v}", f"fit-{v}/refit.tsv") for v in VERSIONS]:
        _check(recorded.get(rel) == hashes[key], f"{rel} hash differs from SHA256SUMS")
    _check(
        prep["cells_included"] == COHORT["cells"]
        and prep["cells_included"] + prep["cells_excluded"] == COHORT["total_cells"]
        and prep["n_donors"] == COHORT["nd"] + COHORT["t2d"],
        "cohort sizes differ from prepare manifest",
    )
    return hashes


def load_primary(path: Path) -> Rec:
    """Validate the primary result."""
    raw = _manifest(path)
    out: Rec = {
        k: _num(raw[k], f"primary.{k}")
        for k in ("estimate", "se", "ci_low", "ci_high", "p_value", "df")
    }
    out["n_genes_mapped"] = _int(raw["n_genes_mapped"], "primary.n_genes_mapped")
    out["n_genes_source"] = _int(raw["n_genes_source"], "primary.n_genes_source")
    _check(raw["partial_proxy"] is True, "partial_proxy must be true")
    out["partial_proxy"] = True
    out["conclusion"] = _str(raw["conclusion"], "primary.conclusion")
    _check(
        (out["n_genes_mapped"], out["n_genes_source"]) == (N_MAPPED, N_SOURCE),
        "primary gene counts",
    )
    _check(out["ci_low"] <= out["estimate"] <= out["ci_high"], "primary CI")  # type: ignore[operator]
    return out


def load_sensitivities(path: Path, primary: Rec) -> tuple[list[Rec], Rec]:
    """Return non-LOO sensitivity rows and the pooled LOO range."""
    rows = _tsv(path, ("analysis", "status", "n_nd", "n_t2d", "estimate"))
    sens: list[Rec] = []
    loo: list[float] = []
    for i, r in enumerate(rows):
        where = f"sensitivities row {i}"
        rec: Rec = {
            "analysis": _str(r["analysis"], where),
            "status": _str(r["status"], where),
        }
        rec["n_nd"], rec["n_t2d"] = _int(r["n_nd"], where), _int(r["n_t2d"], where)
        for k in ("estimate", "se", "df", "p_value", "ci_low", "ci_high"):
            rec[k] = _num(r[k], f"{where} {k}", null=True)
        rec["conclusion"] = _str(r.get("conclusion", ""), where)
        if r["analysis"] == "loo":
            _check(
                rec["n_nd"] + rec["n_t2d"] == 33 and rec["estimate"] is not None,  # type: ignore[operator]
                f"{where}: LOO size",
            )
            loo.append(rec["estimate"])  # type: ignore[arg-type]
        else:
            sens.append(rec)
    names = [r["analysis"] for r in sens]
    _check(sorted(names) == sorted(SENS), "unexpected sensitivity analyses")
    _check(len(loo) == COHORT["nd"] + COHORT["t2d"], "LOO count")
    check = sens[names.index("primary_check")]
    _check(
        math.isclose(check["estimate"], primary["estimate"], rel_tol=1e-9),  # type: ignore[arg-type]
        "primary_check differs from primary",
    )
    _check(
        (check["n_nd"], check["n_t2d"]) == (COHORT["nd"], COHORT["t2d"]),
        "primary_check group sizes",
    )
    pooled = {
        "n": len(loo),
        "min": min(loo),
        "max": max(loo),
        "positive": sum(v > 0 for v in loo),
    }
    return sens, pooled


def load_genes(secondary: Path, mapping: Path) -> list[Rec]:
    """Join secondary results to source symbols via the mapping."""
    maps = _tsv(
        mapping, ("source_symbol", "direction", "stable_ensg", "include_primary")
    )
    _check(len(maps) == N_SOURCE, "mapping size")
    symbols = {}
    for m in maps:
        if m["include_primary"] == "1":
            _check(m["stable_ensg"] not in symbols, "duplicate mapping ENSG")
            symbols[m["stable_ensg"]] = (m["source_symbol"], m["direction"])
    rows = _tsv(secondary, ("stable_ensg", "direction", "testable", "log2fc"))
    _check(len(rows) == N_MAPPED == len(symbols), "secondary size")
    _check(
        len({r["stable_ensg"] for r in rows}) == N_MAPPED, "duplicate secondary ENSG"
    )
    genes = []
    for r in rows:
        ensg = r["stable_ensg"]
        _check(bool(ENSG.match(ensg)) and ensg in symbols, f"unknown gene {ensg}")
        symbol, direction = symbols[ensg]
        _check(r["direction"] == direction in ("up", "down"), f"{ensg}: direction")
        testable = _bool(r["testable"], ensg)
        lfc = _num(r["log2fc"], ensg, null=True)
        p = _num(r["p_value"], ensg, null=True)
        fdr = _num(r["fdr"], ensg, null=True)
        _check(testable == (lfc is not None), f"{ensg}: testable/log2fc")
        _check(all(v is None or 0 <= v <= 1 for v in (p, fdr)), f"{ensg}: p range")
        concordant = lfc is not None and (lfc > 0) == (direction == "up") and lfc != 0
        genes.append(
            {
                "gene": _str(symbol, ensg),
                "stable_ensg": ensg,
                "direction": direction,
                "log2fc": lfc,
                "p_value": p,
                "fdr": fdr,
                "concordant": concordant,
                "testable": testable,
            }
        )
    return genes


def load_five(path: Path, genes: list[Rec]) -> list[Rec]:
    """Validate the five exploratory genes against the secondary results."""
    rows = _tsv(path, ("gene", "stable_ensg", "source_log2fc", "refit_log2fc"))
    _check(tuple(r["gene"] for r in rows) == FIVE, "five genes")
    by_ensg = {g["stable_ensg"]: g for g in genes}
    out = []
    for r in rows:
        rec: Rec = {"gene": r["gene"], "stable_ensg": r["stable_ensg"]}
        _check(bool(ENSG.match(r["stable_ensg"])), f"{r['gene']}: ENSG")
        for k in (
            "source_log2fc",
            "replicell_log2fc",
            "replicell_fdr",
            "refit_log2fc",
            "refit_fdr",
        ):
            rec[k] = _num(r[k], f"{r['gene']} {k}", null=True)
        g = by_ensg.get(r["stable_ensg"])
        if g is not None:
            _check(rec["replicell_log2fc"] == g["log2fc"], f"{r['gene']}: secondary")
        out.append(rec)
    return out


def load_versions(data: Path) -> list[Rec]:
    """Summarise each edgeR refit and its overlap with EV7 (gene and sign)."""
    ev7 = _tsv(data / "bandesh-ev7-v1/ev7.tsv", ("gene", "log2fc", "selected"))
    ev7_sel = {
        (r["gene"], float(r["log2fc"]) > 0) for r in ev7 if _bool(r["selected"], "ev7")
    }
    out = []
    for v in VERSIONS:
        rows = _tsv(
            data / f"bandesh-fig2a-v1/fit-{v}/refit.tsv",
            ("gene", "log2fc", "fdr", "selected"),
        )
        _check(len(rows) == N_TESTED, f"refit {v} size")
        _check(len({r["gene"] for r in rows}) == N_TESTED, f"refit {v} duplicate")
        sel, fdr_pass = set(), 0
        for r in rows:
            lfc, fdr = _num(r["log2fc"], v), _num(r["fdr"], v)
            fdr_pass += fdr <= FDR_MAX  # type: ignore[operator]
            rule = fdr <= FDR_MAX and abs(lfc) >= LFC_MIN  # type: ignore[operator,arg-type]
            _check(_bool(r["selected"], v) == rule, f"refit {v} selected rule")
            if rule:
                sel.add((r["gene"], lfc > 0))  # type: ignore[operator]
        out.append(
            {
                "version": v,
                "tested": len(rows),
                "fdr_pass": fdr_pass,
                "selected": len(sel),
                "up": sum(s for _, s in sel),
                "down": sum(not s for _, s in sel),
                "overlap": len(sel & ev7_sel),
            }
        )
    return out


def load_bridge(path: Path) -> list[Rec]:
    """Validate the decomposition bridge: five genes per stage, input order."""
    rows = _tsv(
        path,
        (
            "stage",
            "gene",
            "log2fc",
            "p_value",
            "fdr_full",
            "fdr_78",
            "n_tested",
            "change",
        ),
    )
    _check(rows and len(rows) % len(FIVE) == 0, "bridge size")
    out, stages = [], []
    for i in range(0, len(rows), len(FIVE)):
        block = rows[i : i + len(FIVE)]
        stage = block[0]["stage"]
        _check(all(r["stage"] == stage for r in block), "bridge stage blocks")
        _check(stage not in stages, f"duplicate stage {stage}")
        _check(sorted(r["gene"] for r in block) == sorted(FIVE), "bridge genes")
        stages.append(stage)
        for r in block:
            w = f"bridge {stage}/{r['gene']}"
            out.append(
                {
                    "stage": _str(stage, w),
                    "gene": r["gene"],
                    "log2fc": _num(r["log2fc"], w, null=True),
                    "p_value": _num(r["p_value"], w, null=True),
                    "fdr_full": _num(r["fdr_full"], w, null=True),
                    "fdr_78": _num(r["fdr_78"], w, null=True),
                    "n_tested": _int(r["n_tested"], w),
                    "change": _str(r["change"], w),
                }
            )
    return out


def figure_uri(path: Path) -> str:
    """Return the PNG as a base64 data URI."""
    raw = path.read_bytes()
    _check(raw.startswith(PNG_SIG), "figure is not PNG")
    return "data:image/png;base64," + base64.b64encode(raw).decode("ascii")


def safe_json(payload: Rec) -> str:
    """Serialise for inline <script>: ASCII-only, no <, >, & literals."""
    text = json.dumps(payload, ensure_ascii=True, allow_nan=False, sort_keys=False)
    return text.replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")


def render(template: str, styles: str, app: str, data: str) -> str:
    """Fill each placeholder exactly once, in a single pass."""
    for slot in ("STYLES", "APP", "DATA"):
        _check(
            template.count("{{" + slot + "}}") == 1,
            f"template needs one {{{{{slot}}}}}",
        )
    _check("</style" not in styles.lower(), "styles closes its tag")
    _check("</script" not in app.lower(), "app closes its tag")
    parts = {"STYLES": styles, "APP": app, "DATA": data}
    return SLOT.sub(lambda m: parts[m.group(1)], template)


def build(data: Path, mapping: Path, date: str | None = None) -> tuple[Rec, dict]:
    """Validate all inputs and return the payload and input hashes."""
    hashes = verify_hashes(data, mapping)
    primary = load_primary(data / "primary-v1/result.json")
    sens, loo = load_sensitivities(data / "robustness-v1/sensitivities.tsv", primary)
    genes = load_genes(data / "robustness-v1/secondary.tsv", mapping)
    payload: Rec = {
        "primary": primary,
        "sensitivities": sens,
        "loo": loo,
        "genes": genes,
        "five": load_five(data / "bandesh-fig2a-v1/check-3.34.1/five_genes.tsv", genes),
        "bridge": load_bridge(data / "decomposition-v1/bridge.tsv"),
        "versions": load_versions(data),
        "cohort": dict(COHORT),
        "provenance": {
            "date": date or dt.datetime.now(dt.UTC).date().isoformat(),
            "hashes": dict(hashes),
        },
    }
    # Textual guard over every field except the hash-verified PNG, whose
    # base64 can contain pseudonym-like substrings by chance.
    text = json.dumps(payload)
    donors = _tsv(data / "prepare-v1/donors.tsv", ("pseudonym",))
    _check(bool(donors), "donors.tsv is empty")
    for r in donors:
        _check(bool(r["pseudonym"]), "empty donor pseudonym")
        _check(r["pseudonym"] not in text, "donor identifier in payload")
    payload["figure"] = figure_uri(data / "bandesh-fig2a-v1/final/Figure-2A.png")
    return payload, hashes


def _write_private(path: Path, text: str) -> None:
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "w", encoding="utf-8") as handle:
        handle.write(text)


def run(data: Path, mapping: Path, web: Path, output: Path) -> Rec:
    """Validate, render and write Replicell.html and manifest.json."""
    _check(not output.exists(), f"output exists: {output}")
    web_files = {n: web / n for n in ("index.html", "styles.css", "app.js")}
    payload, hashes = build(data, mapping)
    texts = {n: p.read_text(encoding="utf-8") for n, p in web_files.items()}
    html = render(
        texts["index.html"], texts["styles.css"], texts["app.js"], safe_json(payload)
    )
    output.mkdir(parents=True, mode=0o700)
    output.chmod(0o700)
    _write_private(output / "Replicell.html", html)
    manifest: Rec = {
        "inputs": hashes,
        "web": {n: sha256(p) for n, p in web_files.items()},
        "outputs": {"Replicell.html": sha256(output / "Replicell.html")},
        "date": payload["provenance"]["date"],  # type: ignore[index]
        "module": __name__,
        "code_sha256": sha256(Path(__file__)),
    }
    _write_private(output / "manifest.json", json.dumps(manifest, indent=2) + "\n")
    return manifest


def main(argv: list[str] | None = None) -> int:
    """Command-line entry point."""
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("--data", "--mapping", "--web", "--output"):
        parser.add_argument(name, type=Path, required=True)
    args = parser.parse_args(argv)
    run(args.data, args.mapping, args.web, args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
