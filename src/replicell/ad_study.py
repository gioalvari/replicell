"""Run the frozen AD microglial signature case and write a studies.py study file.

Usage::

    python -m replicell.ad_study --prepared DIR --protocol ad.md \
        --rscript /path/to/Rscript --output NEWDIR

Verifies the frozen protocol and prepared-input hashes, runs
``Rscript --vanilla stats/ad_fit.R PREPARED_DIR OUTPUT_TSV`` from the checkout
root, validates the aggregate fit table and writes ``fit.tsv``, ``study.json``
and ``manifest.json`` into a new private directory. No donor-level data are
exported or logged.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import shutil
import subprocess
from pathlib import Path

from replicell.report import sha256
from replicell.studies import validate_study

PROTOCOL_SHA256 = "1da27477e864d322ea5de85e765cc7940a7dad36b6f696c101f56788235ce635"
H5AD_SHA256 = "3591220dc13aa39aa1d8d551fb8384bd32b205920cae79f399d11b1e72e07011"
SOURCE_SHA256 = "1c29bcbd09acabe4f7960379d75b1f94f39d8599f2ca0d700be954fc4c3e35b5"
PREPARED = ("counts.tsv", "donors.tsv", "signature.tsv")
COLUMNS = (
    "analysis",
    "n_case",
    "n_control",
    "estimate",
    "se",
    "df",
    "p_value",
    "ci_low",
    "ci_high",
    "loo_n",
    "loo_min",
    "loo_max",
)
ANALYSES = ("primary", "exact33", "no_pmi", "unadjusted", "high_only")
LABELS = {
    "exact33": "Exact symbol matches only (33 genes)",
    "no_pmi": "Without PMI adjustment",
    "unadjusted": "Unadjusted group-only model",
    "high_only": "High vs Low/Not AD, full covariates",
}
N_CASE, N_CONTROL, PRIMARY_DF = 59, 21, 73
REPO = Path(__file__).resolve().parents[2]
TIMEOUT_S = 3600
Rec = dict[str, object]


class AdStudyError(ValueError):
    """Raised when an input or the fit output fails validation."""


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AdStudyError(msg)


def verify_inputs(prepared: Path, protocol: Path) -> dict[str, str]:
    """Check the protocol and prepared-manifest hashes; return verified hashes."""
    _check(sha256(protocol) == PROTOCOL_SHA256, "protocol hash differs from frozen")
    man = json.loads((prepared / "manifest.json").read_text(encoding="utf-8"))
    _check(
        man.get("input_sha256")
        == {"h5ad": H5AD_SHA256, "source": SOURCE_SHA256, "protocol": PROTOCOL_SHA256},
        "prepared manifest input_sha256 differs from frozen inputs",
    )
    actual = {n: sha256(prepared / n) for n in PREPARED}
    _check(man.get("output_sha256") == actual, "prepared TSV hashes differ")
    return {
        "protocol": PROTOCOL_SHA256,
        "h5ad": H5AD_SHA256,
        "source": SOURCE_SHA256,
        "prepared_manifest": sha256(prepared / "manifest.json"),
    } | {f"prepared/{n}": h for n, h in actual.items()}


def _val(raw: str, where: str) -> float | None:
    if raw == "NA":
        return None
    try:
        out = float(raw)
    except ValueError:
        raise AdStudyError(f"non-numeric {where}") from None
    _check(math.isfinite(out), f"non-finite {where}")
    return out


def read_fit(path: Path) -> dict[str, Rec]:
    """Read and validate the five-row fit table."""
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        rows = list(reader)
    _check(bool(rows) and tuple(rows[0]) == COLUMNS, "fit.tsv columns differ")
    _check(tuple(r[0] for r in rows[1:]) == ANALYSES, "fit.tsv analyses differ")
    out: dict[str, Rec] = {}
    for r in rows[1:]:
        _check(len(r) == len(COLUMNS), f"{r[0]}: column count")
        rec: Rec = {
            c: _val(v, f"{r[0]}.{c}") for c, v in zip(COLUMNS[1:], r[1:], strict=True)
        }
        name = r[0]
        for k in ("n_case", "n_control"):
            v = rec[k]
            _check(v is not None and v == int(v) and v >= 2, f"{name}.{k}")  # type: ignore[operator,arg-type]
            rec[k] = int(v)  # type: ignore[arg-type]
        stats = [
            rec[k] for k in ("estimate", "se", "df", "p_value", "ci_low", "ci_high")
        ]
        if all(v is not None for v in stats):
            _check(rec["se"] > 0 and rec["df"] > 0, f"{name}: se/df")  # type: ignore[operator]
            _check(0 <= rec["p_value"] <= 1, f"{name}: p_value")  # type: ignore[operator]
            _check(rec["ci_low"] <= rec["estimate"] <= rec["ci_high"], f"{name}: CI")  # type: ignore[operator]
            rec["estimable"] = True
        else:
            _check(all(v is None for v in stats), f"{name}: partially missing stats")
            rec["estimable"] = False
        loo = [rec[k] for k in ("loo_n", "loo_min", "loo_max")]
        if name == "primary":
            _check(all(v is not None for v in loo), "primary: loo fields required")
            _check(rec["loo_n"] == N_CASE + N_CONTROL, "primary: loo_n")
            _check(rec["loo_min"] <= rec["loo_max"], "primary: loo range")  # type: ignore[operator]
        else:
            _check(all(v is None for v in loo), f"{name}: loo fields must be NA")
        out[name] = rec
    p = out["primary"]
    _check(bool(p["estimable"]), "primary fit not estimable")
    _check((p["n_case"], p["n_control"]) == (N_CASE, N_CONTROL), "primary sample sizes")
    _check(p["df"] == PRIMARY_DF, "primary df")
    for name in ("exact33", "no_pmi", "unadjusted"):
        _check(
            (out[name]["n_case"], out[name]["n_control"]) == (N_CASE, N_CONTROL),
            f"{name}: sample sizes",
        )
    hi = out["high_only"]
    _check(hi["n_case"] < N_CASE and hi["n_control"] == N_CONTROL, "high_only sizes")  # type: ignore[operator]
    return out


def build_study(fit: dict[str, Rec]) -> Rec:
    """Return the validated studies.py record for the AD case."""
    p = fit["primary"]
    if p["ci_low"] > 0:  # type: ignore[operator]
        verdict = "The 95% interval lies above zero, which supports transfer."
    elif p["ci_high"] < 0:  # type: ignore[operator]
        verdict = "The 95% interval lies below zero, which opposes transfer."
    else:
        verdict = "The 95% interval includes zero, so the result is inconclusive."
    limitations = [
        "Partial proxy: 34 of 35 source genes are mapped (GPX1 absent, not imputed).",
        "Target cells are mixed Microglia-PVM, including perivascular macrophages.",
        "AD neuropathology definitions and brain areas differ between source "
        "(ROSMAP BA10) and target (SEA-AD DLPFC, ADNC).",
        "Clinical dementia is not the endpoint.",
        "Donor overlap between ROSMAP and ACT/ADRC cannot be ruled out.",
        "Covariates are grouped bins; residual confounding and ascertainment remain.",
        "A score contrast is not a classifier, causal evidence or a test of each gene.",
    ]
    unest = [LABELS[n] for n in LABELS if not fit[n]["estimable"]]
    if unest:
        limitations.append("Unestimable sensitivity fits: " + "; ".join(unest) + ".")
    study: Rec = {
        "id": "ad",
        "title": "Microglial AD pathology signature in SEA-AD prefrontal cortex",
        "short_title": "AD microglia",
        "tissue": "Dorsolateral prefrontal cortex",
        "cell_type": "Microglia-PVM",
        "endpoint": "Signature score (up minus down genes, log2 CPM)",
        "question": "Does the Mathys et al. 2019 microglial AD-pathology signature "
        "shift in the same direction in SEA-AD donors with higher AD neuropathology?",
        "source": "Mathys et al., Nature 2019 (ROSMAP)",
        "source_url": "https://doi.org/10.1038/s41586-019-1195-2",
        "target": "SEA-AD, ACT and UW ADRC (Gabitto et al., Nat Neurosci 2024)",
        "target_url": "https://doi.org/10.1038/s41593-024-01774-5",
        "design": "Donor-level case-control, 10x 3' v3 nuclei",
        "contrast": "ADNC Intermediate/High minus Not AD/Low",
        "unit": "log2 CPM score difference",
        "expected": "positive",
        "n_case": p["n_case"],
        "n_control": p["n_control"],
        "paired": False,
        "estimate": p["estimate"],
        "ci_low": p["ci_low"],
        "ci_high": p["ci_high"],
        "p_value": p["p_value"],
        "method": "OLS per donor adjusted for age, sex and PMI bins; HC3 SE, "
        "t reference df 73; TMM log2 CPM signature score.",
        "interpretation": verdict,
        "limitations": limitations,
        "sensitivities": [
            {
                "label": LABELS[n],
                "estimate": fit[n]["estimate"],
                "ci_low": fit[n]["ci_low"],
                "ci_high": fit[n]["ci_high"],
                "n_case": fit[n]["n_case"],
                "n_control": fit[n]["n_control"],
            }
            for n in LABELS
            if fit[n]["estimable"]
        ],
        "loo": {"n": int(p["loo_n"]), "min": p["loo_min"], "max": p["loo_max"]},  # type: ignore[arg-type]
        "protocol_sha256": PROTOCOL_SHA256,
        "input_sha256": H5AD_SHA256,
        "detail_file": None,
    }
    return validate_study(study)


def run_fit(rscript: Path, prepared: Path, out_tsv: Path) -> None:
    """Run ``stats/ad_fit.R`` without a shell; R output is not relayed."""
    proc = subprocess.run(  # noqa: S603 - fixed argument list, no shell
        [
            str(rscript),
            "--vanilla",
            "stats/ad_fit.R",
            str(prepared.resolve()),
            str(out_tsv.resolve()),
        ],
        cwd=REPO,
        capture_output=True,
        timeout=TIMEOUT_S,
        check=False,
        env={"PATH": os.environ.get("PATH", ""), "LC_ALL": "C"},
    )
    _check(proc.returncode == 0, f"ad_fit.R failed with exit code {proc.returncode}")
    _check(out_tsv.is_file(), "ad_fit.R wrote no output table")


def _write_private(path: Path, text: str) -> None:
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "w", encoding="utf-8") as handle:
        handle.write(text)


def run(prepared: Path, protocol: Path, rscript: Path, output: Path) -> Rec:
    """Verify, fit, validate and write outputs to a new private directory."""
    _check(not output.exists(), "output directory exists; refusing to overwrite")
    hashes = verify_inputs(prepared, protocol)
    output.mkdir(parents=True, mode=0o700)
    output.chmod(0o700)
    try:
        fit_tsv = output / "fit.tsv"
        run_fit(rscript, prepared, fit_tsv)
        fit_tsv.chmod(0o600)
        study = build_study(read_fit(fit_tsv))
        _write_private(output / "study.json", json.dumps(study, indent=2) + "\n")
        manifest: Rec = {
            "inputs": hashes,
            "code_sha256": {
                "replicell/ad_study.py": sha256(Path(__file__)),
                "stats/ad_fit.R": sha256(REPO / "stats/ad_fit.R")
                if (REPO / "stats/ad_fit.R").is_file()
                else None,
            },
            "outputs": {n: sha256(output / n) for n in ("fit.tsv", "study.json")},
        }
        _write_private(output / "manifest.json", json.dumps(manifest, indent=2) + "\n")
    except BaseException:
        shutil.rmtree(output)
        raise
    return manifest


def main(argv: list[str] | None = None) -> int:
    """Command-line entry point."""
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("--prepared", "--protocol", "--rscript", "--output"):
        parser.add_argument(name, type=Path, required=True)
    args = parser.parse_args(argv)
    run(args.prepared, args.protocol, args.rscript, args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
