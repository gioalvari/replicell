"""Export the frozen T2D beta-cell result as one study-contract JSON record.

Inputs are validated through :func:`replicell.report.build`; only aggregate
fields are exported (no donor identifiers, no gene-level rows).
"""

from __future__ import annotations

import argparse
import json
import math
import os
from collections.abc import Sequence
from pathlib import Path

from replicell import report
from replicell.cli import EXPECTED_SHA256

Rec = dict[str, object]

SENS_LABELS: dict[str, str] = {
    "exact66": "Exact symbol matches only (50 up / 16 down genes)",
    "bmi_ev1": "Adjusted for BMI (EV1 values)",
    "bmi_h5ad": "Adjusted for BMI (H5AD values)",
    "common_centers": "Centres contributing both groups",
}
EXPECTED_LOO = 34
MAX_TEXT = 220

TEXT: dict[str, object] = {
    "id": "t2d",
    "title": "Elgamal T2D beta-cell signature in an independent islet cohort",
    "short_title": "T2D beta-cell signature",
    "tissue": "Pancreatic islets",
    "cell_type": "Beta cells",
    "endpoint": "Signed signature score (mean log2 CPM up genes minus down genes)",
    "question": (
        "Is the HPAP-derived T2D beta-cell signature higher in T2D than "
        "non-diabetic donors in an independent cohort?"
    ),
    "source": "Elgamal et al. 2023, HPAP single-cell T2D signature (Table 9)",
    "source_url": "https://doi.org/10.2337/figshare.23925765",
    "target": "Bandesh et al. 2026, beta-cell donor pseudobulk",
    "target_url": "https://doi.org/10.1038/s44318-026-00744-w",
    "design": "Retrospective case-control comparison of donor-level pseudobulk scores",
    "contrast": "T2D minus non-diabetic",
    "unit": "Score units (log2 CPM difference)",
    "expected": "positive",
    "method": (
        "OLS of donor score on diagnosis adjusted for age, sex and chemistry; "
        "HC3 standard errors, two-sided t interval"
    ),
    "interpretation": (
        "T2D donors had a higher partial signature score; direction agrees with "
        "the source study. Associational, not causal."
    ),
    "limitations": [
        "Partial signature: 78 of 79 source genes mapped.",
        "Retrospective analysis, protocol not registered.",
        "Residual centre and procurement effects cannot be excluded.",
        "Different pipeline from the source; not a reproduction of EV7.",
    ],
    "detail_file": "T2D.html",
}


class StudyError(ValueError):
    """Raised when inputs fail validation; messages carry no identifiers."""


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise StudyError(msg)


def _finite(value: object, where: str) -> float:
    _check(
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(value),
        f"non-finite {where}",
    )
    return float(value)  # type: ignore[arg-type]


def verify_protocol(protocol: Path, data: Path) -> str:
    """Check the protocol digest against cli.py and the primary manifest.

    Parameters
    ----------
    protocol : Path
        STUDY_PROTOCOL.md.
    data : Path
        Root of the private data directory.

    Returns
    -------
    str
        Verified SHA-256 hex digest.
    """
    digest = report.sha256(protocol)
    manifest = json.loads((data / "primary-v1/manifest.json").read_text("utf-8"))
    recorded = manifest.get("input_sha256", {}).get("protocol")
    _check(digest == EXPECTED_SHA256["protocol"], "protocol differs from cli.py")
    _check(digest == recorded, "protocol differs from primary manifest")
    return digest


def to_study(payload: Rec, hashes: dict[str, str], protocol_sha256: str) -> Rec:
    """Convert a validated report payload to the study contract.

    Parameters
    ----------
    payload : dict
        Output of :func:`replicell.report.build`.
    hashes : dict
        Verified input hashes; ``primary_result`` is used as input hash.
    protocol_sha256 : str
        Verified protocol digest.

    Returns
    -------
    dict
        Single study record with the exact contract keys.
    """
    prim = payload["primary"]
    cohort = payload["cohort"]
    loo = payload["loo"]
    _check(all(isinstance(x, dict) for x in (prim, cohort, loo)), "payload structure")
    by_name = {s["analysis"]: s for s in payload["sensitivities"]}  # type: ignore[union-attr,index]
    sens = []
    for key, label in SENS_LABELS.items():
        s = by_name.get(key)
        _check(s is not None and s["status"] == "ok", f"sensitivity {key}")
        sens.append(
            {
                "label": label,
                "estimate": _finite(s["estimate"], key),  # type: ignore[index]
                "ci_low": _finite(s["ci_low"], key),  # type: ignore[index]
                "ci_high": _finite(s["ci_high"], key),  # type: ignore[index]
                "n_case": int(s["n_t2d"]),  # type: ignore[index]
                "n_control": int(s["n_nd"]),  # type: ignore[index]
            }
        )
    _check(loo["n"] == EXPECTED_LOO, "LOO count")
    est = _finite(prim["estimate"], "estimate")
    lo, hi = _finite(prim["ci_low"], "ci_low"), _finite(prim["ci_high"], "ci_high")
    p = _finite(prim["p_value"], "p_value")
    _check(lo <= est <= hi and 0 <= p <= 1, "primary interval or p-value")
    t = TEXT
    out: Rec = {
        **{k: t[k] for k in ("id", "title", "short_title", "tissue", "cell_type")},
        **{k: t[k] for k in ("endpoint", "question", "source", "source_url")},
        **{k: t[k] for k in ("target", "target_url", "design", "contrast", "unit")},
        "expected": t["expected"],
        "n_case": int(cohort["t2d"]),
        "n_control": int(cohort["nd"]),
        "paired": False,
        "estimate": est,
        "ci_low": lo,
        "ci_high": hi,
        "p_value": p,
        "method": t["method"],
        "interpretation": t["interpretation"],
        "limitations": list(t["limitations"]),  # type: ignore[call-overload]
        "sensitivities": sens,
        "loo": {
            "n": int(loo["n"]),
            "min": _finite(loo["min"], "loo.min"),
            "max": _finite(loo["max"], "loo.max"),
        },
        "protocol_sha256": protocol_sha256,
        "input_sha256": hashes["primary_result"],
        "detail_file": t["detail_file"],
    }
    validate(out)
    return out


def validate(rec: Rec) -> None:
    """Validate text lengths, URLs and the limitation count."""
    for k, v in rec.items():
        if isinstance(v, str):
            _check(0 < len(v) < MAX_TEXT and "\n" not in v, f"text {k}")
    for k in ("source_url", "target_url"):
        _check(str(rec[k]).startswith("https://doi.org/"), f"{k} must be https DOI")
    lims = rec["limitations"]
    _check(isinstance(lims, list) and 3 <= len(lims) <= 4, "limitations count")
    for item in lims:  # type: ignore[union-attr]
        _check(isinstance(item, str) and 0 < len(item) < MAX_TEXT, "limitation text")


def build(data: Path, mapping: Path, protocol: Path) -> Rec:
    """Validate all inputs and return the study record (nothing is written)."""
    digest = verify_protocol(protocol, data)
    payload, hashes = report.build(data, mapping)
    rec = to_study(payload, hashes, digest)
    text = json.dumps(rec)
    for line in (data / "prepare-v1/donors.tsv").read_text("utf-8").splitlines()[1:]:
        pseudonym = line.split("\t", 1)[0]
        _check(bool(pseudonym) and pseudonym not in text, "donor identifier in output")
    return rec


def write(rec: Rec, output: Path) -> None:
    """Write the record as JSON with mode 0600; never overwrite."""
    fd = os.open(output, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "w", encoding="utf-8") as handle:
        json.dump(rec, handle, indent=2, allow_nan=False)
        handle.write("\n")


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entry point."""
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("data", "mapping", "protocol", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        _check(not args.output.exists(), "output exists")
        write(build(args.data, args.mapping, args.protocol), args.output)
    except (StudyError, report.ReportError, OSError, KeyError) as exc:
        parser.exit(2, f"t2d_study: {type(exc).__name__}: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
