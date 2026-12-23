"""Frozen IPF v1 compositional transport check (Habermann GSE135893 metadata).

Implements ``protocols/ipf.md`` (SHA256 pinned below): donor-level percentage of
AT2 cells among author-labelled epithelial cells, IPF minus Control, Welch
two-sided t test with 95% CI. Outputs are aggregate only (no donor IDs).
The t distribution is computed in pure Python (no SciPy dependency).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import logging
import math
import os
import platform
import statistics
import sys
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path

LOGGER = logging.getLogger(__name__)

PROTOCOL_SHA256 = "dee28f7b4fc0b3b09f7c8ddf22d2748398de42f217561c1baa03f9bb7a82f5ea"
INPUT_SHA256 = "5c67b3717375859aafc4463024847cf30d7af7bb9d5f4ad9a5364ee6d7726bf5"
EXPECTED_CELLS = 114396
EXPECTED_DONORS = 30
EXPECTED_N = {"IPF": 12, "Control": 10}
STATUS = {"IPF": "Disease", "Control": "Control"}
REQUIRED = (
    "orig.ident",
    "Diagnosis",
    "Sample_Name",
    "Sample_Source",
    "Status",
    "population",
    "celltype",
)
EPI = "Epithelial"
AT2 = "AT2"
TRANSITIONAL = "Transitional AT2"
SHARED_SOURCE = "Vanderbilt"
MIN_EPI = 100
ALPHA = 0.05
MAX_TEXT = 214

Rec = dict[str, object]


class ProtocolError(ValueError):
    """Raised when an input violates the frozen protocol stop rules."""


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise ProtocolError(msg)


# --------------------------------------------------------------------------- stats
def _betacf(a: float, b: float, x: float) -> float:
    """Continued fraction for the regularized incomplete beta (Lentz)."""
    tiny = 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = 1.0 / (d if abs(d) > tiny else tiny)
    h = d
    for m in range(1, 500):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        d = 1.0 / (d if abs(d) > tiny else tiny)
        c = 1.0 + aa / c if abs(1.0 + aa / c) > tiny else tiny
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        d = 1.0 / (d if abs(d) > tiny else tiny)
        c = 1.0 + aa / c if abs(1.0 + aa / c) > tiny else tiny
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-15:
            return h
    raise ArithmeticError("incomplete beta did not converge")  # pragma: no cover


def _betainc(a: float, b: float, x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbt = (
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * math.log(x)
        + b * math.log1p(-x)
    )
    bt = math.exp(lbt)
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def t_sf2(t: float, df: float) -> float:
    """Two-sided p-value P(|T| >= |t|) for Student t with ``df`` degrees."""
    return _betainc(df / 2.0, 0.5, df / (df + t * t))


def t_ppf(q: float, df: float) -> float:
    """Quantile of the t distribution for ``0.5 < q < 1`` (bisection)."""
    _check(0.5 < q < 1.0, "quantile must be in (0.5, 1)")
    lo, hi = 0.0, 1e6
    for _ in range(200):
        mid = (lo + hi) / 2.0
        if 1.0 - t_sf2(mid, df) / 2.0 < q:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


@dataclass(frozen=True)
class Welch:
    """Welch two-sample result (case minus control)."""

    estimate: float
    ci_low: float
    ci_high: float
    p_value: float
    df: float
    mean_case: float
    mean_control: float
    sd_case: float
    sd_control: float
    n_case: int
    n_control: int


def welch(case: Sequence[float], control: Sequence[float]) -> Welch | None:
    """Welch t test; ``None`` when not estimable (n<2 or zero variance)."""
    n1, n2 = len(case), len(control)
    if n1 < 2 or n2 < 2:
        return None
    m1, m2 = statistics.fmean(case), statistics.fmean(control)
    v1, v2 = statistics.variance(case), statistics.variance(control)
    se2 = v1 / n1 + v2 / n2
    if se2 <= 0.0:
        return None
    se = math.sqrt(se2)
    df = se2**2 / ((v1 / n1) ** 2 / (n1 - 1) + (v2 / n2) ** 2 / (n2 - 1))
    diff = m1 - m2
    half = t_ppf(1.0 - ALPHA / 2.0, df) * se
    return Welch(
        diff,
        diff - half,
        diff + half,
        t_sf2(diff / se, df),
        df,
        m1,
        m2,
        math.sqrt(v1),
        math.sqrt(v2),
        n1,
        n2,
    )


def holm(pvals: Sequence[float]) -> list[float]:
    """Holm step-down adjusted p-values (same order as input)."""
    order = sorted(range(len(pvals)), key=lambda i: pvals[i])
    out = [0.0] * len(pvals)
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, min(1.0, (len(pvals) - rank) * pvals[i]))
        out[i] = run
    return out


# --------------------------------------------------------------------------- data
@dataclass
class Donor:
    """Aggregated per-donor counts (identifier never exported)."""

    diagnosis: str
    status: str
    source: str
    libraries: set[str] = field(default_factory=set)
    epi: int = 0
    at2: int = 0
    transitional: int = 0

    def pct(self, transitional: bool = False) -> float:
        """Percentage of AT2 (optionally + Transitional AT2) among epithelium."""
        num = self.at2 + (self.transitional if transitional else 0)
        return 100.0 * num / self.epi


def sha256(path: Path) -> str:
    """SHA256 hex digest of a file."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load(raw: bytes) -> tuple[dict[str, Donor], int]:
    """Parse gzipped metadata and aggregate per donor with protocol checks."""
    text = gzip.decompress(raw).decode("utf-8")
    reader = csv.reader(io.StringIO(text))
    header = next(reader, None)
    _check(header is not None, "empty metadata")
    assert header is not None  # noqa: S101 - narrowing for type checkers
    for col in REQUIRED:
        _check(header.count(col) == 1, f"missing or duplicated column {col!r}")
    idx = {c: header.index(c) for c in REQUIRED}
    keys: set[str] = set()
    lib_donor: dict[str, str] = {}
    donors: dict[str, Donor] = {}
    n = 0
    for row in reader:
        _check(len(row) == len(header), f"malformed row {n + 2}")
        key = row[0]
        _check(bool(key) and key not in keys, "empty or duplicated cell key")
        keys.add(key)
        n += 1
        get = {c: row[i] for c, i in idx.items()}
        name, lib = get["Sample_Name"], get["orig.ident"]
        _check(bool(name) and bool(lib), "empty donor or library identifier")
        _check(lib_donor.setdefault(lib, name) == name, "library maps to >1 donor")
        d = donors.get(name)
        if d is None:
            d = donors[name] = Donor(
                get["Diagnosis"], get["Status"], get["Sample_Source"]
            )
        _check(
            (d.diagnosis, d.status, d.source)
            == (get["Diagnosis"], get["Status"], get["Sample_Source"]),
            "inconsistent Diagnosis/Status/Sample_Source within donor",
        )
        d.libraries.add(lib)
        if get["population"] == EPI:
            d.epi += 1
            d.at2 += get["celltype"] == AT2
            d.transitional += get["celltype"] == TRANSITIONAL
    _check(n == EXPECTED_CELLS, f"expected {EXPECTED_CELLS} cells, got {n}")
    _check(len(donors) == EXPECTED_DONORS, f"expected {EXPECTED_DONORS} donors")
    return donors, n


def select(donors: dict[str, Donor]) -> dict[str, list[Donor]]:
    """IPF and Control donors with positive epithelial denominator."""
    groups: dict[str, list[Donor]] = {"IPF": [], "Control": []}
    for d in donors.values():
        if d.diagnosis in groups:
            _check(
                d.status == STATUS[d.diagnosis], "Status inconsistent with Diagnosis"
            )
            if d.epi > 0:
                groups[d.diagnosis].append(d)
    for g, want in EXPECTED_N.items():
        _check(len(groups[g]) == want, f"expected {want} {g} donors with epithelium")
    return groups


# --------------------------------------------------------------------------- analysis
Filter = Callable[[Donor], bool]
SENSITIVITIES: tuple[tuple[str, str, Filter, bool], ...] = (
    ("at2_positive", "AT2-positive donors only", lambda d: d.at2 > 0, False),
    ("with_transitional", "AT2 plus Transitional AT2 numerator", lambda d: True, True),
    (
        "min_epi_100",
        "Donors with >=100 epithelial cells",
        lambda d: d.epi >= MIN_EPI,
        False,
    ),
    (
        "vanderbilt",
        "Shared Vanderbilt source only",
        lambda d: d.source == SHARED_SOURCE,
        False,
    ),
)


def _vals(ds: Iterable[Donor], transitional: bool = False) -> list[float]:
    return [d.pct(transitional) for d in ds]


def analyse(groups: dict[str, list[Donor]]) -> Rec:
    """Primary Welch contrast, sensitivities and leave-one-out summary."""
    case, ctrl = groups["IPF"], groups["Control"]
    primary = welch(_vals(case), _vals(ctrl))
    _check(primary is not None, "primary contrast not estimable")
    assert primary is not None  # noqa: S101
    sens: list[Rec] = []
    for key, label, keep, trans in SENSITIVITIES:
        c = [d for d in case if keep(d)]
        k = [d for d in ctrl if keep(d)]
        res = welch(_vals(c, trans), _vals(k, trans))
        sens.append(
            {
                "key": key,
                "label": label,
                "estimable": res is not None,
                "excluded_case": len(case) - len(c),
                "excluded_control": len(ctrl) - len(k),
                "result": res,
            }
        )
    loo: list[float] = []
    for grp in ("IPF", "Control"):
        for i in range(len(groups[grp])):
            rest = groups[grp][:i] + groups[grp][i + 1 :]
            other = ctrl if grp == "IPF" else case
            r = welch(
                *(
                    (_vals(rest), _vals(other))
                    if grp == "IPF"
                    else (_vals(other), _vals(rest))
                )
            )
            if r is not None:
                loo.append(r.estimate)
    sources = {
        g: dict(
            sorted(
                {
                    s: sum(d.source == s for d in ds) for s in {d.source for d in ds}
                }.items()
            )
        )
        for g, ds in groups.items()
    }
    return {
        "primary": primary,
        "sensitivities": sens,
        "loo": {"n": len(loo), "min": min(loo), "max": max(loo)},
        "sources": sources,
        "multi_library_donors": {
            g: sum(len(d.libraries) > 1 for d in ds) for g, ds in groups.items()
        },
        "epi_min": {g: min(d.epi for d in ds) for g, ds in groups.items()},
    }


def verdict(r: Welch) -> str:
    """Protocol decision rule on the 95% CI (expected negative)."""
    if r.ci_high < 0:
        return "supports expected direction"
    if r.ci_low > 0:
        return "contradicts expected direction"
    return "inconclusive"


# --------------------------------------------------------------------------- outputs
def _r(x: float) -> float:
    return round(x, 6)


TEXT: Rec = {
    "id": "ipf",
    "title": "Adams IPF alveolar type 2 decline transported to the Habermann cohort",
    "short_title": "IPF AT2 epithelial fraction",
    "tissue": "Distal lung parenchyma",
    "cell_type": "Alveolar type 2 cells",
    "endpoint": "Donor percentage of AT2 cells among author-labelled epithelial cells",
    "question": (
        "Is the AT2 share of sampled epithelium lower in IPF than control donors "
        "in an independent single-cell cohort?"
    ),
    "source": "Adams et al. 2020, Science Advances, Fig. 2B and Data S7/S12",
    "source_url": "https://doi.org/10.1126/sciadv.aba1983",
    "target": "Habermann et al. 2020, GSE135893 author cell annotations",
    "target_url": "https://doi.org/10.1126/sciadv.aba1972",
    "design": "Retrospective donor-level compositional case-control comparison",
    "contrast": "IPF minus control",
    "unit": "percentage points",
    "expected": "negative",
    "method": "Welch two-sided t test on donor percentages, 95% CI, zeros retained",
}
LIMITATIONS = [
    "Retrospective protocol fixed after viewing aggregate counts; "
    "not blinded or registered.",
    "Source centres differ by group (NTI only IPF, DNA only controls); "
    "smoking not adjustable.",
    "Compositional data affected by dissociation bias and annotation differences.",
    "Small donor groups; intervals approximate; disjoint donors plausible "
    "but not certified.",
]


def study(res: Rec, protocol_sha: str, input_sha: str) -> Rec:
    """Build the study-contract JSON record (exact key set)."""
    p: Welch = res["primary"]  # type: ignore[assignment]
    interp = (
        f"Mean AT2 share {p.mean_case:.1f}% IPF vs {p.mean_control:.1f}% control; "
        f"{verdict(p)}. Descriptive, not causal; source used nonzero donors and a "
        "ratio, denominators differ."
    )
    sens = []
    for s in res["sensitivities"]:  # type: ignore[union-attr]
        r: Welch | None = s["result"]
        if r is None:
            continue
        sens.append(
            {
                "label": s["label"],
                "estimate": _r(r.estimate),
                "ci_low": _r(r.ci_low),
                "ci_high": _r(r.ci_high),
                "n_case": r.n_case,
                "n_control": r.n_control,
            }
        )
    loo: dict[str, float] = res["loo"]  # type: ignore[assignment]
    rec: Rec = {
        **TEXT,
        "n_case": p.n_case,
        "n_control": p.n_control,
        "paired": False,
        "estimate": _r(p.estimate),
        "ci_low": _r(p.ci_low),
        "ci_high": _r(p.ci_high),
        "p_value": float(f"{p.p_value:.6g}"),
        "interpretation": interp,
        "limitations": list(LIMITATIONS),
        "sensitivities": sens,
        "loo": {"n": int(loo["n"]), "min": _r(loo["min"]), "max": _r(loo["max"])},
        "protocol_sha256": protocol_sha,
        "input_sha256": input_sha,
        "detail_file": None,
    }
    validate(rec)
    return rec


KEYS = {
    "id", "title", "short_title", "tissue", "cell_type", "endpoint", "question",
    "source", "source_url", "target", "target_url", "design", "contrast", "unit",
    "expected", "n_case", "n_control", "paired", "estimate", "ci_low", "ci_high",
    "p_value", "method", "interpretation", "limitations", "sensitivities", "loo",
    "protocol_sha256", "input_sha256", "detail_file",
}  # fmt: skip


def validate(rec: Rec) -> None:
    """Check exact keys, text lengths and finite numbers."""
    _check(set(rec) == KEYS, "study keys mismatch")
    for k, v in rec.items():
        if isinstance(v, str):
            _check(0 < len(v) <= MAX_TEXT, f"text field {k} length")
        if isinstance(v, float):
            _check(math.isfinite(v), f"non-finite {k}")
    for u in ("source_url", "target_url"):
        _check(str(rec[u]).startswith("https://doi.org/"), "DOI URL required")
    lims = rec["limitations"]
    _check(isinstance(lims, list) and 3 <= len(lims) <= 4, "3-4 limitations")
    for s in lims:  # type: ignore[union-attr]
        _check(isinstance(s, str) and 0 < len(s) <= MAX_TEXT, "limitation text")


def aggregate_tsv(res: Rec) -> str:
    """Aggregate-only TSV: primary and sensitivities."""
    cols = [
        "analysis", "label", "estimable", "excluded_case", "excluded_control",
        "n_case", "n_control", "mean_case", "mean_control", "sd_case", "sd_control",
        "estimate", "ci_low", "ci_high", "df", "p_value",
    ]  # fmt: skip
    lines = ["\t".join(cols)]
    rows: list[Rec] = [
        {
            "key": "primary",
            "label": "AT2 / epithelial, zeros retained",
            "estimable": True,
            "excluded_case": 0,
            "excluded_control": 0,
            "result": res["primary"],
        }
    ]
    rows += list(res["sensitivities"])  # type: ignore[arg-type]
    for s in rows:
        r: Welch | None = s["result"]
        vals = [s["key"], s["label"], str(s["estimable"]).lower(),
                str(s["excluded_case"]), str(s["excluded_control"])]  # fmt: skip
        if r is None:
            vals += ["NA"] * 11
        else:
            vals += [str(r.n_case), str(r.n_control)] + [
                f"{x:.6g}"
                for x in (r.mean_case, r.mean_control, r.sd_case, r.sd_control,
                          r.estimate, r.ci_low, r.ci_high, r.df, r.p_value)
            ]  # fmt: skip
        lines.append("\t".join(vals))
    return "\n".join(lines) + "\n"


def _write_new(path: Path, data: str) -> None:
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        fh.write(data)


def run(metadata: Path, protocol: Path, output: Path) -> Rec:
    """Verify inputs, analyse, and write outputs into a NEW directory."""
    psha = sha256(protocol)
    _check(psha == PROTOCOL_SHA256, "protocol SHA256 mismatch")
    raw = metadata.read_bytes()
    isha = hashlib.sha256(raw).hexdigest()
    _check(isha == INPUT_SHA256, "metadata SHA256 mismatch")
    _check(not output.exists(), f"refusing to overwrite {output}")
    donors, n_cells = load(raw)
    res = analyse(select(donors))
    rec = study(res, psha, isha)
    output.mkdir(mode=0o700, parents=False)
    os.chmod(output, 0o700)
    _write_new(output / "study.json", json.dumps(rec, indent=2) + "\n")
    _write_new(output / "aggregate.tsv", aggregate_tsv(res))
    p: Welch = res["primary"]  # type: ignore[assignment]
    manifest = {
        "protocol": {"path": protocol.name, "sha256": psha},
        "input": {
            "path": metadata.name,
            "sha256": isha,
            "cells": n_cells,
            "donors": len(donors),
        },  # fmt: skip
        "source_url": TEXT["source_url"],
        "target_url": TEXT["target_url"],
        "code": {"module": "replicell.ipf", "sha256": sha256(Path(__file__))},
        "runtime": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "t_distribution": "pure Python regularized incomplete beta",
        },  # fmt: skip
        "verdict": verdict(p),
        "welch_df": p.df,
        "sources_by_group": res["sources"],
        "multi_library_donors": res["multi_library_donors"],
        "min_epithelial_by_group": res["epi_min"],
        "non_estimable_sensitivities": [
            s["label"]
            for s in res["sensitivities"]
            if not s["estimable"]  # type: ignore[union-attr]
        ],
        "holm": "Not computed here: requires the other new primary p-value.",
        "overlap": (
            "No overlap evidence found; distinct origins do not certify "
            "disjoint donors."
        ),
        "outputs": ["study.json", "aggregate.tsv", "manifest.json"],
    }
    _write_new(output / "manifest.json", json.dumps(manifest, indent=2) + "\n")
    return rec


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entry point."""
    ap = argparse.ArgumentParser(prog="python -m replicell.ipf", description=__doc__)
    ap.add_argument("--metadata", type=Path, required=True)
    ap.add_argument("--protocol", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    try:
        rec = run(a.metadata, a.protocol, a.output)
    except (ProtocolError, OSError) as exc:
        LOGGER.error("%s", exc)
        return 2
    LOGGER.info("estimate %.4f [%.4f, %.4f] p=%.4g", rec["estimate"], rec["ci_low"],
                rec["ci_high"], rec["p_value"])  # fmt: skip
    return 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
