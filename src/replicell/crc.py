"""Colorectal cancer paired composition study (frozen crc-v1 protocol).

Reads only the public Lee et al. cell annotation tables (SMC GSE132465 and
KUL3 GSE144735), forms per-sample percentages of CD19+CD20+ B cells among
immune cells, and compares tumour with matched normal mucosa within patient.
Only aggregate results are written; no cell or patient identifiers.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import gzip
import hashlib
import io
import json
import os
import platform
import re
import statistics
import sys
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from replicell.paired import leave_one_pair_out, paired_summary, sign_test
from replicell.studies import validate_study

Rec = dict[str, object]

EXPECTED_SHA256 = {
    "protocol": "b270a0906ba2b4db3651ce01d0840dddc85dd189783302ab6fb4a993bfa9013c",
    "smc": "4bf2ebdadc88da53b0c46e654a6576e841925addc25c981d7cdbc0d988b4677c",
    "kul": "4eb9da239bef95b9003c0f6d0eeb41c6598ecc794cd25f57ad06d9bad81e881b",
}
HEADER = ["Index", "Patient", "Class", "Sample", "Cell_type", "Cell_subtype"]
MAJOR = frozenset(
    {
        "B cells",
        "Epithelial cells",
        "Mast cells",
        "Myeloids",
        "Stromal cells",
        "T cells",
    }
)
IMMUNE = frozenset({"T cells", "B cells", "Myeloids", "Mast cells"})
TARGET = ("B cells", "CD19+CD20+ B")
UNKNOWN = "Unknown"
SUFFIX = {"T": "Tumor", "N": "Normal", "B": "Border"}
SITE_CLASSES = {
    "smc": frozenset({"Tumor", "Normal"}),
    "kul": frozenset({"Tumor", "Normal", "Border"}),
}
EXPECTED_SHAPE = {"smc": (63689, 23, 10), "kul": (27414, 6, 6)}
EXPECTED_PAIRS = 16
MIN_IMMUNE_SENS = 100
INDEX_RE = re.compile(
    r"^(?P<sample>(?P<patient>[A-Z]+[0-9]+)-(?P<sfx>[TNB]))_[ACGT]{16}$"
)
INPUT_SHA_RECIPE = (
    "sha256 of ASCII '<smc sha256 hex>\\n<kul sha256 hex>' (no trailing newline)"
)

SENS_LABELS = (
    ("smc", "SMC cohort alone"),
    ("kul", "KUL3 cohort alone"),
    ("min100", "Both sites, >=100 immune cells per tissue"),
    ("core_border", "Both sites, KUL3 tumour as core plus border"),
    ("no_unknown", "Both sites, Unknown subtypes removed from denominator"),
)

TEXT: Rec = {
    "id": "crc",
    "title": (
        "Pelka colorectal cancer B-cell depletion tested in paired Lee SMC and "
        "KUL3 tumour and normal mucosa"
    ),
    "short_title": "Colorectal cancer",
    "tissue": "Colorectal tumour and matched normal mucosa",
    "cell_type": "CD19+CD20+ B cells (non-plasma annotation proxy)",
    "endpoint": "Percentage of CD19+CD20+ B cells among all annotated immune cells",
    "question": (
        "Is the share of non-plasma B cells among immune cells lower in colorectal "
        "tumour than in matched normal mucosa, as Pelka et al. reported?"
    ),
    "source": (
        "Pelka et al. 2021 Cell, Fig 2A/S2B and Table S2C (cB1-cB3 lower in "
        "tumours); cluster labels, not gene expression, define the proxy"
    ),
    "source_url": "https://doi.org/10.1016/j.cell.2021.08.003",
    "target": "Lee et al. 2020 Nat Genet, SMC (10) and KUL3 (6) patient pairs",
    "target_url": "https://doi.org/10.1038/s41588-020-0636-z",
    "design": (
        "Retrospective within-patient paired comparison of public cell "
        "annotations, 16 patient pairs (10 SMC, 6 KUL3)"
    ),
    "contrast": "Tumour minus matched normal mucosa",
    "unit": "Percentage points",
    "expected": "negative",
    "method": (
        "Mean of per-patient differences in percentage, equal patient weights, "
        "two-sided paired t with 95% CI (df 15)"
    ),
    "limitations": [
        "Annotation proxy: CD19+CD20+ B label is not one-to-one with Pelka cB1-cB3.",
        "Only 16 pairs from two sites sharing one pipeline; limited precision.",
        "Tissue sampling, dissociation and MMR mix may differ from the source.",
        "Compositional share, not absolute B-cell density or causal effect.",
    ],
    "detail_file": None,
}


class CrcError(ValueError):
    """Raised when inputs fail validation; messages carry no identifiers."""


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise CrcError(msg)


def sha256_file(path: Path) -> str:
    """Return the SHA-256 hex digest of a file."""
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def combined_input_sha(smc: str, kul: str) -> str:
    """Digest of the two source digests joined by a newline (smc first)."""
    return hashlib.sha256(f"{smc}\n{kul}".encode("ascii")).hexdigest()


@dataclass
class Tissue:
    """Aggregate counts for one patient and tissue class."""

    immune: int = 0
    immune_known: int = 0
    target: int = 0


@dataclass
class Site:
    """Validated counts of one site; keys are kept in memory only."""

    name: str
    rows: int = 0
    counts: dict[tuple[str, str], Tissue] = field(default_factory=dict)

    def classes(self, patient: str) -> set[str]:
        """Return tissue classes present for a patient."""
        return {c for p, c in self.counts if p == patient}

    def patients(self) -> list[str]:
        """Return sorted patient keys."""
        return sorted({p for p, _ in self.counts})


def load_site(path: Path, name: str) -> Site:
    """Parse and validate one annotation table.

    Parameters
    ----------
    path : Path
        Gzipped tab-separated annotation file.
    name : str
        ``"smc"`` or ``"kul"``.

    Returns
    -------
    Site
        Per patient and class immune, known-immune and target counts.
    """
    allowed = SITE_CLASSES[name]
    site = Site(name)
    seen: set[str] = set()
    sample_key: dict[str, tuple[str, str]] = {}
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        _check(next(reader, None) == HEADER, f"{name}: header mismatch")
        for row in reader:
            _check(len(row) == len(HEADER), f"{name}: row width")
            idx, patient, cls, sample, ctype, sub = row
            _check(all(x.strip() for x in row), f"{name}: empty field")
            m = INDEX_RE.match(idx)
            if m is None:
                raise CrcError(f"{name}: malformed index")
            _check(idx not in seen, f"{name}: duplicate index")
            seen.add(idx)
            _check(m["sample"] == sample and m["patient"] == patient, f"{name}: keys")
            _check(SUFFIX[m["sfx"]] == cls and cls in allowed, f"{name}: class")
            _check(
                sample_key.setdefault(sample, (patient, cls)) == (patient, cls),
                f"{name}: sample maps to several patients or classes",
            )
            _check(ctype in MAJOR, f"{name}: unknown major cell type")
            t = site.counts.setdefault((patient, cls), Tissue())
            if ctype in IMMUNE:
                t.immune += 1
                t.immune_known += sub != UNKNOWN
                t.target += (ctype, sub) == TARGET
            site.rows += 1
    return site


def check_shape(site: Site, expected: tuple[int, int, int]) -> None:
    """Stop unless rows, patients and complete pairs match the protocol."""
    rows, n_pat, n_pairs = expected
    pats = site.patients()
    pairs = [p for p in pats if {"Tumor", "Normal"} <= site.classes(p)]
    _check(site.rows == rows, f"{site.name}: row count {site.rows} != {rows}")
    _check(len(pats) == n_pat, f"{site.name}: patient count")
    _check(len(pairs) == n_pairs, f"{site.name}: complete pair count")
    if site.name == "kul":
        _check(
            all(site.classes(p) == SITE_CLASSES["kul"] for p in pats),
            "kul: each patient needs tumour, border and normal",
        )


Pick = Callable[[Tissue], tuple[int, int]]


def _pct(num: int, den: int) -> float:
    return 100.0 * num / den


def pairs(
    sites: Sequence[Site],
    pick: Pick = lambda t: (t.target, t.immune),
    core_border: bool = False,
    min_immune: int = 1,
) -> list[tuple[float, float]]:
    """Return (tumour %, normal %) per complete patient pair.

    Pairs whose denominator is below ``min_immune`` in either tissue are dropped.
    """
    out = []
    for site in sites:
        for p in site.patients():
            cls = site.classes(p)
            if not {"Tumor", "Normal"} <= cls:
                continue
            tum = [site.counts[(p, "Tumor")]]
            if core_border and site.name == "kul":
                tum.append(site.counts[(p, "Border")])
            tn, td = (sum(pick(t)[i] for t in tum) for i in (0, 1))
            nn, nd = pick(site.counts[(p, "Normal")])
            if min(td, nd) < min_immune:
                continue
            out.append((_pct(tn, td), _pct(nn, nd)))
    return out


def summarise(pr: list[tuple[float, float]]) -> Rec:
    """Aggregate paired statistics for one analysis."""
    d = [t - n for t, n in pr]
    s = paired_summary(d)
    return {
        **s,
        "mean_tumor": statistics.fmean(t for t, _ in pr),
        "mean_normal": statistics.fmean(n for _, n in pr),
        "median_difference": statistics.median(d),
        "n_negative": sum(x < 0 for x in d),
        "n_positive": sum(x > 0 for x in d),
        "n_zero": sum(x == 0 for x in d),
        "sign_test_p": sign_test(d),
        "loo": leave_one_pair_out(d),
    }


def analyse(smc: Site, kul: Site) -> tuple[Rec, list[tuple[str, str, Rec]]]:
    """Run the primary analysis and the five sensitivity analyses."""
    both = [smc, kul]
    prim_pairs = pairs(both)
    _check(len(prim_pairs) == EXPECTED_PAIRS, "primary pair count is not 10+6")
    primary = summarise(prim_pairs)
    variants = {
        "smc": pairs([smc]),
        "kul": pairs([kul]),
        "min100": pairs(both, min_immune=MIN_IMMUNE_SENS),
        "core_border": pairs(both, core_border=True),
        "no_unknown": pairs(both, pick=lambda t: (t.target, t.immune_known)),
    }
    sens = [(k, label, summarise(variants[k])) for k, label in SENS_LABELS]
    return primary, sens


def interpretation(est: Rec) -> str:
    """Direction statement from the nominal 95% CI."""
    lo, hi = float(est["ci_low"]), float(est["ci_high"])  # type: ignore[arg-type]
    if hi < 0:
        verdict = "Negative interval supports the predicted lower tumour share"
    elif lo > 0:
        verdict = "Positive interval opposes the predicted direction"
    else:
        verdict = "Interval includes zero; direction inconclusive"
    return f"{verdict} (nominal 95% CI). Associational, not causal."


def to_study(
    primary: Rec, sens: list[tuple[str, str, Rec]], psha: str, isha: str
) -> Rec:
    """Build the study-contract record and validate it."""
    n = int(primary["n"])  # type: ignore[call-overload]
    rec: Rec = {
        **{k: v for k, v in TEXT.items() if k not in ("limitations",)},
        "n_case": n,
        "n_control": n,
        "paired": True,
        "estimate": primary["estimate"],
        "ci_low": primary["ci_low"],
        "ci_high": primary["ci_high"],
        "p_value": primary["p_value"],
        "interpretation": interpretation(primary),
        "limitations": list(TEXT["limitations"]),  # type: ignore[call-overload]
        "sensitivities": [
            {
                "label": label,
                "estimate": s["estimate"],
                "ci_low": s["ci_low"],
                "ci_high": s["ci_high"],
                "n_case": s["n"],
                "n_control": s["n"],
            }
            for _, label, s in sens
        ],
        "loo": dict(primary["loo"]),  # type: ignore[call-overload]
        "protocol_sha256": psha,
        "input_sha256": isha,
    }
    validate_study(rec)
    _check(rec["loo"]["n"] == EXPECTED_PAIRS, "loo n")  # type: ignore[index]
    return rec


AGG_COLUMNS = (
    "analysis",
    "label",
    "n_pairs",
    "mean_tumor",
    "mean_normal",
    "estimate",
    "se",
    "df",
    "ci_low",
    "ci_high",
    "p_value",
    "median_difference",
    "n_negative",
    "n_positive",
    "n_zero",
    "sign_test_p",
    "loo_min",
    "loo_max",
)


def aggregate_tsv(primary: Rec, sens: list[tuple[str, str, Rec]]) -> str:
    """Aggregate table, one row per analysis."""
    buf = io.StringIO()
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow(AGG_COLUMNS)
    for key, label, s in [("primary", "Primary, both sites", primary), *sens]:
        loo = s["loo"]
        w.writerow(
            [
                key,
                label,
                s["n"],
                *(
                    repr(s[c]) if isinstance(s[c], float) else s[c]
                    for c in AGG_COLUMNS[3:16]
                ),
                repr(loo["min"]),
                repr(loo["max"]),
            ]
        )  # type: ignore[index]
    return buf.getvalue()


def _write(path: Path, text: str) -> str:
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
        handle.write(text)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def run(smc_path: Path, kul_path: Path, protocol: Path, output: Path) -> Rec:
    """Validate inputs, analyse and write study.json, aggregate.tsv, manifest."""
    _check(not output.exists(), "output exists; refusing to overwrite")
    repo = Path(__file__).resolve().parents[2]
    _check(not output.resolve().is_relative_to(repo), "output must be outside repo")
    digests = {
        "protocol": sha256_file(protocol),
        "smc": sha256_file(smc_path),
        "kul": sha256_file(kul_path),
    }
    for k, v in digests.items():
        _check(v == EXPECTED_SHA256[k], f"{k}: SHA-256 differs from frozen value")
    smc, kul = load_site(smc_path, "smc"), load_site(kul_path, "kul")
    check_shape(smc, EXPECTED_SHAPE["smc"])
    check_shape(kul, EXPECTED_SHAPE["kul"])
    primary, sens = analyse(smc, kul)
    isha = combined_input_sha(digests["smc"], digests["kul"])
    study = to_study(primary, sens, digests["protocol"], isha)
    texts = {
        "study.json": json.dumps(study, indent=2, allow_nan=False) + "\n",
        "aggregate.tsv": aggregate_tsv(primary, sens),
    }
    ids = set(smc.patients()) | set(kul.patients())
    for text in texts.values():
        _check(not any(i in text for i in ids), "identifier in output")
    output.mkdir(mode=0o700, parents=False)
    os.chmod(output, 0o700)
    out_hashes = {name: _write(output / name, text) for name, text in texts.items()}
    here = Path(__file__).resolve().parent
    manifest = {
        "study": "crc-v1",
        "created_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "input_sha256": {
            "protocol": digests["protocol"],
            "GSE132465_annotation": digests["smc"],
            "GSE144735_annotation": digests["kul"],
        },
        "combined_input_sha256": isha,
        "combined_input_recipe": INPUT_SHA_RECIPE,
        "code_sha256": {
            f"src/replicell/{n}": sha256_file(here / n)
            for n in ("crc.py", "paired.py", "ipf.py", "studies.py")
        },
        "runtime": {
            "python": sys.version.split()[0],
            "implementation": platform.python_implementation(),
            "platform": platform.platform(),
        },
        "output_sha256": out_hashes,
    }
    _write(output / "manifest.json", json.dumps(manifest, indent=2) + "\n")
    return study


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entry point."""
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("smc", "kul", "protocol", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    a = parser.parse_args(argv)
    try:
        run(a.smc, a.kul, a.protocol, a.output)
    except (CrcError, OSError, ValueError, KeyError) as exc:
        parser.exit(2, f"crc: {type(exc).__name__}: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
