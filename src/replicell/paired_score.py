"""Paired (within-donor) signature-score analysis for Replicell v0.6.

A paired study is an ordinary :class:`replicell.sdk.Study` built by the H5AD
adapter in which every pseudobulk sample is one donor-condition. Sample IDs
must be ``pNNNN_case`` / ``pNNNN_control`` with ``NNNN`` covering exactly
``1..n`` (6 <= n <= 100), the donors table must carry the matching group and
no covariates. Column order is never trusted: pairs are aligned from the
validated counts header, which is also the order used by ``Prepared.write``.

The R engine (``stats/paired_score.R``) computes one joint TMM over all 2n
samples, case-minus-control score differences per pair, a one-sample t test,
an exact sign test and a leave-one-pair-out range with renormalisation. Only
aggregates are returned; raw IDs never leave this module.
"""

from __future__ import annotations

import copy
import hashlib
import json
import math
import os
import re
import subprocess
import tempfile
from pathlib import Path
from typing import TYPE_CHECKING, Any

from replicell.runtime import stats_dir
from replicell.workbench import engine, inputs
from replicell.workbench.diagnostics import parse_diagnostics

if TYPE_CHECKING:
    from replicell.sdk import Study

__all__ = ["PAIRED_METHOD_VERSION", "fit_pairs", "pair_audit"]

PAIRED_METHOD_VERSION = (
    "replicell-paired-0.8/equal-reads-1/score-tmm-joint-logcpm2/"
    "paired-t-sign-loo-1/diagnostics-2"
)
MIN_PAIRS = 6
MAX_PAIRS = 100
FIT_TIMEOUT_S = engine.FIT_TIMEOUT_S
_ID_RE = re.compile(r"^p([0-9]{4})_(case|control)$")
_FIT_ERROR = "paired engine failed to produce a valid fit"

COLUMNS = (
    "estimate",
    "se",
    "df",
    "ci_low",
    "ci_high",
    "p_value",
    "sign_p_value",
    "loo_min",
    "loo_max",
    "loo_flips",
    "r_version",
    "edger_version",
)
RESULT_KEYS = (
    "estimate",
    "se",
    "ci_low",
    "ci_high",
    "df",
    "p_value",
    "sign_p_value",
    "loo_min",
    "loo_max",
    "loo_flips",
    "n_pairs",
    "verdict",
    "r_version",
    "edger_version",
)

WARN_PAIRED = (
    "Paired design: each pair must be two samples (case and control condition) "
    "of the same person; pairs must come from distinct people."
)
WARN_PAIRED_BATCH = (
    "Condition must not coincide with processing batch or time; this is not "
    "checked and would be confounded with the within-donor difference."
)
WARN_PAIRED_SMALL = "Few pairs (<10): the sign test has little power."
_DROP = (
    inputs.WARN_INDEPENDENCE,
    "Small sample:",
    "Few residual degrees of freedom",
)


def _script() -> Path:
    return stats_dir() / "paired_score.R"


def _pairs(study: Study) -> list[str]:
    """Return private pair pseudonyms (``P###``) in counts-column order.

    Raises
    ------
    ValueError
        Input-independent message on any malformed paired design.
    """
    _genes, cdonors, _mat = inputs._parse_counts(study._counts)
    ddonors, groups, covs, _x = inputs._parse_donors(study._donors)
    if covs:
        raise ValueError("paired: covariates are not allowed")
    if len(ddonors) != len(cdonors) or set(ddonors) != set(cdonors):
        raise ValueError("paired: donors and counts must list the same samples")
    group_of = dict(zip(ddonors, groups, strict=True))
    arms: dict[int, set[str]] = {}
    for sid in cdonors:
        m = _ID_RE.fullmatch(sid)
        if m is None:
            raise ValueError("paired: sample IDs must be pNNNN_case or pNNNN_control")
        idx, arm = int(m.group(1)), m.group(2)
        if group_of[sid] != arm:
            raise ValueError("paired: group does not match the sample ID")
        arms.setdefault(idx, set()).add(arm)
    n = len(arms)
    if not MIN_PAIRS <= n <= MAX_PAIRS:
        raise ValueError(f"paired: need {MIN_PAIRS}-{MAX_PAIRS} complete pairs")
    if set(arms) != set(range(1, n + 1)):
        raise ValueError("paired: pair numbers must be exactly 1..n")
    if len(cdonors) != 2 * n or any(a != {"case", "control"} for a in arms.values()):
        raise ValueError("paired: every pair needs exactly one case and one control")
    out = []
    for sid in cdonors:
        m = _ID_RE.fullmatch(sid)
        assert m is not None  # noqa: S101 - checked above
        out.append(f"P{int(m.group(1)):03d}")
    return out


def _paired_digest(original: str, n_pairs: int) -> str:
    body = {
        "method_version": PAIRED_METHOD_VERSION,
        "original_protocol_sha256": original,
        "n_pairs": n_pairs,
    }
    canon = json.dumps(body, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(canon.encode("ascii")).hexdigest()


def _audit(study: Study) -> tuple[Any, list[str], dict[str, Any]]:
    pairs = _pairs(study)
    prepared = study._prepare()
    audit = copy.deepcopy(dict(prepared.audit))
    n = len(pairs) // 2
    if audit.get("n_case") != n or audit.get("n_control") != n:
        raise ValueError("paired: unbalanced arms")
    if audit.get("covariates"):
        raise ValueError("paired: covariates are not allowed")
    warnings = [
        w
        for w in audit.get("warnings", [])
        if not any(str(w).startswith(p) for p in _DROP)
    ]
    extra = [WARN_PAIRED, WARN_PAIRED_BATCH]
    if n < 10:
        extra.append(WARN_PAIRED_SMALL)
    audit["warnings"] = extra + warnings
    audit["n_pairs"] = n
    audit["df"] = n - 1
    audit["method_version"] = PAIRED_METHOD_VERSION
    audit["protocol_sha256"] = _paired_digest(str(audit["protocol_sha256"]), n)
    return prepared, pairs, audit


def pair_audit(study: Study) -> dict[str, Any]:
    """Validate a paired study and return its audit record.

    Parameters
    ----------
    study : Study
        Paired study with ``pNNNN_case`` / ``pNNNN_control`` samples.

    Returns
    -------
    dict
        ``Study.audit`` fields plus ``n_pairs`` and ``method_version``; ``df``
        is ``n_pairs - 1``; ``protocol_sha256`` is the paired digest (binds the
        original digest); independence warnings replaced by paired ones.
    """
    return _audit(study)[2]


def _parse(text: str, n_pairs: int, expected: str) -> dict[str, Any]:
    lines = [ln for ln in text.replace("\r\n", "\n").split("\n") if ln != ""]
    if len(lines) != 2 or tuple(lines[0].split("\t")) != COLUMNS:
        raise RuntimeError(_FIT_ERROR)
    cells = lines[1].split("\t")
    if len(cells) != len(COLUMNS):
        raise RuntimeError(_FIT_ERROR)
    row = dict(zip(COLUMNS, cells, strict=True))
    out: dict[str, Any] = {}
    for key in COLUMNS[:10]:
        try:
            value = float(row[key])
        except ValueError:
            raise RuntimeError(_FIT_ERROR) from None
        if not math.isfinite(value):
            raise RuntimeError(_FIT_ERROR)
        out[key] = value
    for key in ("df", "loo_flips"):
        if out[key] != round(out[key]):
            raise RuntimeError(_FIT_ERROR)
        out[key] = int(out[key])
    for key in COLUMNS[10:]:
        if not engine._VERSION_RE.fullmatch(row[key].strip()):
            raise RuntimeError(_FIT_ERROR)
        out[key] = row[key].strip()
    ok = (
        out["df"] == n_pairs - 1
        and out["se"] > 0
        and out["ci_low"] < out["estimate"] < out["ci_high"]
        and 0.0 <= out["p_value"] <= 1.0
        and 0.0 <= out["sign_p_value"] <= 1.0
        and out["loo_min"] <= out["loo_max"]
        and 0 <= out["loo_flips"] <= n_pairs
    )
    if not ok:
        raise RuntimeError(_FIT_ERROR)
    out["n_pairs"] = n_pairs
    out["verdict"] = engine._verdict(out["ci_low"], out["ci_high"], expected)
    return {k: out[k] for k in RESULT_KEYS}


def fit_pairs(study: Study, *, rscript: Path) -> dict[str, Any]:
    """Fit the paired within-donor contrast and return aggregates only.

    Parameters
    ----------
    study : Study
        Paired study (see module docstring).
    rscript : Path
        Explicit ``Rscript`` executable.

    Returns
    -------
    dict
        Keys ``estimate, se, ci_low, ci_high, df, p_value, sign_p_value,
        loo_min, loo_max, loo_flips, n_pairs, verdict, r_version,
        edger_version, diagnostics``.

    Raises
    ------
    ValueError
        Invalid paired design.
    RuntimeError
        Engine unavailable, timed out, degenerate or invalid fit.
    """
    prepared, pairs, audit = _audit(study)
    exe = engine._executable(rscript)
    script = _script()
    if exe is None or not script.is_file():
        raise RuntimeError("paired engine is unavailable")
    with tempfile.TemporaryDirectory(prefix="replicell-paired-") as tmp:
        root = Path(tmp)
        os.chmod(root, 0o700)
        indir = root / "input"
        indir.mkdir(mode=0o700)
        pairs_tsv = root / "pairs.tsv"
        output = root / "paired.tsv"
        diag = root / "diagnostics.tsv"
        try:
            prepared.write(indir)
            dons = [f"D{i + 1:03d}" for i in range(len(pairs))]  # Prepared.write
            rows = [
                "donor\tpair",
                *(f"{d}\t{p}" for d, p in zip(dons, pairs, strict=True)),
            ]
            fd = os.open(pairs_tsv, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
            with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
                fh.write("\n".join(rows) + "\n")
            proc = subprocess.run(  # noqa: S603 - fixed argv, explicit executable
                [
                    str(exe),
                    "--vanilla",
                    str(script),
                    str(indir),
                    str(pairs_tsv),
                    str(output),
                    str(diag),
                ],
                env=engine._env(),
                cwd=root,
                stdin=subprocess.DEVNULL,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                timeout=FIT_TIMEOUT_S,
                check=False,
            )
        except subprocess.TimeoutExpired:
            raise RuntimeError("paired engine timed out") from None
        except (OSError, subprocess.SubprocessError, ValueError):
            raise RuntimeError(_FIT_ERROR) from None
        if proc.returncode != 0:
            raise RuntimeError(_FIT_ERROR)
        text = engine._read(output)
        diag_text = engine._read(diag)
    out = _parse(text, audit["n_pairs"], str(audit["expected"]))
    try:
        out["diagnostics"] = parse_diagnostics(
            diag_text, audit["expected"], cells=prepared.has_cells
        )
    except ValueError:
        raise RuntimeError(_FIT_ERROR) from None
    return out
