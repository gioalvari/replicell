"""Parse and validate the private robustness sidecar of a workbench fit.

See ``docs/robustness-contract.md``. The sidecar is a strict tab-separated
file written by ``stats/workbench.R``; the validated object contains only
aggregate diagnostics (no donor identifiers or donor-level estimates).
"""

from __future__ import annotations

import math
import re
from typing import Any

HEADER = ("kind", "index", "status", "a", "b", "c", "d", "e")
VERSION = 1
LOO_BUDGET = 60_000_000
MAX_BYTES = 16_384
EFFECTS = (0.2, 0.5, 0.8)
TARGET_POWER = 0.8
ALPHA = 0.05

_INT_RE = re.compile(r"^[0-9]{1,9}$")
_NUM_RE = re.compile(r"^[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?$")
_ERROR = "statistical engine produced invalid robustness diagnostics"
_TOP_KEYS = {"version", "variants", "loo", "planning"}
_VARIANT_KEYS = {"kind", "index", "status", "estimate", "ci_low", "ci_high"}
_LOO_KEYS = {"status", "total", "valid", "flips", "min", "max"}
_PLAN_KEYS = {"mde80", "power_small", "power_medium", "power_large"}
_LOO_STATUS = ("complete", "partial", "unavailable", "budget")


def _is_int(value: object) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _is_num(value: object) -> bool:
    return (
        isinstance(value, int | float)
        and not isinstance(value, bool)
        and math.isfinite(value)
    )


def _num(cell: str) -> float | None:
    if cell == "NA":
        return None
    if not _NUM_RE.fullmatch(cell):
        raise ValueError(_ERROR)
    value = float(cell)
    if not math.isfinite(value):
        raise ValueError(_ERROR)
    return value


def _int(cell: str) -> int:
    if not _INT_RE.fullmatch(cell):
        raise ValueError(_ERROR)
    return int(cell)


def _audit_shape(audit: object) -> tuple[int, int, int] | None:
    """Return ``(k, n, genes)`` from the audit, or ``None`` if malformed."""
    if not isinstance(audit, dict):
        return None
    covs = audit.get("covariates")
    n_case, n_control = audit.get("n_case"), audit.get("n_control")
    genes = audit.get("n_genes")
    if not isinstance(covs, list) or not all(_is_int(v) for v in (n_case, n_control)):
        return None
    if not _is_int(genes) or genes < 1 or n_case < 1 or n_control < 1:
        return None
    return len(covs), n_case + n_control, genes


def _sign(value: float) -> int:
    return (value > 0) - (value < 0)


def _valid_variants(variants: object, k: int) -> bool:
    if not isinstance(variants, list):
        return False
    expected = [] if k == 0 else [("unadjusted", 0)]
    if k >= 2:
        expected += [("omit", i) for i in range(1, k + 1)]
    if len(variants) != len(expected):
        return False
    for row, (kind, index) in zip(variants, expected, strict=True):
        if not isinstance(row, dict) or set(row) != _VARIANT_KEYS:
            return False
        if row["kind"] != kind or not _is_int(row["index"]) or row["index"] != index:
            return False
        nums = (row["estimate"], row["ci_low"], row["ci_high"])
        if row["status"] == "ok":
            if not all(_is_num(v) for v in nums):
                return False
            if not nums[1] < nums[0] < nums[2]:
                return False
        elif row["status"] == "unavailable":
            if any(v is not None for v in nums):
                return False
        else:
            return False
    return True


def _valid_loo(loo: object, n: int, genes: int, estimate: float) -> bool:
    if not isinstance(loo, dict) or set(loo) != _LOO_KEYS:
        return False
    status, total, valid, flips = (
        loo["status"],
        loo["total"],
        loo["valid"],
        loo["flips"],
    )
    lo, hi = loo["min"], loo["max"]
    if status not in _LOO_STATUS or not all(_is_int(v) for v in (total, valid, flips)):
        return False
    if total != n or not 0 <= flips <= valid <= total:
        return False
    over = genes * n * n > LOO_BUDGET
    if (status == "budget") != over:
        return False
    if status == "budget":
        return valid == 0 and flips == 0 and lo is None and hi is None
    if valid == 0:
        return status == "unavailable" and flips == 0 and lo is None and hi is None
    want = "complete" if valid == total else "partial"
    if status != want or not (_is_num(lo) and _is_num(hi)) or lo > hi:
        return False
    sign = _sign(estimate)
    if sign == 0:
        return flips == 0
    # Opposite-sign extremum must exist iff any flip; all flips => both opposite.
    near, far = (lo, hi) if sign > 0 else (hi, lo)
    if (flips > 0) != (_sign(near) == -sign):
        return False
    return (flips == valid) == (_sign(far) == -sign)


def _valid_planning(plan: object) -> bool:
    if not isinstance(plan, dict) or set(plan) != _PLAN_KEYS:
        return False
    if not all(_is_num(v) for v in plan.values()):
        return False
    powers = (plan["power_small"], plan["power_medium"], plan["power_large"])
    if not all(ALPHA <= p <= 1.0 for p in powers):
        return False
    if not powers[0] <= powers[1] <= powers[2]:
        return False
    mde = plan["mde80"]
    if mde <= 0:
        return False
    for d, power in zip(EFFECTS, powers, strict=True):
        if power < TARGET_POWER and not mde > d:
            return False
        if power > TARGET_POWER and not mde < d:
            return False
    return True


def valid_robustness(value: object, audit: object, estimate: object) -> bool:
    """Check a robustness object against the contract and its run.

    Parameters
    ----------
    value : object
        Candidate ``robustness`` object (e.g. decoded JSON).
    audit : object
        Run audit with ``covariates``, ``n_case``, ``n_control``, ``n_genes``.
    estimate : object
        Primary point estimate of the same run.

    Returns
    -------
    bool
        ``True`` only for an exact, internally consistent object.
    """
    shape = _audit_shape(audit)
    if shape is None or not _is_num(estimate):
        return False
    if not isinstance(value, dict) or set(value) != _TOP_KEYS:
        return False
    if not _is_int(value["version"]) or value["version"] != VERSION:
        return False
    k, n, genes = shape
    return (
        _valid_variants(value["variants"], k)
        and _valid_loo(value["loo"], n, genes, float(estimate))
        and _valid_planning(value["planning"])
    )


def parse_robustness(text: str, audit: object, estimate: object) -> dict[str, Any]:
    """Parse the sidecar TSV into the exact robustness object.

    Parameters
    ----------
    text : str
        Content of ``ROBUSTNESS_TSV``.
    audit : object
        Run audit (see :func:`valid_robustness`).
    estimate : object
        Primary point estimate.

    Returns
    -------
    dict
        Validated robustness object.

    Raises
    ------
    ValueError
        On any contract violation (input-independent message).
    """
    if not isinstance(text, str) or len(text.encode("utf-8")) > MAX_BYTES:
        raise ValueError(_ERROR)
    lines = text.replace("\r\n", "\n").split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if len(lines) < 3 or tuple(lines[0].split("\t")) != HEADER:
        raise ValueError(_ERROR)
    rows = [ln.split("\t") for ln in lines[1:]]
    if any(len(r) != len(HEADER) for r in rows):
        raise ValueError(_ERROR)
    *var_rows, loo_row, plan_row = rows
    variants: list[dict[str, Any]] = []
    for kind, index, status, a, b, c, d, e in var_rows:
        if kind not in ("unadjusted", "omit") or d != "NA" or e != "NA":
            raise ValueError(_ERROR)
        variants.append(
            {
                "kind": kind,
                "index": _int(index),
                "status": status,
                "estimate": _num(a),
                "ci_low": _num(b),
                "ci_high": _num(c),
            }
        )
    kind, index, status, a, b, c, d, e = loo_row
    if kind != "loo" or index != "0":
        raise ValueError(_ERROR)
    loo = {
        "status": status,
        "total": _int(a),
        "valid": _int(b),
        "flips": _int(c),
        "min": _num(d),
        "max": _num(e),
    }
    kind, index, status, a, b, c, d, e = plan_row
    if kind != "planning" or index != "0" or status != "ok" or e != "NA":
        raise ValueError(_ERROR)
    planning = {
        "mde80": _num(a),
        "power_small": _num(b),
        "power_medium": _num(c),
        "power_large": _num(d),
    }
    value = {"version": VERSION, "variants": variants, "loo": loo, "planning": planning}
    if not valid_robustness(value, audit, estimate):
        raise ValueError(_ERROR)
    return value
