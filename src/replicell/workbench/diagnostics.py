"""Parse and validate the diagnostics of a fit.

See ``docs/diagnostics-contract.md``. The private sidecar written by
``stats/R/workbench_diagnostics.R`` holds ``section.key<TAB>value`` lines;
anything unexpected raises an input-independent ``ValueError``.
"""

from __future__ import annotations

import math
import re
from typing import Any

__all__ = ["VERSION", "flat_fields", "parse_diagnostics", "valid_diagnostics"]

VERSION = 2
# 1: random sets compared before removing their shared shift (v0.7 saved runs).
READABLE = (1, VERSION)
ALPHA = 0.05
RATIO_FLAG = 1.5
_ERROR = "statistical engine produced invalid diagnostics"
_SPEC = ("status", "n_sets", "ge", "le", "mean", "low", "high", "pos", "neg")
_BAL = ("case", "control", "low", "status", "estimate", "ci_low", "ci_high")
_SPEC_NUM = ("p_value", "null_mean", "null_low", "null_high", "null_supported_rate")
_SPEC_KEYS = {"status", "call", "n_sets", *_SPEC_NUM}
_BAL_KEYS = {"case_median", "control_median", "ratio", "low_donors", "flag", "adjusted"}
_NUM_RE = re.compile(r"^-?[0-9]+(?:\.[0-9]+)?(?:e[-+]?[0-9]+)?$")


def _num(v: object) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def _int(v: object) -> bool:
    return isinstance(v, int) and not isinstance(v, bool)


def _flag(ratio: float, low: int | None) -> bool:
    return ratio >= RATIO_FLAG or ratio <= 1 / RATIO_FLAG or bool(low)


def _valid_specificity(s: Any) -> bool:  # noqa: ANN401
    if not isinstance(s, dict) or set(s) != _SPEC_KEYS:
        return False
    if not _int(s["n_sets"]) or s["n_sets"] < 1:
        return False
    if s["status"] == "unavailable":
        return s["call"] == "unavailable" and all(s[k] is None for k in _SPEC_NUM)
    return (
        s["status"] == "ok"
        and all(_num(s[k]) for k in _SPEC_NUM)
        and 0 < s["p_value"] <= 1
        and 0 <= s["null_supported_rate"] <= 1
        and s["null_low"] <= s["null_high"]
        and s["call"] == ("specific" if s["p_value"] <= ALPHA else "not_specific")
    )


def _valid_balance(b: Any, *, cells: bool) -> bool:  # noqa: ANN401
    if not isinstance(b, dict) or set(b) != _BAL_KEYS:
        return False
    nums = (b["case_median"], b["control_median"], b["ratio"])
    if not all(_num(v) and v > 0 for v in nums):
        return False
    if not math.isclose(nums[2], nums[0] / nums[1], rel_tol=1e-9):
        return False
    low = b["low_donors"]
    if (not _int(low) or low < 0) if cells else low is not None:
        return False
    if b["flag"] is not _flag(b["ratio"], low):
        return False
    a = b["adjusted"]
    if not isinstance(a, dict) or set(a) != {
        "status",
        "estimate",
        "ci_low",
        "ci_high",
    }:
        return False
    vals = (a["ci_low"], a["estimate"], a["ci_high"])
    if a["status"] == "ok":
        return all(_num(v) for v in vals) and vals[0] < vals[1] < vals[2]
    return a["status"] in ("unavailable", "not_applicable") and vals == (None,) * 3


def valid_diagnostics(value: object) -> bool:
    """Check a diagnostics object against the contract.

    Parameters
    ----------
    value : object
        Candidate object, e.g. decoded JSON.

    Returns
    -------
    bool
    """
    if not isinstance(value, dict) or set(value) != {
        "version",
        "specificity",
        "balance",
    }:
        return False
    bal = value["balance"]
    return (
        _int(value["version"])
        and value["version"] in READABLE
        and _valid_specificity(value["specificity"])
        and isinstance(bal, dict)
        and set(bal) == {"depth", "cells"}
        and _valid_balance(bal["depth"], cells=False)
        and (bal["cells"] is None or _valid_balance(bal["cells"], cells=True))
    )


def _value(raw: str) -> float | None:
    if raw == "NA":
        return None
    if not _NUM_RE.fullmatch(raw) or not math.isfinite(float(raw)):
        raise ValueError(_ERROR)
    return float(raw)


def _balance(raw: dict[str, str], *, cells: bool) -> dict[str, Any]:
    v = {k: _value(raw[k]) for k in _BAL if k != "status"}
    if not v["case"] or not v["control"] or v["low"] is None:
        raise ValueError(_ERROR)
    ratio = v["case"] / v["control"]
    low = int(v["low"]) if cells else None
    return {
        "case_median": v["case"],
        "control_median": v["control"],
        "ratio": ratio,
        "low_donors": low,
        "flag": _flag(ratio, low),
        "adjusted": {
            "status": raw["status"],
            **{k: v[k] for k in ("estimate", "ci_low", "ci_high")},
        },
    }


def parse_diagnostics(text: str, expected: object, *, cells: bool) -> dict[str, Any]:
    """Build the diagnostics object from the private engine sidecar.

    Parameters
    ----------
    text : str
        Sidecar content.
    expected : object
        ``positive`` or ``negative``; picks the tail that is reported.
    cells : bool
        Whether cell counts were given to the engine.

    Returns
    -------
    dict
        Validated diagnostics object.

    Raises
    ------
    ValueError
        On any departure from the contract.
    """
    raw: dict[str, dict[str, str]] = {}
    for line in text.splitlines():
        key, sep, val = line.partition("\t")
        section, dot, name = key.partition(".")
        if not sep or not dot or name in raw.setdefault(section, {}):
            raise ValueError(_ERROR)
        raw[section][name] = val
    want = {"specificity": _SPEC, "depth": _BAL, **({"cells": _BAL} if cells else {})}
    if (
        expected not in ("positive", "negative")
        or set(raw) != set(want)
        or any(set(raw[k]) != set(names) for k, names in want.items())
    ):
        raise ValueError(_ERROR)
    sp = raw["specificity"]
    v = {k: _value(sp[k]) for k in _SPEC if k != "status"}
    if not v["n_sets"]:
        raise ValueError(_ERROR)
    n = int(v["n_sets"])
    spec: dict[str, Any] = {
        "status": sp["status"],
        "call": "unavailable",
        "n_sets": n,
        **dict.fromkeys(_SPEC_NUM),
    }
    if sp["status"] == "ok":
        tail, sup = ("ge", "pos") if expected == "positive" else ("le", "neg")
        beyond, supported = v[tail], v[sup]
        if beyond is None or supported is None:
            raise ValueError(_ERROR)
        p = (1 + beyond) / (1 + n)
        spec |= {
            "call": "specific" if p <= ALPHA else "not_specific",
            "p_value": p,
            "null_mean": v["mean"],
            "null_low": v["low"],
            "null_high": v["high"],
            "null_supported_rate": supported / n,
        }
    value = {
        "version": VERSION,
        "specificity": spec,
        "balance": {
            "depth": _balance(raw["depth"], cells=False),
            "cells": _balance(raw["cells"], cells=True) if cells else None,
        },
    }
    if not valid_diagnostics(value):
        raise ValueError(_ERROR)
    return value


def flat_fields(value: dict[str, Any] | None) -> dict[str, Any]:
    """Return the diagnostics columns used in CSV exports (blank if absent)."""
    if value is None:
        return dict.fromkeys(CSV_FIELDS)
    spec, bal = value["specificity"], value["balance"]
    return {
        "random_set_call": spec["call"],
        "random_set_p": spec["p_value"],
        "depth_ratio": bal["depth"]["ratio"],
        "cells_ratio": None if bal["cells"] is None else bal["cells"]["ratio"],
    }


CSV_FIELDS = ("random_set_call", "random_set_p", "depth_ratio", "cells_ratio")
