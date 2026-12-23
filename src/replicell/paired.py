"""Small-sample paired inference primitives (case minus comparator per patient).

Pure standard library; t distribution functions come from :mod:`replicell.ipf`.
"""

from __future__ import annotations

import math
from collections.abc import Sequence

from replicell.ipf import t_ppf, t_sf2

ALPHA = 0.05


def _clean(differences: Sequence[float]) -> list[float]:
    if isinstance(differences, (str, bytes)) or not isinstance(differences, Sequence):
        raise TypeError("differences must be a sequence of numbers")
    out = []
    for v in differences:
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            raise TypeError(f"non-numeric difference {v!r}")
        if not math.isfinite(v):
            raise ValueError("differences must be finite")
        out.append(float(v))
    if len(out) < 2:
        raise ValueError("at least two paired differences required")
    return out


def paired_summary(differences: Sequence[float]) -> dict[str, float | int]:
    """One-sample t summary of paired differences.

    Parameters
    ----------
    differences : Sequence[float]
        One case-minus-comparator difference per patient.

    Returns
    -------
    dict
        ``n, estimate, se, df, ci_low, ci_high, p_value`` (two-sided, 95% CI).
    """
    d = _clean(differences)
    n = len(d)
    mean = math.fsum(d) / n
    var = math.fsum((x - mean) ** 2 for x in d) / (n - 1)
    se = math.sqrt(var / n)
    if not se > 0 or not math.isfinite(se):
        raise ValueError("degenerate variance: all differences equal")
    df = n - 1
    half = t_ppf(1 - ALPHA / 2, df) * se
    return {
        "n": n,
        "estimate": mean,
        "se": se,
        "df": df,
        "ci_low": mean - half,
        "ci_high": mean + half,
        "p_value": min(1.0, t_sf2(mean / se, df)),
    }


def sign_test(differences: Sequence[float]) -> float:
    """Exact two-sided binomial sign test (p = 0.5), excluding exact zeros.

    Returns 1.0 when all differences are zero. Matches R ``binom.test``.
    """
    d = _clean(differences)
    pos = sum(x > 0 for x in d)
    n = pos + sum(x < 0 for x in d)
    if n == 0:
        return 1.0
    k = min(pos, n - pos)
    tail = math.fsum(math.comb(n, i) for i in range(k + 1)) / 2.0**n
    return min(1.0, 2.0 * tail)


def leave_one_pair_out(differences: Sequence[float]) -> dict[str, float | int]:
    """Range of the mean difference after dropping each pair in turn.

    Returns
    -------
    dict
        ``n`` (number of refits, equal to the pairs), ``min`` and ``max``.
    """
    d = _clean(differences)
    total, n = math.fsum(d), len(d)
    means = [(total - x) / (n - 1) for x in d]
    return {"n": n, "min": min(means), "max": max(means)}
