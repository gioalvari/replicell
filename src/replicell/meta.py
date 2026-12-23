"""Deterministic random-effects meta-analysis of per-study effect estimates.

Method: inverse-variance random effects with Paule-Mandel tau², modified
Knapp-Hartung standard error, t(k-1) confidence interval, t(k-2) prediction
interval (k >= 5) and leave-one-out sensitivity (k >= 4).
"""

from __future__ import annotations

import math
import re

import numpy as np
from scipy import optimize, stats

MIN_K = 2
MAX_K = 30
_SLUG = re.compile(r"^[a-z0-9][a-z0-9_-]*$")
_MAX_DOUBLINGS = 400
_DOMINANCE = 0.5
_VAR_RATIO = 100.0


class MetaError(ValueError):
    """Raised for invalid input or a failed estimation (never silently skipped)."""


def _finite_float(value: object, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise MetaError(f"{name} must be a real number")
    out = float(value)
    if not math.isfinite(out):
        raise MetaError(f"{name} must be finite")
    return out


def _validate(studies: object) -> tuple[list[str], np.ndarray, np.ndarray]:
    if not isinstance(studies, list):
        raise MetaError("studies must be a list of dicts")
    if not MIN_K <= len(studies) <= MAX_K:
        raise MetaError(f"number of studies must be between {MIN_K} and {MAX_K}")
    labels: list[str] = []
    ys: list[float] = []
    ses: list[float] = []
    for i, s in enumerate(studies):
        if not isinstance(s, dict):
            raise MetaError(f"study {i} must be a dict")
        label = s.get("label")
        if not isinstance(label, str) or not _SLUG.match(label):
            raise MetaError(f"study {i} label must be a slug")
        if label in labels:
            raise MetaError(f"duplicate label {label!r}")
        if "estimate" not in s or "se" not in s:
            raise MetaError(f"study {label} needs estimate and se")
        y = _finite_float(s["estimate"], f"{label}.estimate")
        se = _finite_float(s["se"], f"{label}.se")
        if se <= 0:
            raise MetaError(f"{label}.se must be > 0")
        var = se * se
        if var == 0.0 or not math.isfinite(var):
            raise MetaError(f"{label}: numeric overflow")
        w = 1.0 / var
        if not math.isfinite(w) or not math.isfinite(w * y * y):
            raise MetaError(f"{label}: numeric overflow")
        labels.append(label)
        ys.append(y)
        ses.append(se)
    return labels, np.asarray(ys), np.asarray(ses)


def _q(y: np.ndarray, v: np.ndarray, tau2: float) -> tuple[float, float, np.ndarray]:
    """Return generalized Q, weighted mean and weights at a given tau²."""
    w = 1.0 / (v + tau2)
    mu = float(np.sum(w * y) / np.sum(w))
    q = float(np.sum(w * (y - mu) ** 2))
    if not (math.isfinite(q) and math.isfinite(mu)):
        raise MetaError("numeric overflow")
    return q, mu, w


def _paule_mandel(y: np.ndarray, v: np.ndarray) -> float:
    df = len(y) - 1
    q0, _, _ = _q(y, v, 0.0)
    if q0 <= df:
        return 0.0

    def f(t: float) -> float:
        return _q(y, v, t)[0] - df

    hi = max(float(np.var(y, ddof=1)), float(np.max(v)), 1e-12)
    for _ in range(_MAX_DOUBLINGS):
        if f(hi) < 0:
            break
        hi *= 2.0
        if not math.isfinite(hi):
            raise MetaError("Paule-Mandel: tau2 bracket overflow")
    else:
        raise MetaError("Paule-Mandel: could not bracket root")
    try:
        root, res = optimize.brentq(
            f, 0.0, hi, xtol=1e-14, rtol=1e-12, maxiter=500, full_output=True
        )
    except (RuntimeError, ValueError) as exc:
        raise MetaError(f"Paule-Mandel did not converge: {exc}") from exc
    if not res.converged:
        raise MetaError("Paule-Mandel did not converge")
    return float(root)


def _fit(y: np.ndarray, se: np.ndarray) -> dict[str, object]:
    k = len(y)
    df = k - 1
    v = se * se
    q0, _, _ = _q(y, v, 0.0)
    tau2 = _paule_mandel(y, v)
    q_t, mu, w = _q(y, v, tau2)
    qstar = max(1.0, q_t / df)
    se_mu = math.sqrt(qstar / float(np.sum(w)))
    tcrit = float(stats.t.ppf(0.975, df))
    i2 = 0.0 if q0 <= 0 else 100.0 * max(0.0, (q0 - df) / q0)
    pred_low = pred_high = None
    if k >= 5:
        half = float(stats.t.ppf(0.975, k - 2)) * math.sqrt(tau2 + se_mu**2)
        pred_low, pred_high = mu - half, mu + half
    return {
        "estimate": mu,
        "se": se_mu,
        "ci_low": mu - tcrit * se_mu,
        "ci_high": mu + tcrit * se_mu,
        "tau2": tau2,
        "q": q0,
        "i2_percent": i2,
        "pred_low": pred_low,
        "pred_high": pred_high,
        "weights": [float(x) for x in w / np.sum(w)],
    }


def _excludes_zero(lo: float, hi: float) -> bool:
    return lo > 0 or hi < 0


def synthesize(studies: list[dict[str, object]]) -> dict[str, object]:
    """Pool study estimates with a random-effects model.

    Parameters
    ----------
    studies : list of dict
        2..30 dicts with unique slug ``label``, finite ``estimate`` and
        ``se > 0``. Extra keys are ignored.

    Returns
    -------
    dict
        ``{"pooled": dict | None, "leave_one_out": list, "notes": list[str]}``.

    Raises
    ------
    MetaError
        On invalid input, overflow or non-convergence.
    """
    labels, y, se = _validate(studies)
    k = len(y)
    notes: list[str] = []
    if k == 2:
        notes.append("Only 2 studies: no pooled estimate computed.")
        return {"pooled": None, "leave_one_out": [], "notes": notes}
    pooled = _fit(y, se)
    if k < 5:
        notes.append(f"Small number of studies (k={k}): tau2 and CI are imprecise.")
        notes.append("Prediction interval not reported (requires k>=5).")
    weights = pooled["weights"]
    assert isinstance(weights, list)  # noqa: S101
    top = int(np.argmax(weights))
    if weights[top] > _DOMINANCE:
        notes.append(f"Study {labels[top]} carries >50% of the weight.")
    v = se * se
    if float(np.max(v) / np.min(v)) > _VAR_RATIO:
        notes.append("Within-study variance ratio exceeds 100.")
    loo: list[dict[str, object]] = []
    if k >= 4:
        mask = np.ones(k, dtype=bool)
        for i in range(k):
            mask[:] = True
            mask[i] = False
            r = _fit(y[mask], se[mask])
            loo.append(
                {
                    "omitted": labels[i],
                    "estimate": r["estimate"],
                    "ci_low": r["ci_low"],
                    "ci_high": r["ci_high"],
                    "tau2": r["tau2"],
                }
            )
        est = float(pooled["estimate"])  # type: ignore[arg-type]
        sign_flip = [
            str(r["omitted"])
            for r in loo
            if np.sign(float(r["estimate"])) != np.sign(est)  # type: ignore[arg-type]
        ]
        base_ex = _excludes_zero(pooled["ci_low"], pooled["ci_high"])  # type: ignore[arg-type]
        cross = [
            str(r["omitted"])
            for r in loo
            if _excludes_zero(r["ci_low"], r["ci_high"]) != base_ex  # type: ignore[arg-type]
        ]
        notes.append(
            "Leave-one-out: sign changes when omitting " + ", ".join(sign_flip) + "."
            if sign_flip
            else "Leave-one-out: no sign changes."
        )
        notes.append(
            "Leave-one-out: CI zero-crossing status changes when omitting "
            + ", ".join(cross)
            + "."
            if cross
            else "Leave-one-out: CI zero-crossing status stable."
        )
    return {"pooled": pooled, "leave_one_out": loo, "notes": notes}
