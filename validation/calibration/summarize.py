"""Turn the simulation output into rates (see PROTOCOL.md)."""

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from replicell.meta import synthesize

HERE = Path(__file__).resolve().parent


def wilson(hits: int, n: int) -> list[float]:
    """Return the rate and its 95% Wilson interval."""
    z = 1.959963984540054
    p = hits / n
    mid = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return [round(v, 4) for v in (p, mid - half, mid + half)]


def judge(rate: list[float], expected: float) -> str:
    """Apply the reading rules of the protocol."""
    if rate[1] > expected:
        return "serious problem" if rate[0] > 1.5 * expected else "problem"
    return "too cautious" if rate[2] < expected else "as expected"


def pool(rows: pd.DataFrame) -> pd.DataFrame:
    """Pool the cohorts of every repeat with the shipped method."""
    out = []
    for _, group in rows.groupby("rep"):
        studies = [
            {"label": f"c{c}", "estimate": e, "se": s}
            for c, e, s in zip(group.cohort, group.estimate, group.se, strict=True)
        ]
        fit = synthesize(studies)["pooled"]
        out.append({k: fit[k] for k in ("estimate", "ci_low", "ci_high")})
    return pd.DataFrame(out)


def summarize(name: str, rows: pd.DataFrame) -> dict[str, object]:
    """Compute every measure for one scenario."""
    ok = rows[rows.status == "ok"]
    out: dict[str, object] = {
        "repeats": int(rows.rep.nunique()),
        "refused": round(1 - len(ok) / len(rows), 4),
    }
    pooled = name.startswith("cohorts")
    fits = pool(ok) if pooled else ok
    n = len(fits)
    up, down = fits.ci_low > 0, fits.ci_high < 0

    def rate(hit: pd.Series) -> list[float]:
        return wilson(int(hit.sum()), n)

    out |= {
        "analysed": n,
        "mean_estimate": round(float(fits.estimate.mean()), 4),
        "sd_estimate": round(float(fits.estimate.std()), 4),
        "supported": rate(up),
        "excludes_zero": rate(up | down),
    }
    if not pooled:
        special = fits.p_random <= 0.05
        out |= {
            "random_genes": rate(special),
            "supported_and_random_genes": rate(up & special),
            "random_genes_unavailable": int(fits.p_random.isna().sum()),
        }
    if name.startswith("effect"):
        centre = fits.estimate.mean()
        out["coverage"] = rate((fits.ci_low <= centre) & (fits.ci_high >= centre))
        return out
    out["judgement"] = {
        "supported": judge(out["supported"], 0.025),
        "excludes_zero": judge(out["excludes_zero"], 0.05),
    }
    if not pooled:
        out["judgement"]["random_genes"] = judge(out["random_genes"], 0.05)
    if fits.get("depth_low") is not None and np.isfinite(fits.depth_low).any():
        out["depth_adjusted_excludes_zero"] = rate(
            (fits.depth_low > 0) | (fits.depth_high < 0)
        )
    return out


def main() -> None:
    """Read the replicate table and write results.json."""
    data = pd.read_csv(sys.argv[1], sep="\t")
    result = {
        name: summarize(str(name), rows)
        for name, rows in data.groupby("scenario", sort=False)
    }
    text = json.dumps(result, indent=1)
    Path(sys.argv[2] if len(sys.argv) > 2 else HERE / "results.json").write_text(
        text + "\n"
    )
    for name, r in result.items():
        print(name, {k: v for k, v in r.items() if k not in ("repeats", "analysed")})


if __name__ == "__main__":
    main()
