"""Rates, seed sensitivity and graduation check for real pairs (see PROTOCOL.md)."""

import json
import math
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent


def wilson(hits: int, n: int) -> list[float]:
    """Return the rate and its 95% Wilson interval."""
    z, p = 1.959963984540054, hits / n
    mid = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return [round(v, 4) for v in (p, mid - half, mid + half)]


def main() -> None:
    """Read OUT_DIR/{replicates,seed_sensitivity,unflipped}.tsv into results.json."""
    out = Path(sys.argv[1])
    rep = pd.read_csv(out / "replicates.tsv", sep="\t")
    seed_df = pd.read_csv(out / "seed_sensitivity.tsv", sep="\t")
    unflipped = pd.read_csv(out / "unflipped.tsv", sep="\t").iloc[0].to_dict()

    scenarios: dict[str, dict] = {}
    problems, serious = [], []
    for name, d in rep.groupby("scenario", sort=False):
        n = len(d)
        row: dict = {"repeats": n}
        for tag in ("eq", "raw"):
            hi = wilson(int((d[f"{tag}_low"] > 0).sum()), n)
            lo = wilson(int((d[f"{tag}_high"] < 0).sum()), n)
            tot = wilson(int(((d[f"{tag}_low"] > 0) | (d[f"{tag}_high"] < 0)).sum()), n)
            row[tag] = {
                "mean_estimate": round(float(d[f"{tag}_est"].mean()), 4),
                "higher": hi,
                "lower": lo,
                "total": tot,
            }
            if tag == "eq" and name.startswith("null"):
                for side, vals in (("higher", hi), ("lower", lo)):
                    if vals[1] > 0.025:
                        problems.append(f"{name} {side}: {vals[0]}")
                        if vals[0] > 0.0375:
                            serious.append(f"{name} {side}: {vals[0]}")
        scenarios[name] = row

    seed_summary: dict[str, dict] = {}
    seed_ok = True
    for name, d in seed_df.groupby("scenario", sort=False):
        med_ratio = round(float(d["ratio"].median()), 4)
        p95_ratio = round(float(d["ratio"].quantile(0.95)), 4)
        flip_rate = round(float(d["flips"].mean()), 4)
        seed_summary[name] = {
            "studies": len(d),
            "median_sd_over_se": med_ratio,
            "p95_sd_over_se": p95_ratio,
            "verdict_flip_rate": flip_rate,
        }
        if "50-200" in name and (med_ratio >= 0.15 or flip_rate >= 0.05):
            seed_ok = False

    false_alarms_ok = not serious and len(problems) <= 1
    graduated = false_alarms_ok and seed_ok
    result = {
        "graduated": graduated,
        "rules": {
            "false_alarms_ok": false_alarms_ok,
            "seed_sensitivity_ok": seed_ok,
            "problems": problems,
            "serious": serious,
        },
        "unflipped_day7_minus_day0": {
            k: (int(v) if k == "n_pairs" else round(float(v), 4))
            for k, v in unflipped.items()
        },
        "seed_sensitivity": seed_summary,
        "scenarios": scenarios,
    }
    (HERE / "results.json").write_text(json.dumps(result, indent=1) + "\n")
    print("graduated:", graduated, "rules:", result["rules"])
    print("seed_sensitivity:", json.dumps(seed_summary, indent=1))


if __name__ == "__main__":
    main()
