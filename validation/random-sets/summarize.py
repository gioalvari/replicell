"""Rates of the old and new random-gene check (see PROTOCOL.md)."""

import json
import math
import sys
from pathlib import Path

import pandas as pd


def wilson(hits: int, n: int) -> list[float]:
    """Return the rate and its 95% Wilson interval."""
    z = 1.959963984540054
    p = hits / n
    mid = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return [round(v, 4) for v in (p, mid - half, mid + half)]


def main() -> None:
    """Write every rate and the adoption decision."""
    data = pd.read_csv(sys.argv[1], sep="\t")
    result = {}
    problems: dict[str, list[str]] = {"old": [], "new": []}
    serious: dict[str, list[str]] = {"old": [], "new": []}
    for name, rows in data.groupby("scenario", sort=False):
        ok = rows[rows.status == "ok"]
        out = {
            "repeats": len(rows),
            "analysed": len(ok),
            "null_mean": round(float(ok.null_mean.mean()), 4),
        }
        for column in ("old_high", "old_low", "new_high", "new_low"):
            rate = wilson(int((ok[column] <= 0.05).sum()), len(ok))
            out[column] = rate
            if str(name).startswith("null") and rate[1] > 0.05:
                problems[column[:3]].append(f"{name} {column[4:]}")
                if rate[0] > 0.075:
                    serious[column[:3]].append(f"{name} {column[4:]}")
        result[str(name)] = out
    balanced = result["effect-all"]
    loss = balanced["old_high"][0] - balanced["new_high"][0]
    summary = {
        "adopted": not serious["new"] and len(problems["new"]) <= 2 and loss <= 0.03,
        "detection_loss": round(loss, 4),
        "problems": problems,
        "serious_problems": serious,
        "scenarios": result,
    }
    text = json.dumps(summary, indent=1)
    Path(sys.argv[2]).write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
