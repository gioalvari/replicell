"""Turn the simulation output into rates and labels (see PROTOCOL.md)."""

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PEOPLE = ("replicell", "ordinary_t", "cell_test", "cell_mean", "fry")
GENES = ("replicell_random", "camera", "camera_estimated")
MARGIN = 0.03


def wilson(hit: pd.Series) -> list[float]:
    """Return the rate and its 95% Wilson interval."""
    z, n, p = 1.959963984540054, len(hit), float(hit.mean())
    mid = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return [round(v, 4) for v in (p, mid - half, mid + half)]


def judge(rate: list[float]) -> str:
    """Apply the reading rules of the protocol."""
    if rate[1] > 0.05:
        return "serious problem" if rate[0] > 0.075 else "problem"
    return "too cautious" if rate[2] < 0.05 else "as expected"


def label(row: dict, base: dict) -> str:
    """Compare one method with the Replicell reference."""
    found = row["average_found"] - base["average_found"]
    equal = row["average_found_equal"] - base["average_found_equal"]
    if "serious problem" in row["judgements"]:
        return "not usable as is"
    if "problem" in row["judgements"]:
        return "no label"
    if min(found, equal) >= MARGIN:
        return "better"
    return "equivalent" if max(abs(found), abs(equal)) <= MARGIN else "no label"


def main() -> None:
    """Read the replicate table and write results.json."""
    data = pd.read_csv(sys.argv[1], sep="\t")
    scenarios: dict[str, dict] = {}
    cutoff: dict[tuple[str, str], float] = {}
    for (name, method), rows in data.groupby(["scenario", "method"], sort=False):
        out = scenarios.setdefault(name, {})
        if name.startswith("null"):
            rate = wilson(rows.p <= 0.05)
            out[method] = {
                "false_alarms": rate,
                "higher": wilson((rows.p <= 0.05) & (rows.sign > 0)),
                "lower": wilson((rows.p <= 0.05) & (rows.sign < 0)),
                "judgement": judge(rate),
            }
            order = np.sort(rows.p.to_numpy())
            cutoff[name.removeprefix("null-"), method] = order[len(order) // 20 - 1]
        else:
            right, donors = rows.sign > 0, name.split("-")[-1]
            out[method] = {
                "found": wilson((rows.p <= 0.05) & right),
                "found_equal_false_alarms": wilson(
                    (rows.p <= cutoff[donors, method]) & right
                ),
            }
    methods: dict[str, dict] = {}
    for method in (*PEOPLE, *GENES):
        null = [v[method] for k, v in scenarios.items() if k.startswith("null")]
        real = [v[method] for k, v in scenarios.items() if k.startswith("effect")]
        methods[method] = {
            "judgements": [v["judgement"] for v in null],
            "average_found": round(float(np.mean([v["found"][0] for v in real])), 4),
            "average_found_equal": round(
                float(np.mean([v["found_equal_false_alarms"][0] for v in real])), 4
            ),
        }
    for group in (PEOPLE, GENES):
        for method in group[1:]:
            methods[method]["label"] = label(methods[method], methods[group[0]])
    genes = data.groupby("scenario", sort=False).genes.median().astype(int).to_dict()
    result = {
        "repeats": int(data.rep.nunique()),
        "median_signature_genes_kept_by_limma": genes,
        "methods": methods,
        "scenarios": scenarios,
    }
    path = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "results.json"
    path.write_text(json.dumps(result, indent=1) + "\n")
    for method, row in methods.items():
        print(method, row)


if __name__ == "__main__":
    main()
