"""Rates and readings for signatures that replicate only in part (see PROTOCOL.md)."""

import importlib.util
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
GROUPS = ("heart", "healthy", "lupus")
SIZES = (6, 10, 20)
SHAPES = ("varied", "half-strong", "quarter-strong", "some-opposite")
MARGIN = 0.05


def judge(scenarios: dict, checks: dict) -> dict:
    """Compare the rates without net replication with their limits."""
    no_net = {}
    for check, (keys, nominal) in checks.items():
        problems, serious = [], []
        for g in GROUPS:
            for name in scenarios[g]:
                if not name.startswith("mixed"):
                    continue
                for key in keys:
                    value, low, _ = scenarios[g][name][key]
                    if low > nominal:
                        problems.append(f"{g} {name} {key}: {value}")
                        if value > 1.5 * nominal:
                            serious.append(problems[-1])
        no_net[check] = {
            "ok": not serious and len(problems) <= 2,
            "problems": problems,
            "serious": serious,
        }
    return no_net


def main() -> None:
    """Read DATA/{group}.tsv and apply the readings fixed in the protocol."""
    spec = importlib.util.spec_from_file_location(
        "random_summary", HERE.parent / "random-sets/summarize.py"
    )
    shared = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(shared)

    def rate(hits: pd.Series) -> list[float]:
        return shared.wilson(int(hits.sum()), len(hits))

    scenarios: dict[str, dict] = {}
    for group in GROUPS:
        table = pd.read_csv(Path(sys.argv[1]) / f"{group}.tsv", sep="\t")
        scenarios[group] = {}
        for name, d in table.groupby("scenario", sort=False):
            row = {
                "repeats": len(d),
                "applied": round(d["applied"].mean(), 4),
                "mean_estimate": round(d["estimate"].mean(), 4),
                "supported": rate(d["low"] > 0),
                "opposite": rate(d["high"] < 0),
            }
            if d["random_high"].notna().all():
                row["random_high"] = rate(d["random_high"] <= 0.05)
                row["random_low"] = rate(d["random_low"] <= 0.05)
            scenarios[group][name] = row

    if "--balanced" in sys.argv:
        limits = {"verdict": (("supported", "opposite"), 0.025)}
        result = {"no_net": judge(scenarios, limits), "scenarios": scenarios}
        (HERE / "results-2.json").write_text(json.dumps(result, indent=1) + "\n")
        return

    difference = {}
    for shape in SHAPES:
        gaps = {
            g: sum(
                scenarios[g][f"{shape}-{n}"]["supported"][0]
                - scenarios[g][f"uniform-{n}"]["supported"][0]
                for n in SIZES
            )
            / len(SIZES)
            for g in GROUPS
        }
        mean = sum(gaps.values()) / len(gaps)
        reading = "similar"
        if mean < -MARGIN:
            reading = "found less often"
        elif mean > MARGIN:
            reading = "found more often"
        difference[shape] = {
            "average": round(mean, 4),
            **{g: round(v, 4) for g, v in gaps.items()},
            "reading": reading,
        }

    checks = {"verdict": (("supported", "opposite"), 0.025)}
    checks["random_genes"] = (("random_high", "random_low"), 0.05)
    result = {
        "difference": difference,
        "no_net": judge(scenarios, checks),
        "scenarios": scenarios,
    }
    (HERE / "results.json").write_text(json.dumps(result, indent=1) + "\n")


if __name__ == "__main__":
    main()
