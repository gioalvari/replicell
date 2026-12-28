"""Rates and decision of the verdict confirmation (see PROTOCOL.md)."""

import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "random-sets"))
from summarize import wilson  # noqa: E402

VERSIONS = ("old", "new")
MAIN = [f"effect-{e}-{n}" for e in ("0.5", "1") for n in (4, 6, 10, 20)]


def level(rate: list[float], nominal: float) -> str:
    """Apply the reading rules of the protocol."""
    if rate[1] <= nominal:
        return "ok"
    return "serious" if rate[0] > 1.5 * nominal else "problem"


def analyse(path: str) -> dict:
    """Return every rate and the decision for one simulation file."""
    data = pd.read_csv(path, sep="\t")
    result: dict[str, dict] = {}
    for name, rows in data.groupby("scenario", sort=False):
        ok = rows[rows.status == "ok"]
        out: dict = {"repeats": len(rows), "analysed": len(ok)}
        for v in VERSIONS:
            hits = {
                "higher": ok[f"{v}_low"] > 0,
                "lower": ok[f"{v}_high"] < 0,
                "random_higher": ok[f"{v}_random_high"] <= 0.05,
                "random_lower": ok[f"{v}_random_low"] <= 0.05,
            }
            out[v] = {k: wilson(int(x.sum()), len(ok)) for k, x in hits.items()}
            out[v]["mean_estimate"] = round(float(ok[f"{v}_estimate"].mean()), 4)
        result[str(name)] = out

    nulls = [n for n in result if n.startswith("null")]

    def levels(prefix: str, nominal: float) -> dict[str, str]:
        return {
            f"{n} {d}": level(result[n]["new"][prefix + d], nominal)
            for n in nulls
            for d in ("higher", "lower")
        }

    def gain(key: str) -> float:
        diff = [result[n]["new"][key][0] - result[n]["old"][key][0] for n in MAIN]
        return round(sum(diff) / len(diff), 4)

    def fine(rates: dict[str, str]) -> bool:
        found = list(rates.values())
        return "serious" not in found and found.count("problem") <= 3

    verdict, random = levels("", 0.025), levels("random_", 0.05)
    rules = {
        "verdict_false_alarms": fine(verdict),
        "verdict_gain": gain("higher") >= 0.03,
        "random_false_alarms": fine(random),
        "random_loss": gain("random_higher") >= -0.03,
    }
    return {
        "adopted": all(rules.values()),
        "rules": rules,
        "gain": {"verdict": gain("higher"), "random": gain("random_higher")},
        "not_ok": {
            "verdict": {k: v for k, v in verdict.items() if v != "ok"},
            "random": {k: v for k, v in random.items() if v != "ok"},
        },
        "scenarios": result,
    }


def main() -> None:
    """Write every rate and the decision."""
    summary = analyse(sys.argv[1])
    Path(sys.argv[2]).write_text(json.dumps(summary, indent=1) + "\n")


if __name__ == "__main__":
    main()
