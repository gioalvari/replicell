"""Rates and decisions of the second confirmation (see PROTOCOL-2.md)."""

import json
import sys
from pathlib import Path

import pandas as pd
from summarize import wilson

DIRECTIONS = ("new_high", "new_low")
CHECKED_PAIRS = ("paired-null-50-50", "paired-null-50-70", "paired-null-varied-50-50")


def level(rate: list[float]) -> str:
    """Apply the reading rules of the protocol."""
    if rate[1] <= 0.05:
        return "ok"
    return "serious" if rate[0] > 0.075 else "problem"


def main() -> None:
    """Write every rate and the three decisions."""
    data = pd.read_csv(sys.argv[1], sep="\t")
    result = {}
    for name, rows in data.groupby("scenario", sort=False):
        ok = rows[rows.status == "ok"]
        out = {
            "repeats": len(rows),
            "analysed": len(ok),
            "estimate_old": round(float(ok.estimate.mean()), 4),
            "estimate_new": round(float(ok.estimate_new.mean()), 4),
        }
        for column in ("p_old", "p_new", "old_high", "old_low", *DIRECTIONS):
            key = column.replace("p_", "verdict_")
            out[key] = wilson(int((ok[column] <= 0.05).sum()), len(ok))
        result[str(name)] = out

    def levels(names: list[str], columns: tuple[str, ...]) -> dict[str, str]:
        return {f"{n} {c}": level(result[n][c]) for n in names for c in columns}

    def loss(name: str, old: str, new: str) -> float:
        return round(result[name][old][0] - result[name][new][0], 4)

    def adopted(rates: dict[str, str], most: int, lost: float = 0) -> bool:
        found = list(rates.values())
        few = "serious" not in found and found.count("problem") <= most
        return few and lost <= 0.03

    people = levels([n for n in result if n.startswith("null")], DIRECTIONS)
    paired = [n for n in result if n.startswith("paired-null")]
    verdict = levels(paired, ("verdict_new",))
    pairs = levels(list(CHECKED_PAIRS), DIRECTIONS)
    loss_a = loss("effect-all", "old_high", "new_high")
    loss_b = loss("paired-effect-varied-50-50", "verdict_old", "verdict_new")
    summary = {
        "A": {"adopted": adopted(people, 2, loss_a), "loss": loss_a, "rates": people},
        "B": {
            "adopted": adopted(verdict, len(verdict), loss_b),
            "loss": loss_b,
            "rates": verdict,
        },
        "C": {"adopted": adopted(pairs, 1), "rates": pairs},
        "scenarios": result,
    }
    text = json.dumps(summary, indent=1)
    Path(sys.argv[2]).write_text(text + "\n")


if __name__ == "__main__":
    main()
