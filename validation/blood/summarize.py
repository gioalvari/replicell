"""Rates and outcome of the second-tissue check (see PROTOCOL.md)."""

import importlib.util
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main() -> None:
    """Apply the 0.9 reading rules to both groups of people."""
    spec = importlib.util.spec_from_file_location(
        "verdict_summary", HERE.parent / "verdict/summarize.py"
    )
    verdict = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(verdict)
    groups = {}
    for name in ("healthy", "lupus"):
        found = verdict.analyse(str(Path(sys.argv[1]) / f"{name}.tsv"))
        rules = {
            "verdict_false_alarms": found["rules"]["verdict_false_alarms"],
            "random_false_alarms": found["rules"]["random_false_alarms"],
            "finds_more_than_0.8": found["gain"]["verdict"] > 0,
        }
        groups[name] = {
            "confirmed": all(rules.values()),
            "rules": rules,
            **{k: found[k] for k in ("gain", "not_ok", "scenarios")},
        }
    summary = {"confirmed": all(g["confirmed"] for g in groups.values()), **groups}
    (HERE / "results.json").write_text(json.dumps(summary, indent=1) + "\n")


if __name__ == "__main__":
    main()
