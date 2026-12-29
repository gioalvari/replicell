"""Test the published and the comparison gene lists in the MSSM cohort.

python run.py DATA --lock      audit only; used once, before any comparison
python run.py DATA             run every analysis and write results.json
"""

import argparse
import dataclasses
import io
import json
from pathlib import Path

import pandas as pd

from replicell import Study

HERE = Path(__file__).resolve().parent
TYPES = ("Exc", "Inh", "Astro", "Oligo", "OPC", "Micro")
LISTS = ("mathys", "comparison")
KEEP = (
    "n_case", "n_control", "n_up", "n_down", "estimate", "se", "ci_low", "ci_high",
    "df", "p_value", "verdict", "diagnostics", "protocol_sha256",
)  # fmt: skip


def tsv(frame: pd.DataFrame) -> str:
    """Return a table as text."""
    text = io.StringIO()
    frame.to_csv(text, sep="\t", index=False)
    return text.getvalue()


def study(data: Path, cell_type: str, name: str) -> tuple[Study, float]:
    """Build one analysis and the change expected from the gene list."""
    donors = pd.read_csv(data / "mssm" / "donors.tsv", sep="\t")
    genes = pd.read_csv(HERE / f"{name}.tsv", sep="\t")
    genes = genes[genes["cell_type"] == cell_type]
    counts = pd.read_csv(data / "mssm" / f"{cell_type}.tsv", sep="\t")
    # The app accepts 4 million counts: protein-coding genes plus every listed gene.
    background = pd.read_csv(HERE / "protein_coding.tsv", sep="\t")["gene"]
    listed = pd.concat(pd.read_csv(HERE / f"{n}.tsv", sep="\t")["gene"] for n in LISTS)
    counts = counts[counts["gene"].isin(set(background) | set(listed))]
    side = genes.groupby("direction")["log2_change"].mean()
    text = {
        "counts": tsv(counts),
        "donors": tsv(donors[["donor", "group", "age", "male", "european"]]),
        "signature": tsv(genes[["gene", "direction"]]),
    }
    nuclei = donors[["donor", cell_type]].rename(columns={cell_type: "cells"})
    built = Study(
        title=f"Alzheimer {cell_type}: {name}",
        cell_type=cell_type,
        expected="positive",
        _counts=text["counts"],
        _donors=text["donors"],
        _signature=text["signature"],
    )
    # Nuclei per donor feed the balance check; only the AnnData reader sets them.
    built = dataclasses.replace(built, _cells=tsv(nuclei))
    return built, float(side["up"] - side["down"])


def reading(fit: dict, expected: float) -> str:
    """Apply the reading rules of the protocol."""
    small = fit["ci_high"] < expected / 2
    if fit["verdict"] == "supported":
        return "supported, much smaller" if small else "supported"
    if fit["verdict"] == "opposite":
        return "not replicated (opposite)"
    return "not replicated" if small else "inconclusive"


def main() -> None:
    """Audit or run the twelve analyses."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("--rscript", default=None)
    parser.add_argument("--lock", action="store_true")
    args = parser.parse_args()
    locks_file = HERE / "locks.json"
    locks = {} if args.lock else json.loads(locks_file.read_text())
    results: dict[str, dict] = {}
    for name in LISTS:
        results[name] = {}
        for cell_type in TYPES:
            built, expected = study(args.data, cell_type, name)
            if args.lock:
                audit = built.audit()
                keys = ("protocol_sha256", "n_case", "n_control", "n_up", "n_down")
                lock = {k: audit[k] for k in keys} | {"expected": round(expected, 4)}
                locks.setdefault(name, {})[cell_type] = lock
                print(name, cell_type, lock, audit.get("warnings"), flush=True)
                continue
            fit = built.run(
                protocol_sha256=locks[name][cell_type]["protocol_sha256"],
                confirmed=True,
                rscript=args.rscript,
            ).to_dict()
            results[name][cell_type] = {
                "reading": reading(fit, expected),
                "expected": round(expected, 4),
                **{k: fit[k] for k in KEEP},
            }
            print(
                f"{name} {cell_type}: {fit['estimate']:.3f} ({fit['ci_low']:.3f} to "
                f"{fit['ci_high']:.3f}), expected {expected:.2f}: "
                f"{results[name][cell_type]['reading']}",
                flush=True,
            )
    if args.lock:
        locks_file.write_text(json.dumps(locks, indent=1) + "\n")
    else:
        (HERE / "results.json").write_text(json.dumps(results, indent=1) + "\n")


if __name__ == "__main__":
    main()
