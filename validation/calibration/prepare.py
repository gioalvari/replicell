"""Aggregate the heart data by donor for simulate.R (see PROTOCOL.md)."""

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[2]
SEED = 20261224
DRAWS = 10
CELLS = (50, 200)
MIN_CELLS = 250


def main() -> None:
    """Write donor sums, donor table and sums of random cell subsets."""
    spec = importlib.util.spec_from_file_location(
        "heart", ROOT / "examples/heart-dcm/run.py"
    )
    heart = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(heart)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument(
        "--h5ad",
        type=Path,
        default=Path.home() / ".cache/replicell" / f"{heart.VERSION}.h5ad",
    )
    parser.add_argument("--cells", type=int, nargs="+", default=CELLS)
    parser.add_argument("--min-cells", type=int, default=MIN_CELLS)
    parser.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    heart.download(args.h5ad)
    heart.check_file(args.h5ad)
    data = heart.load(args.h5ad)
    data = data[~data.obs["development_stage"].isin(heart.CHILD).to_numpy()].copy()
    codes, donors = pd.factorize(data.obs["donor_id"], sort=True)
    counts = sparse.csr_matrix(data.X)
    n_cells = np.bincount(codes)

    def write(name: str, rows: np.ndarray, who: np.ndarray, columns: list[str]) -> None:
        pick = sparse.csr_matrix(
            (np.ones(len(rows)), (who, rows)), shape=(len(columns), data.n_obs)
        )
        total = np.asarray((pick @ counts).todense()).T.astype(np.int64)
        frame = pd.DataFrame(total, index=data.var_names, columns=columns)
        frame.to_csv(args.out / name, sep="\t", index_label="gene")

    names = [f"S{i + 1:02d}" for i in range(len(donors))]
    write("counts.tsv", np.arange(data.n_obs), codes, names)
    first = data.obs.groupby("donor_id", observed=True).first().loc[donors]
    pd.DataFrame(
        {
            "donor": names,
            "case": (first["disease"] == heart.DCM).astype(int).to_numpy(),
            "age": first["age"].to_numpy(),
            "male": first["male"].to_numpy(),
            "cells": n_cells,
        }
    ).to_csv(args.out / "donors.tsv", sep="\t", index=False)
    rng = np.random.default_rng(args.seed)
    big = np.flatnonzero(n_cells >= args.min_cells)
    for size in args.cells:
        rows, who, columns = [], [], []
        for d in big:
            cells = np.flatnonzero(codes == d)
            for k in range(DRAWS):
                rows.append(rng.choice(cells, size, replace=False))
                who.append(np.full(size, len(columns)))
                columns.append(f"{names[d]}.{k + 1}")
        write(f"cells{size}.tsv", np.concatenate(rows), np.concatenate(who), columns)
    want = json.loads((ROOT / "examples/heart-dcm/results.json").read_text())["primary"]
    (args.out / "expected.tsv").write_text(
        f"estimate\tse\n{want['estimate']!r}\t{want['se']!r}\n"
    )
    print(len(donors), "donors,", len(big), "with enough cells")


if __name__ == "__main__":
    main()
