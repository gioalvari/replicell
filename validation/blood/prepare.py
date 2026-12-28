"""Aggregate blood monocytes by donor for the calibration (see PROTOCOL.md)."""

import argparse
import urllib.request
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem
from scipy import sparse

URL = "https://datasets.cellxgene.cziscience.com/{}.h5ad"
HEALTHY = "61da72ba-9073-417c-af14-612d9faef6d0"  # Gong et al. 2025
LUPUS = "c55dc602-d168-4d15-acc1-5de4f2f5d551"  # Perez et al. 2022
SEED = 20261232
DRAWS = 10
CELLS = (50, 200, 400)
CHUNK = 50_000


def fetch(version: str, cache: Path) -> Path:
    """Download one fixed dataset version once."""
    path = cache / f"{version}.h5ad"
    if not path.exists():
        cache.mkdir(parents=True, exist_ok=True)
        part = path.with_suffix(".part")
        urllib.request.urlretrieve(URL.format(version), part)  # noqa: S310
        part.rename(path)
    return path


def load_counts(h5: h5py.File, keep: np.ndarray) -> sparse.csr_matrix:
    """Read the raw counts of the selected cells, in blocks."""
    group = h5["raw/X"]
    ptr = group["indptr"][:]
    width = int(group.attrs["shape"][1])
    blocks = []
    for start in range(0, len(keep), CHUNK):
        stop = min(start + CHUNK, len(keep))
        lo, hi = ptr[start], ptr[stop]
        block = sparse.csr_matrix(
            (group["data"][lo:hi], group["indices"][lo:hi], ptr[start : stop + 1] - lo),
            shape=(stop - start, width),
        )
        blocks.append(block[keep[start:stop]])
    counts = sparse.vstack(blocks, format="csr")
    if not np.array_equal(counts.data, np.rint(counts.data)):
        raise ValueError("counts are not whole numbers")
    return counts


def sums(counts: sparse.csr_matrix, rows: np.ndarray, who: np.ndarray) -> np.ndarray:
    """Add up cells: genes in rows, groups in columns."""
    pick = sparse.csr_matrix(
        (np.ones(len(rows)), (who, rows)), shape=(who.max() + 1, counts.shape[0])
    )
    return np.asarray((pick @ counts).todense()).T.astype(np.int64)


def write_people(
    out: Path, counts: sparse.csr_matrix, obs: pd.DataFrame, genes: pd.Index
) -> None:
    """Write donor sums, donor table and sums of random cell subsets."""
    out.mkdir(parents=True, exist_ok=True)
    codes, donors = pd.factorize(obs["donor_id"].astype(str), sort=True)
    n_cells = np.bincount(codes)
    names = [f"S{i + 1:03d}" for i in range(len(donors))]

    def save(name: str, rows: np.ndarray, who: np.ndarray, columns: list[str]) -> None:
        frame = pd.DataFrame(sums(counts, rows, who), index=genes, columns=columns)
        frame.to_csv(out / name, sep="\t", index_label="gene")

    save("counts.tsv", np.arange(len(obs)), codes, names)
    first = obs.groupby("donor_id", observed=True).first()
    first.index = first.index.astype(str)
    first = first.loc[donors]
    # simulate.R splits donors with case == 1; "male" is its two-level covariate.
    pd.DataFrame(
        {
            "donor": names,
            "case": 1,
            "age": first["age"].to_numpy(),
            "male": first["second"].to_numpy(),
            "cells": n_cells,
        }
    ).to_csv(out / "donors.tsv", sep="\t", index=False)
    rng = np.random.default_rng(SEED)
    for size in CELLS:
        rows, columns = [], []
        for d in np.flatnonzero(n_cells >= max(CELLS)):
            cells = np.flatnonzero(codes == d)
            for k in range(DRAWS):
                rows.append(rng.choice(cells, size, replace=False))
                columns.append(f"{names[d]}.{k + 1}")
        who = np.repeat(np.arange(len(columns)), size)
        save(f"cells{size}.tsv", np.concatenate(rows), who, columns)
    print(out.name, len(donors), "donors,", int((n_cells >= max(CELLS)).sum()), "used")


def years(stage: pd.Series) -> pd.Series:
    """Read the age from labels such as '31-year-old stage'."""
    return stage.astype(str).str.extract(r"^(\d+)-year-old", expand=False).astype(float)


def main() -> None:
    """Write healthy/, lupus/ and the donor sums used for the signature."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument(
        "--cache", type=Path, default=Path.home() / ".cache" / "replicell"
    )
    args = parser.parse_args()

    with h5py.File(fetch(HEALTHY, args.cache)) as h5:
        obs = read_elem(h5["obs"])
        keep = (
            (obs["AIFI_L2"] == "CD14 monocyte")
            & (obs["subject.ageGroup"] != "Children")
        ).to_numpy()
        genes = pd.Index(read_elem(h5["raw/var"]).index)
        counts = load_counts(h5, keep)
    obs = obs[keep].copy()
    obs["age"] = years(obs["development_stage"])
    obs["second"] = (obs["sex"] == "male").astype(int)
    write_people(args.out / "healthy", counts, obs, genes)

    with h5py.File(fetch(LUPUS, args.cache)) as h5:
        obs = read_elem(h5["obs"])
        women = (obs["author_cell_type"] == "cM") & (obs["sex"] == "female")
        keep = (women & obs["disease_state"].isin(["managed", "na"])).to_numpy()
        genes = pd.Index(read_elem(h5["raw/var"]).index)
        counts = load_counts(h5, keep)
    obs = obs[keep].copy()
    obs["age"] = years(obs["development_stage"])
    obs["second"] = (obs["self_reported_ethnicity"] == "Asian").astype(int)
    lupus = (obs["disease_state"] == "managed").to_numpy()
    write_people(args.out / "lupus", counts[lupus], obs[lupus], genes)

    # Signature: patients against healthy women, only in processing cohort 4.
    batch = (obs["Processing_Cohort"].astype(str) == "4.0").to_numpy()
    obs, counts = obs[batch], counts[batch]
    codes, donors = pd.factorize(obs["donor_id"].astype(str), sort=True)
    folder = args.out / "signature"
    folder.mkdir(exist_ok=True)
    columns = [f"D{i + 1:03d}" for i in range(len(donors))]
    pd.DataFrame(
        sums(counts, np.arange(len(obs)), codes), index=genes, columns=columns
    ).to_csv(folder / "counts.tsv", sep="\t", index_label="gene")
    first = obs.assign(donor=obs["donor_id"].astype(str)).groupby("donor").first()
    first = first.loc[donors]
    pd.DataFrame(
        {
            "donor": columns,
            "case": (first["disease_state"] == "managed").astype(int).to_numpy(),
            "age": first["age"].to_numpy(),
            "asian": first["second"].to_numpy(),
            "cells": np.bincount(codes),
        }
    ).to_csv(folder / "donors.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
