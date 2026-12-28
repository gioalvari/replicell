"""Donor sums and nucleus scores for simulate.R (see PROTOCOL.md)."""

import argparse
import importlib.util
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

ROOT = Path(__file__).resolve().parents[2]
SEED = 20261229
DRAWS = 10
CELLS = (50, 200)
MIN_CELLS = 250
EFFECTS = (0.5, 1.0)


def scores(
    counts: list[sparse.csr_matrix], genes: pd.Index, up: list[str], down: list[str]
) -> list[np.ndarray]:
    """Score all versions together: scanpy up score minus down score."""
    data = ad.AnnData(
        X=sparse.vstack(counts, format="csr").astype(np.float32),
        var=pd.DataFrame(index=genes),
    )
    sc.pp.normalize_total(data, target_sum=1e4)
    sc.pp.log1p(data)
    sc.tl.score_genes(data, up, score_name="up")
    sc.tl.score_genes(data, down, score_name="down")
    return np.split((data.obs["up"] - data.obs["down"]).to_numpy(), len(counts))


def main() -> None:
    """Write every input of the simulation."""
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
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    heart.download(args.h5ad)
    heart.check_file(args.h5ad)
    data = heart.load(args.h5ad)
    keep = (data.obs["disease"] == heart.DCM) & ~data.obs["development_stage"].isin(
        heart.CHILD
    )
    data = data[keep.to_numpy()].copy()
    counts = sparse.csr_matrix(data.X)
    genes = data.var_names
    codes, donors = pd.factorize(data.obs["donor_id"], sort=True)
    names = [f"P{i + 1:02d}" for i in range(len(donors))]

    def write(name: str, rows: np.ndarray, who: np.ndarray, columns: list[str]) -> None:
        pick = sparse.csr_matrix(
            (np.ones(len(rows)), (who, rows)), shape=(len(columns), len(codes))
        )
        total = np.asarray((pick @ counts).todense()).T.astype(np.int64)
        frame = pd.DataFrame(total, index=genes, columns=columns)
        frame.to_csv(args.out / name, sep="\t", index_label="gene")

    write("counts.tsv", np.arange(len(codes)), codes, names)
    rng = np.random.default_rng(SEED)
    drawn = []
    for size in CELLS:
        rows, who, columns = [], [], []
        for d in np.flatnonzero(np.bincount(codes) >= MIN_CELLS):
            cells = np.flatnonzero(codes == d)
            for k in range(DRAWS):
                rows.append(rng.choice(cells, size, replace=False))
                who.append(np.full(size, len(columns)))
                columns.append(f"{names[d]}.{k + 1}")
        write(f"cells{size}.tsv", np.concatenate(rows), np.concatenate(who), columns)
        labels = np.array(columns)[np.concatenate(who)]
        cell = np.concatenate(rows) + 1
        drawn.append(pd.DataFrame({"size": size, "draw": labels, "cell": cell}))
    pd.concat(drawn).to_csv(args.out / "draws.tsv", sep="\t", index=False)

    sig = pd.read_csv(ROOT / "examples/heart-dcm/signature.tsv", sep="\t")
    sig = sig[sig["gene"].isin(genes)]
    up = sig.loc[sig["direction"] == "up", "gene"].tolist()
    down = sig.loc[sig["direction"] == "down", "gene"].tolist()

    def thin(ids: list[str], effect: float) -> sparse.csr_matrix:
        out = counts.copy().astype(np.int64)
        hit = np.isin(out.indices, genes.get_indexer(ids))
        out.data[hit] = rng.binomial(out.data[hit], 2 ** (-effect / 2))
        out.eliminate_zeros()
        return out

    table = pd.DataFrame({"donor": np.array(names)[codes]})
    table["case_0"] = table["control_0"] = scores([counts], genes, up, down)[0]
    for effect in EFFECTS:
        both = [thin(down, effect), thin(up, effect)]
        case, control = scores(both, genes, up, down)
        table[f"case_{effect:g}"], table[f"control_{effect:g}"] = case, control
    table.to_csv(args.out / "scores.tsv", sep="\t", index=False)
    print(len(names), "patients,", len(codes), "nuclei,", len(sig), "genes")


if __name__ == "__main__":
    main()
