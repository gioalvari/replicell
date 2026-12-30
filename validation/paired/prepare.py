"""Build real paired monocyte pseudobulks from Gong et al. 2025 (Sound Life).

Reads only the CD14 classical monocyte cells from Immune Variation Day 0 and
Day 7 remotely over HTTPS, summing raw counts per (donor, visit) and drawing
balanced cell subsamples (50, 200, 400) for uneven-cell checks.
"""

import argparse
import io
import json
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem
from scipy import sparse

COLLECTION = "e9360edf-b0b7-4e01-bce8-e596814f13e7"
CELL_TYPE = "CD14-positive, CD16-negative classical monocyte"
VISITS = ("Immune Variation Day 0", "Immune Variation Day 7")
MIN_CELLS = 50
SIZES = (50, 200, 400)
DRAWS = 10
SEED = 20261236
ROWS = 20_000


class Remote(io.RawIOBase):
    """Read-only view of a remote file, in cached blocks."""

    block_size = 4 * 2**20
    max_blocks = 1200
    parallel = 12

    def __init__(self, url: str) -> None:
        self.url, self.position = url, 0
        self.cache: dict[int, bytes] = {}
        self.pool = ThreadPoolExecutor(self.parallel)
        req = urllib.request.Request(url, method="HEAD")  # noqa: S310
        with urllib.request.urlopen(req, timeout=60) as r:  # noqa: S310
            self.size = int(r.headers["Content-Length"])

    def seekable(self) -> bool:
        return True

    def readable(self) -> bool:
        return True

    def tell(self) -> int:
        return self.position

    def seek(self, offset: int, whence: int = io.SEEK_SET) -> int:
        if whence == io.SEEK_SET:
            self.position = offset
        elif whence == io.SEEK_CUR:
            self.position += offset
        elif whence == io.SEEK_END:
            self.position = self.size + offset
        return self.position

    def _fetch(self, block: int) -> bytes:
        if block in self.cache:
            return self.cache[block]
        start = block * self.block_size
        end = min(self.size - 1, start + self.block_size - 1)
        req = urllib.request.Request(  # noqa: S310
            self.url, headers={"Range": f"bytes={start}-{end}"}
        )
        for attempt in range(5):
            try:
                with urllib.request.urlopen(req, timeout=120) as r:  # noqa: S310
                    data = r.read()
                if len(self.cache) >= self.max_blocks:
                    self.cache.pop(next(iter(self.cache)))
                self.cache[block] = data
                return data
            except Exception:
                if attempt == 4:
                    raise
        raise RuntimeError("unreachable")

    def readinto(self, buf: bytearray | memoryview) -> int:
        n = min(len(buf), self.size - self.position)
        if n <= 0:
            return 0
        first = self.position // self.block_size
        last = (self.position + n - 1) // self.block_size
        missing = [b for b in range(first, last + 1) if b not in self.cache]
        if len(missing) > 1:
            list(self.pool.map(self._fetch, missing))
        done = 0
        while done < n:
            b = (self.position + done) // self.block_size
            off = (self.position + done) % self.block_size
            chunk = self._fetch(b)
            take = min(n - done, len(chunk) - off)
            buf[done : done + take] = chunk[off : off + take]
            done += take
        self.position += n
        return n


def read_csr_rows(g: h5py.Group, rows: np.ndarray, n_vars: int) -> sparse.csr_matrix:
    """Read selected rows of a CSR matrix in bounded slices."""
    indptr = g["indptr"][:]
    data_ds, idx_ds = g["data"], g["indices"]
    parts = []
    for start in range(0, len(rows), ROWS):
        batch = rows[start : start + ROWS]
        # If contiguous or dense enough, read slices per contiguous run
        d_list, i_list, p_list = [], [], [0]
        # Group into runs where gap < 200k nnz to avoid tiny HTTP requests
        runs = []
        r0 = 0
        for k in range(1, len(batch)):
            if int(indptr[batch[k]]) - int(indptr[batch[k - 1] + 1]) > 200_000:
                runs.append(batch[r0:k])
                r0 = k
        runs.append(batch[r0:])
        for run in runs:
            a, b = int(indptr[run[0]]), int(indptr[run[-1] + 1])
            seg_d = data_ds[a:b]
            seg_i = idx_ds[a:b]
            for row in run:
                s0, s1 = int(indptr[row]) - a, int(indptr[row + 1]) - a
                d_list.append(seg_d[s0:s1])
                i_list.append(seg_i[s0:s1])
                p_list.append(p_list[-1] + (s1 - s0))
        parts.append(
            sparse.csr_matrix(
                (np.concatenate(d_list), np.concatenate(i_list), np.array(p_list)),
                shape=(len(batch), n_vars),
            )
        )
    return sparse.vstack(parts, format="csr")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)

    url = f"https://api.cellxgene.cziscience.com/curation/v1/collections/{COLLECTION}"
    col = json.loads(urllib.request.urlopen(url, timeout=60).read())  # noqa: S310
    genes: list[str] | None = None
    full_cols: dict[str, np.ndarray] = {}
    draw_cols: dict[int, dict[str, np.ndarray]] = {s: {} for s in SIZES}
    meta_rows = []

    for ds in col["datasets"]:
        h5_url = [a["url"] for a in ds["assets"] if a["filetype"] == "H5AD"][0]
        print("Reading", ds["dataset_id"][:8], ds["title"], flush=True)
        with h5py.File(Remote(h5_url), "r") as f:
            var = read_elem(f["var"])
            g_list = list(var.index.astype(str))
            if genes is None:
                genes = g_list
            elif genes != g_list:
                raise RuntimeError("gene order mismatch")
            ct = read_elem(f["obs"]["cell_type"]).astype(str)
            vis = read_elem(f["obs"]["sample.visitName"]).astype(str)
            don = read_elem(f["obs"]["donor_id"]).astype(str)
            mask = (ct == CELL_TYPE) & np.isin(vis, VISITS)
            idx = np.flatnonzero(mask)
            sub_don = don[idx]
            sub_vis = vis[idx]
            df = pd.DataFrame({"row": idx, "donor": sub_don, "visit": sub_vis})
            counts_tab = pd.crosstab(df["donor"], df["visit"])
            if not all(v in counts_tab.columns for v in VISITS):
                continue
            elig = counts_tab[
                (counts_tab[VISITS[0]] >= MIN_CELLS)
                & (counts_tab[VISITS[1]] >= MIN_CELLS)
            ].index.tolist()
            if not elig:
                continue
            df = df[df["donor"].isin(elig)].sort_values("row")
            mat = read_csr_rows(f["X"], df["row"].to_numpy(), len(genes))
            # Check integer counts
            if not np.all(mat.data == np.round(mat.data)):
                raise RuntimeError("non-integer counts")
            df = df.reset_index(drop=True)
            for donor in sorted(elig):
                for vi, vname in enumerate(VISITS):
                    tag = f"{donor}_v{vi}"
                    pos = df.index[
                        (df["donor"] == donor) & (df["visit"] == vname)
                    ].to_numpy()
                    col_sum = np.asarray(mat[pos].sum(axis=0)).ravel().astype(np.int64)
                    full_cols[tag] = col_sum
                    meta_rows.append(
                        {
                            "sample": tag,
                            "donor": donor,
                            "visit": vi,
                            "cells": len(pos),
                            "reads": int(col_sum.sum()),
                        }
                    )
                    for sz in SIZES:
                        if len(pos) >= sz:
                            for d_i in range(1, DRAWS + 1):
                                pick = rng.choice(pos, size=sz, replace=False)
                                draw_cols[sz][f"{tag}.{d_i}"] = (
                                    np.asarray(mat[pick].sum(axis=0))
                                    .ravel()
                                    .astype(np.int64)
                                )

    if genes is None:
        raise RuntimeError("no datasets read")
    meta = pd.DataFrame(meta_rows).sort_values(["donor", "visit"])
    meta.to_csv(args.out / "pairs.tsv", sep="\t", index=False)
    # Keep genes with nonzero total across all full samples
    full_df = pd.DataFrame({s: full_cols[s] for s in meta["sample"]}, index=genes)
    keep = full_df.sum(axis=1) > 0
    full_df.loc[keep].to_csv(args.out / "counts.tsv", sep="\t", index_label="gene")
    min_cells = meta.groupby("donor")["cells"].min()
    for sz in SIZES:
        # Keep only donors where BOTH visits have >= sz cells
        ok_donors = min_cells[min_cells >= sz].index.tolist()
        cols = [
            f"{d}_v{vi}.{k}"
            for d in sorted(ok_donors)
            for vi in (0, 1)
            for k in range(1, DRAWS + 1)
        ]
        if cols:
            pd.DataFrame({c: draw_cols[sz][c] for c in cols}, index=genes).loc[
                keep
            ].to_csv(args.out / f"cells{sz}.tsv", sep="\t", index_label="gene")
        print(f"size={sz}: {len(ok_donors)} complete pairs", flush=True)
    print(f"Done: {meta['donor'].nunique()} complete pairs, {int(keep.sum())} genes.")


if __name__ == "__main__":
    main()
