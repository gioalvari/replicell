"""Add up public nuclei by donor and cell type, reading the files remotely.

Writes DATA/{radc,mssm}/{cell type}.tsv and donors.tsv. Only the chosen donors are
transferred: about 5 GB for RADC and 8 GB for MSSM. See PROTOCOL.md.
"""

import argparse
import http.client
import io
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem
from scipy import sparse

URL = "https://datasets.cellxgene.cziscience.com/{}.h5ad"
FILES = {  # Lee et al. 2026, fixed CELLxGENE versions
    "radc": "ece85f2f-a73a-439a-8d83-f07cb763ea54",
    "mssm": "bd4f1702-c5c0-4f76-9717-7ffdea263043",
}
CASE, CONTROL = "Alzheimer disease", "normal"
TYPES = {
    "EN": "Exc",
    "IN": "Inh",
    "Astro": "Astro",
    "Oligo": "Oligo",
    "OPC": "OPC",
    "Micro": "Micro",
}
MIN_AGE = 70
MIN_NUCLEI = 50
PER_GROUP = 100
SEED = 20261229
ROWS = 20_000


class Remote(io.RawIOBase):
    """Read-only view of a remote file, in cached blocks."""

    block_size = 4 * 2**20
    max_blocks = 1000
    parallel = 12

    def __init__(self, url: str) -> None:
        self.url, self.position = url, 0
        self.cache: dict[int, bytes] = {}
        self.pool = ThreadPoolExecutor(self.parallel)
        request = urllib.request.Request(url, method="HEAD")  # noqa: S310
        with urllib.request.urlopen(request, timeout=60) as r:  # noqa: S310
            self.size = int(r.headers["Content-Length"])

    def seekable(self) -> bool:
        """Return True."""
        return True

    def readable(self) -> bool:
        """Return True."""
        return True

    def tell(self) -> int:
        """Return the position."""
        return self.position

    def seek(self, offset: int, whence: int = 0) -> int:
        """Move the position."""
        self.position = offset + (0, self.position, self.size)[whence]
        return self.position

    def _fetch(self, i: int) -> bytes:
        first = i * self.block_size
        last = min(self.size, first + self.block_size) - 1
        request = urllib.request.Request(  # noqa: S310
            self.url, headers={"Range": f"bytes={first}-{last}"}
        )
        for attempt in range(8):
            try:
                with urllib.request.urlopen(request, timeout=60) as r:  # noqa: S310
                    data = r.read()
                if len(data) == last - first + 1:
                    return data
            except (OSError, http.client.HTTPException):
                pass
            time.sleep(2**attempt)
        raise SystemExit("download failed; run the command again")

    def _block(self, i: int) -> bytes:
        if i not in self.cache:
            # A sequential read: fetch the next blocks at the same time.
            ahead = self.parallel if i - 1 in self.cache else 1
            end = min(i + ahead, (self.size - 1) // self.block_size + 1)
            new = [j for j in range(i, end) if j not in self.cache]
            for j, data in zip(new, self.pool.map(self._fetch, new), strict=True):
                self.cache[j] = data
            while len(self.cache) > self.max_blocks:
                self.cache.pop(next(iter(self.cache)))
        self.cache[i] = self.cache.pop(i)  # keep recently used blocks longest
        return self.cache[i]

    def readinto(self, buffer: memoryview) -> int:
        """Fill the buffer."""
        want, done = min(len(buffer), self.size - self.position), 0
        while done < want:
            i, start = divmod(self.position, self.block_size)
            part = self._block(i)[start : start + want - done]
            buffer[done : done + len(part)] = part
            done += len(part)
            self.position += len(part)
        return done


def choose(obs: pd.DataFrame, name: str) -> pd.DataFrame:
    """Return one row per chosen donor, using metadata only."""
    obs = obs[obs["type"].isin(TYPES)]
    nuclei = obs.groupby(["donor_id", "type"], observed=True).size().unstack()
    donors = obs.drop_duplicates("donor_id").set_index("donor_id")
    donors = donors.join(nuclei.fillna(0).astype(int))
    donors = donors[donors["disease"].isin([CASE, CONTROL])].sort_index()
    if name == "mssm":
        enough = (donors[list(TYPES)] >= MIN_NUCLEI).all(axis=1)
        donors = donors[enough & (donors["Age"] >= MIN_AGE)]
        print(donors["disease"].value_counts().to_dict(), "eligible")
        rng = np.random.default_rng(SEED)
        picked = [
            rng.choice(donors.index[donors["disease"] == g], PER_GROUP, replace=False)
            for g in (CASE, CONTROL)
        ]
        donors = donors.loc[sorted(np.concatenate(picked))]
    return pd.DataFrame(
        {
            "group": np.where(donors["disease"] == CASE, "case", "control"),
            "age": donors["Age"].round(1),
            "male": (donors["sex"] == "male").astype(int),
            "european": (donors["genetic_ancestry"] == "EUR").astype(int),
            **{TYPES[t]: donors[t] for t in TYPES},
        }
    )


def main() -> None:
    """Aggregate one cohort."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cohort", choices=FILES)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    out = args.out / args.cohort
    out.mkdir(parents=True, exist_ok=True)
    with h5py.File(Remote(URL.format(FILES[args.cohort]))) as h5:
        columns = ("donor_id", "disease", "sex", "Age", "genetic_ancestry")
        obs = pd.DataFrame(
            {
                c: np.asarray(read_elem(h5["obs"][c]))
                for c in (*columns, "class", "subclass")
            }
        )
        obs[["donor_id", "class", "subclass"]] = obs[
            ["donor_id", "class", "subclass"]
        ].astype(str)
        obs["Age"] = obs["Age"].astype(float)
        obs["type"] = obs["class"].mask(obs["subclass"] == "Micro", "Micro")
        genes = pd.Index(read_elem(h5["var"]).index.astype(str), name="gene")
        donors = choose(obs, args.cohort)
        print(donors["group"].value_counts().to_dict(), "chosen", flush=True)
        column = pd.Series(np.arange(len(donors)), index=donors.index)
        order = {t: i for i, t in enumerate(TYPES)}
        who = obs["donor_id"].map(column)
        kind = obs["type"].map(order)
        cell = (who * len(TYPES) + kind).fillna(-1).astype(int).to_numpy()
        total = np.zeros((len(donors) * len(TYPES), len(genes)))
        x, ptr = h5["X"], h5["X/indptr"][:]
        blocks = [
            s for s in range(0, len(obs), ROWS) if (cell[s : s + ROWS] >= 0).any()
        ]
        for n, start in enumerate(blocks):
            use = np.flatnonzero(cell[start : start + ROWS] >= 0) + start
            first, last = use[0], use[-1] + 1
            lo, hi = ptr[first], ptr[last]
            data = x["data"][lo:hi]
            if not np.array_equal(data, np.rint(data)):
                raise SystemExit("counts are not whole numbers")
            block = sparse.csr_matrix(
                (data, x["indices"][lo:hi], ptr[first : last + 1] - lo),
                shape=(last - first, len(genes)),
            )
            pick = sparse.csr_matrix(
                (np.ones(len(use)), (cell[use], use - first)),
                shape=(len(total), last - first),
            )
            total += (pick @ block).toarray()
            if n % 10 == 0:
                print(f"{n + 1}/{len(blocks)}", flush=True)
    names = [f"D{i + 1:03d}" for i in range(len(donors))]
    donors.insert(0, "donor", names)
    donors.to_csv(out / "donors.tsv", sep="\t", index=False)
    for t, label in TYPES.items():
        pd.DataFrame(
            total[order[t] :: len(TYPES)].T.astype(np.int64), genes, names
        ).to_csv(out / f"{label}.tsv", sep="\t")
    print("done")


if __name__ == "__main__":
    main()
