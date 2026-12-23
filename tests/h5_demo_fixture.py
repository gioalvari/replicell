"""Deterministic synthetic H5AD fixtures for the v0.6 workbench (no real data).

Derived from :func:`replicell.multi_demo.init_many` so raw counts are identical
to the v0.5 five-cohort demo. Each donor's pseudobulk is split into two cells
whose counts sum exactly to the donor column, so pseudobulk sums reproduce the
v0.5 inputs bit for bit.

Standalone use::

    .venv/bin/python tests/h5_demo_fixture.py NEWDIR
"""

from __future__ import annotations

import csv
import sys
import tempfile
from pathlib import Path
from typing import Any

import numpy as np

__all__ = [
    "COHORTS",
    "LAYER",
    "N_PAIRS",
    "OBS_KEYS",
    "PAIRED",
    "SIGNATURE",
    "build",
]

COHORTS: tuple[str, ...] = ("cohort-a", "cohort-b", "cohort-c")
PAIRED = "paired"
SIGNATURE = "signature.tsv"
LAYER = "counts"
OBS_KEYS: tuple[str, ...] = ("donor", "group", "cell_type", "age")
CELL_TYPE = "beta"
CASE, CONTROL = "case", "control"
N_PAIRS = 12  # from cohort-a: case i paired with control i


def _read_tsv(path: Path) -> list[list[str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.reader(handle, delimiter="\t"))


def _cohort(sub: Path) -> tuple[list[str], list[str], np.ndarray, list[dict[str, str]]]:
    rows = _read_tsv(sub / "counts.tsv")
    donors = rows[0][1:]
    genes = [r[0] for r in rows[1:]]
    counts = np.array([[int(v) for v in r[1:]] for r in rows[1:]], dtype=np.int64)
    meta = _read_tsv(sub / "donors.tsv")
    head = meta[0]
    info = [dict(zip(head, r, strict=True)) for r in meta[1:]]
    if [i["donor"] for i in info] != donors:
        raise ValueError("donor order mismatch")
    return genes, donors, counts, info


def _adata(
    genes: list[str],
    columns: list[tuple[str, str, float, np.ndarray]],
) -> Any:  # noqa: ANN401
    import anndata as ad
    import pandas as pd
    from scipy import sparse

    cells, obs = [], []
    for donor, group, age, col in columns:
        first = col // 2
        for k, part in enumerate((first, col - first), start=1):
            cells.append(part)
            obs.append(
                {
                    "cell": f"{donor}-{group}-{k}",
                    "donor": donor,
                    "group": group,
                    "cell_type": CELL_TYPE,
                    "age": age,
                }
            )
    raw = np.vstack(cells).astype(np.int64)
    frame = pd.DataFrame(obs).set_index("cell")
    frame.index.name = None
    frame["group"] = pd.Categorical(frame["group"], categories=[CASE, CONTROL])
    frame["donor"] = frame["donor"].astype(str)
    frame["cell_type"] = frame["cell_type"].astype(str)
    frame["age"] = frame["age"].astype(float)
    totals = raw.sum(axis=1, keepdims=True).astype(float)
    norm = np.log1p(raw / totals * 1e4) + 1e-3  # strictly non-integer
    adata = ad.AnnData(
        X=sparse.csr_matrix(norm.astype(np.float64)),
        obs=frame,
        var=pd.DataFrame(index=pd.Index(genes)),
    )
    adata.layers[LAYER] = sparse.csr_matrix(raw)
    return adata


def build(directory: str | Path) -> dict[str, Any]:
    """Write the fixture into a new directory.

    Parameters
    ----------
    directory : str or Path
        New directory; must not exist, its parent must.

    Returns
    -------
    dict
        Keys: ``dir``, ``files`` (name -> Path for the 4 ``.h5ad`` files),
        ``signature`` (Path), ``signature_text``, ``layer``, ``obs_keys``,
        ``cell_type``, ``case``, ``control``, ``n_pairs``, ``cohorts``
        (label -> {n_case, n_control, n_cells, donors}), ``paired_donors``.
    """
    from replicell.multi_demo import init_many

    target = Path(directory).expanduser().absolute()
    if target.exists() or target.is_symlink():
        raise ValueError("fixture directory already exists")
    target.mkdir(mode=0o700)
    info: dict[str, Any] = {
        "dir": target,
        "files": {},
        "layer": LAYER,
        "obs_keys": OBS_KEYS,
        "cell_type": CELL_TYPE,
        "case": CASE,
        "control": CONTROL,
        "n_pairs": N_PAIRS,
        "cohorts": {},
    }
    with tempfile.TemporaryDirectory() as tmp:
        demo = init_many(Path(tmp) / "many").parent
        sig = (demo / COHORTS[0] / SIGNATURE).read_text(encoding="utf-8")
        (target / SIGNATURE).write_text(sig, encoding="utf-8")
        info["signature"] = target / SIGNATURE
        info["signature_text"] = sig
        for label in COHORTS:
            genes, donors, counts, meta = _cohort(demo / label)
            cols = [
                (d, m["group"], float(m["age"]), counts[:, j])
                for j, (d, m) in enumerate(zip(donors, meta, strict=True))
            ]
            path = target / f"{label}.h5ad"
            _adata(genes, cols).write_h5ad(path)
            groups = [m["group"] for m in meta]
            info["files"][label] = path
            info["cohorts"][label] = {
                "n_case": groups.count(CASE),
                "n_control": groups.count(CONTROL),
                "n_cells": 2 * len(donors),
                "donors": donors,
            }
        genes, donors, counts, meta = _cohort(demo / COHORTS[0])
        case_idx = [j for j, m in enumerate(meta) if m["group"] == CASE][:N_PAIRS]
        ctrl_idx = [j for j, m in enumerate(meta) if m["group"] == CONTROL][:N_PAIRS]
        cols = []
        pairs = []
        for i, (jc, jk) in enumerate(zip(case_idx, ctrl_idx, strict=True), start=1):
            donor = f"SYNP{i:03d}"
            age = float(meta[jk]["age"])
            cols.append((donor, CASE, age, counts[:, jc]))
            cols.append((donor, CONTROL, age, counts[:, jk]))
            pairs.append(donor)
        if len(pairs) < N_PAIRS:
            raise ValueError("not enough pairs")
        path = target / f"{PAIRED}.h5ad"
        _adata(genes, cols).write_h5ad(path)
        info["files"][PAIRED] = path
        info["paired_donors"] = pairs
    return info


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.stderr.write("usage: h5_demo_fixture.py NEWDIR\n")
        raise SystemExit(2)
    out = build(sys.argv[1])
    sys.stdout.write("\n".join(sorted(p.name for p in out["dir"].iterdir())) + "\n")
