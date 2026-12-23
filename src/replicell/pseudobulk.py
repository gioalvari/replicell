"""Donor-level pseudobulk aggregation from an on-disk CELLxGENE H5AD.

Counts are summed from the CSR matrix stored at ``raw/X`` (anndata encoding:
a group with ``data``, ``indices``, ``indptr`` datasets and ``shape`` attr),
reading row chunks so that no dense per-cell matrix is ever materialised.
"""

from __future__ import annotations

import h5py
import numpy as np

__all__ = ["aggregate_counts"]

_INT64_MAX = int(np.iinfo(np.int64).max)


def _decode(values: np.ndarray) -> list[str]:
    out: list[str] = []
    for v in values.tolist():
        out.append(v.decode("utf-8") if isinstance(v, bytes) else str(v))
    return out


def _read_gene_ids(h5: h5py.File) -> list[str]:
    if "raw/var" not in h5:
        raise ValueError("missing raw/var group")
    var = h5["raw/var"]
    index_key = var.attrs.get("_index", "_index")
    if isinstance(index_key, bytes):
        index_key = index_key.decode("utf-8")
    if index_key not in var:
        raise ValueError("missing raw/var index dataset")
    ids = _decode(var[index_key][()])
    if any(not g for g in ids):
        raise ValueError("empty feature identifier in raw/var")
    if len(set(ids)) != len(ids):
        raise ValueError("duplicate feature identifiers in raw/var")
    return ids


def _validate_chunk_values(data: np.ndarray) -> np.ndarray:
    if data.dtype.kind == "f":
        if not np.all(np.isfinite(data)):
            raise ValueError("non-finite count values in raw/X")
        if np.any(data < 0):
            raise ValueError("negative count values in raw/X")
        if np.any(data != np.floor(data)):
            raise ValueError("non-integer count values in raw/X")
        if data.size and float(data.max()) > 2.0**53:
            raise ValueError("count value too large for exact conversion")
        return data.astype(np.int64)
    if data.dtype.kind in "iu":
        if data.size and (np.any(data < 0) or int(data.max()) > _INT64_MAX):
            raise ValueError("count values out of range in raw/X")
        return data.astype(np.int64)
    raise ValueError("unsupported count dtype in raw/X")


def aggregate_counts(
    h5: h5py.File,
    cell_groups: np.ndarray,
    n_donors: int,
    *,
    chunk_size: int = 1024,
) -> tuple[list[str], np.ndarray]:
    """Sum raw counts per donor from the on-disk ``raw/X`` CSR matrix.

    Parameters
    ----------
    h5 : h5py.File
        Open H5AD file with ``raw/X`` (CSR) and ``raw/var``.
    cell_groups : np.ndarray
        1-D integer array, one entry per cell: donor index in
        ``0..n_donors-1`` or ``-1`` to exclude the cell.
    n_donors : int
        Number of donors; every donor must receive at least one cell and a
        non-zero library.
    chunk_size : int, optional
        Number of cell rows read per chunk.

    Returns
    -------
    tuple[list[str], np.ndarray]
        Gene identifiers in ``raw/var`` order and an ``int64`` matrix of shape
        ``(n_genes, n_donors)``.

    Raises
    ------
    ValueError
        On any structural or value validation failure, including any cell
        (excluded ones too) without at least one positive stored count.
    """
    if isinstance(n_donors, bool) or not isinstance(n_donors, (int, np.integer)):
        raise ValueError("n_donors must be an integer")
    n_donors = int(n_donors)
    if n_donors < 1:
        raise ValueError("n_donors must be positive")
    if isinstance(chunk_size, bool) or not isinstance(chunk_size, (int, np.integer)):
        raise ValueError("chunk_size must be an integer")
    if chunk_size < 1:
        raise ValueError("chunk_size must be positive")

    groups = np.asarray(cell_groups)
    if groups.ndim != 1:
        raise ValueError("cell_groups must be one-dimensional")
    if groups.dtype.kind not in "iu":
        raise ValueError("cell_groups must have an integer dtype")
    # Range-check on the original dtype (as Python ints) before casting, so that
    # e.g. uint64 max cannot wrap to -1 and be mistaken for an excluded cell.
    if groups.size and (int(groups.min()) < -1 or int(groups.max()) >= n_donors):
        raise ValueError("cell_groups values out of range")
    groups = groups.astype(np.int64)

    gene_ids = _read_gene_ids(h5)
    n_genes = len(gene_ids)

    if "raw/X" not in h5 or not isinstance(h5["raw/X"], h5py.Group):
        raise ValueError("raw/X must be a sparse group")
    x = h5["raw/X"]
    enc = x.attrs.get("encoding-type", b"")
    if isinstance(enc, bytes):
        enc = enc.decode("utf-8")
    if enc != "csr_matrix":
        raise ValueError("raw/X must be CSR encoded")
    for key in ("data", "indices", "indptr"):
        if key not in x:
            raise ValueError("raw/X is missing a CSR component")
    shape = tuple(int(s) for s in np.asarray(x.attrs.get("shape", ())).tolist())
    if len(shape) != 2:
        raise ValueError("raw/X shape attribute is invalid")
    n_cells, n_cols = shape
    if n_cols != n_genes:
        raise ValueError("raw/X column count does not match raw/var")
    if n_cells != groups.shape[0]:
        raise ValueError("cell_groups length does not match raw/X rows")

    indptr = x["indptr"][()]
    if indptr.dtype.kind not in "iu" or indptr.ndim != 1:
        raise ValueError("raw/X indptr is invalid")
    indptr = indptr.astype(np.int64)
    nnz = x["data"].shape[0]
    if indptr.shape[0] != n_cells + 1 or indptr[0] != 0 or indptr[-1] != nnz:
        raise ValueError("raw/X indptr is inconsistent with shape or data")
    if np.any(np.diff(indptr) < 0):
        raise ValueError("raw/X indptr is not monotonic")
    if x["indices"].shape[0] != nnz:
        raise ValueError("raw/X indices and data lengths differ")
    if x["indices"].dtype.kind not in "iu":
        raise ValueError("raw/X indices must be integers")

    counts = np.zeros(n_genes * n_donors, dtype=np.int64)
    cells_per_donor = np.bincount(groups[groups >= 0], minlength=n_donors)
    if np.any(cells_per_donor == 0):
        raise ValueError("at least one donor has no assigned cells")
    running_total = 0

    for start in range(0, n_cells, chunk_size):
        stop = min(start + chunk_size, n_cells)
        lo, hi = int(indptr[start]), int(indptr[stop])
        if hi == lo:
            raise ValueError("raw/X has a cell with no positive counts")
        idx = x["indices"][lo:hi].astype(np.int64)
        if idx.min() < 0 or idx.max() >= n_genes:
            raise ValueError("raw/X column index out of range")
        vals = _validate_chunk_values(x["data"][lo:hi])
        row_len = np.diff(indptr[start : stop + 1])
        local = np.repeat(np.arange(stop - start, dtype=np.int64), row_len)
        # Every cell (including excluded ones) needs >=1 positive stored value;
        # stored zeros are allowed only alongside positive counts.
        positive_per_row = np.bincount(local[vals > 0], minlength=stop - start)
        if np.any(positive_per_row == 0):
            raise ValueError("raw/X has a cell with no positive counts")
        rows = local + start
        keys = rows * n_genes + idx
        if np.unique(keys).size != keys.size:
            raise ValueError("raw/X has duplicate entries within a row")
        donor = groups[rows]
        keep = donor >= 0
        if not np.any(keep):
            continue
        vals = vals[keep]
        # Values are in [0, INT64_MAX]; an int64 sum is exact when the bound
        # max * size fits, otherwise fall back to an exact Python-int sum.
        if int(vals.max()) * int(vals.size) <= _INT64_MAX:
            chunk_total = int(vals.sum(dtype=np.int64))
        else:
            chunk_total = sum(vals.tolist())
        running_total += chunk_total
        if running_total > _INT64_MAX:
            raise ValueError("aggregated counts overflow int64")
        np.add.at(counts, idx[keep] * n_donors + donor[keep], vals)

    out = counts.reshape(n_genes, n_donors)
    if np.any(out.sum(axis=0) == 0):
        raise ValueError("at least one donor has an empty library")
    return gene_ids, out
