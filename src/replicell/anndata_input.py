"""Optional AnnData adapter: cell-level counts to donor pseudobulk TSV texts.

Requires the optional extra ``replicell[anndata]`` (``anndata``, ``scipy``);
both are imported lazily. Input must be trusted local data: an in-memory
``AnnData`` or a local H5AD path read with ``anndata.read_h5ad`` (fully in
memory, so the file must fit in RAM; backed mode is rejected). Sparse matrices
are never densified as a whole: only the selected cells are summed per donor,
by scattering stored entries (as an int64 COO copy of the matrix, so memory
is about two copies of its nonzeros) into a dense genes x donors result whose
size is checked against workbench limits first. Every stored sparse entry,
including duplicate coordinates, is validated before any summation.
Nothing is written back to the source. Error messages never contain IDs or
data values.
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from replicell.workbench.inputs import (
    MAX_COUNT,
    MAX_COV_NAME,
    MAX_COVARIATES,
    MAX_DONORS,
    MAX_ENTRIES,
    MAX_GENES,
    MAX_ID_LEN,
)

if TYPE_CHECKING:
    import pandas as pd
    from anndata import AnnData

__all__ = ["pseudobulk_texts"]

_ACC_LIMIT = 2**62  # int64 headroom bound for per-donor sums


def _fail(msg: str) -> None:
    raise ValueError(msg)


def _safe_text(value: str, max_len: int) -> bool:
    """True if ``value`` is a printable, tab/newline-free, bounded label."""
    return 0 < len(value) <= max_len and value.isprintable() and value == value.strip()


def _load(adata: AnnData | str | Path) -> AnnData:
    if isinstance(adata, (str, Path)):
        path = Path(adata)
        if not path.is_file():
            _fail("anndata: H5AD path does not exist or is not a file")
        try:
            import anndata as ad
        except ImportError as exc:  # pragma: no cover - depends on environment
            raise RuntimeError(
                "anndata input requires the optional extra replicell[anndata]"
            ) from exc
        try:
            adata = ad.read_h5ad(path)
        except Exception as exc:
            raise ValueError("anndata: could not read the H5AD file") from exc
    for attr in ("obs", "var", "X", "obs_names", "var_names", "layers"):
        if not hasattr(adata, attr):
            _fail("anndata: expected an AnnData object or a local H5AD path")
    if getattr(adata, "isbacked", False):
        _fail("anndata: backed mode is not supported; load the object in memory")
    return adata


def _matrix(adata: AnnData, layer: str) -> tuple[object, pd.DataFrame]:
    """Return (matrix, var frame) on the correct axis for ``layer``."""
    if not isinstance(layer, str) or not layer:
        _fail("layer: must be 'X', 'raw.X' or a named layer")
    if layer == "X":
        mat, var = adata.X, adata.var
    elif layer == "raw.X":
        if adata.raw is None:
            _fail("layer: 'raw.X' requested but the object has no .raw")
        mat, var = adata.raw.X, adata.raw.var
    else:
        if layer not in adata.layers:
            _fail("layer: named layer not found")
        mat, var = adata.layers[layer], adata.var
    if mat is None:
        _fail("layer: matrix is missing")
    return mat, var


def _genes(var: pd.DataFrame, gene_key: str | None) -> list[str]:
    if gene_key is None:
        genes = [str(g) for g in var.index]
    else:
        if not isinstance(gene_key, str) or gene_key not in var.columns:
            _fail("gene_key: column not found in var of the selected layer")
        col = var[gene_key]
        if col.isna().any():
            _fail("gene_key: missing gene names")
        genes = [str(g) for g in col.tolist()]
    if not all(_safe_text(g, MAX_ID_LEN) for g in genes):
        _fail("genes: names must be non-blank printable text without tabs")
    if len(set(genes)) != len(genes):
        _fail("genes: duplicate gene names")
    return genes


def _whole_check(values: np.ndarray) -> float:
    """Validate finite, nonnegative, whole values; return the maximum."""
    if values.size == 0:
        return 0.0
    if values.dtype.kind not in "biuf":
        _fail("counts: matrix must be numeric")
    v = values.astype(np.float64, copy=False)
    if not np.all(np.isfinite(v)):
        _fail("counts: values must be finite")
    if np.any(v < 0):
        _fail("counts: values must be nonnegative")
    if np.any(v != np.floor(v)):
        _fail("counts: values must be whole raw counts (not normalized)")
    vmax = float(v.max())
    if vmax > MAX_COUNT:
        _fail("counts: count value too large")
    return vmax


def _sum_by_donor(
    mat: object, rows: np.ndarray, donor_idx: np.ndarray, n_donors: int
) -> np.ndarray:
    """Integer genes x donors sums over ``rows``; sparse is never densified.

    Sparse entries are validated as stored (before any duplicate coordinates
    are combined, so a narrow dtype cannot wrap and an invalid duplicate cannot
    hide in a valid sum), then widened to int64 and scattered per donor.
    """
    from scipy import sparse

    if sparse.issparse(mat):
        coo = sparse.coo_matrix(mat)  # keeps duplicates and entry order
        n_genes = coo.shape[1]
        row_donor = np.full(coo.shape[0], -1, dtype=np.int64)
        row_donor[rows] = donor_idx
        target = row_donor[coo.row]
        keep = target >= 0
        data = np.asarray(coo.data)[keep]
        vmax = _whole_check(data)
        if vmax * max(data.size, 1) >= _ACC_LIMIT:
            _fail("counts: pseudobulk sums could overflow")
        out = np.zeros((n_donors, n_genes), dtype=np.int64)
        np.add.at(out, (target[keep], coo.col[keep]), data.astype(np.int64))
    else:
        sub = np.asarray(mat[rows])  # type: ignore[index]
        if sub.ndim != 2:
            _fail("counts: matrix must be two-dimensional")
        vmax = _whole_check(sub)
        if vmax * max(rows.size, 1) >= _ACC_LIMIT:
            _fail("counts: pseudobulk sums could overflow")
        out = np.zeros((n_donors, sub.shape[1]), dtype=np.int64)
        np.add.at(out, donor_idx, sub.astype(np.int64))
    return out.T


def _labels(values: pd.Series, what: str) -> np.ndarray:
    """String labels; reject unsafe text and distinct values merged by str()."""
    raw = values.tolist()
    text = [str(v) for v in raw]
    if len(set(text)) != len({(type(v), v) for v in raw}):
        _fail(f"{what}: mixed value types would merge distinct labels")
    if not all(_safe_text(t, MAX_ID_LEN) for t in set(text)):
        _fail(f"{what}: labels must be printable text without tabs or newlines")
    return np.array(text, dtype=object)


def _numeric(values: Sequence[object]) -> np.ndarray:
    try:
        arr = np.array([float(v) for v in values], dtype=np.float64)
    except (TypeError, ValueError):
        _fail("covariates: values must be numeric")
    if not np.all(np.isfinite(arr)):
        _fail("covariates: values must be finite and present")
    return arr


def pseudobulk_tables(
    adata: AnnData | str | Path,
    *,
    cell_type: str,
    donor: str,
    group: str,
    cell_type_key: str,
    case: str,
    control: str,
    layer: str,
    covariates: Sequence[str] = (),
    gene_key: str | None = None,
) -> tuple[str, str, str]:
    """Build counts, donors and cells TSV texts for ``workbench.inputs.prepare``.

    Parameters
    ----------
    adata : AnnData or str or pathlib.Path
        In-memory AnnData or a trusted local H5AD path (read fully in memory).
    cell_type : str
        Exact value of ``obs[cell_type_key]`` selecting the single population.
    donor, group, cell_type_key : str
        ``obs`` columns holding donor ID, group label and cell type.
    case, control : str
        The two group levels; selected cells may hold no other level.
    layer : str
        ``"X"``, ``"raw.X"`` or a named layer; no fallback is applied.
    covariates : sequence of str, optional
        Numeric ``obs`` columns, constant within each donor.
    gene_key : str, optional
        ``var`` column (of the chosen layer's axis) with gene names; default
        is that axis's ``var_names``.

    Returns
    -------
    tuple of str
        ``(counts_tsv, donors_tsv, cells_tsv)``: integer SUM pseudobulk (genes in var
        order, donors sorted) and donor table with ``case``/``control`` labels,
        cells per donor.

    Raises
    ------
    ValueError
        On any invalid input; messages contain no IDs or values.
    """
    adata = _load(adata)
    if isinstance(covariates, (str, bytes)):
        _fail("covariates: must be a sequence of obs column names, not a string")
    covariates = tuple(covariates)
    if not all(isinstance(c, str) and _safe_text(c, MAX_COV_NAME) for c in covariates):
        _fail("covariates: names must be short printable text")
    if len(covariates) > MAX_COVARIATES:
        _fail("covariates: too many columns")
    for name, val in (("case", case), ("control", control), ("cell_type", cell_type)):
        if not isinstance(val, str) or not val:
            _fail(f"{name}: must be a non-empty string")
    if case == control:
        _fail("case and control must differ")
    keys = [donor, group, cell_type_key, *covariates]
    if not all(isinstance(k, str) for k in keys) or len(set(keys)) != len(keys):
        _fail("obs keys: must be distinct column names")
    obs = adata.obs
    for k in keys:
        if k not in obs.columns:
            _fail("obs keys: a requested column is missing")
    if not obs.index.is_unique:
        _fail("anndata: obs names must be unique")

    mat, var = _matrix(adata, layer)
    if getattr(mat, "shape", (None,))[0] != obs.shape[0]:
        _fail("layer: matrix rows do not match the number of cells")
    genes = _genes(var, gene_key)
    if mat.shape[1] != len(genes):
        _fail("layer: matrix columns do not match its var axis")

    if len(genes) > MAX_GENES:
        _fail("genes: too many genes for the workbench")
    ct = obs[cell_type_key].tolist()
    sel = np.flatnonzero([isinstance(v, str) and v == cell_type for v in ct])
    if sel.size == 0:
        _fail("cell_type: no cells of the requested type")
    sub = obs.iloc[sel]
    if sub[donor].isna().any() or sub[group].isna().any():
        _fail("obs: missing donor or group among selected cells")
    grp = _labels(sub[group], "group")
    levels = set(grp.tolist())
    if not {case, control} <= levels:
        _fail("group: both case and control must be present among selected cells")
    if levels != {case, control}:
        _fail("group: selected cells contain an undeclared level")
    don = _labels(sub[donor], "donor")
    ids = sorted(set(don.tolist()))
    if len(ids) > MAX_DONORS or len(ids) * len(genes) > MAX_ENTRIES:
        _fail("donors: too many donors or matrix entries for the workbench")
    pos = {d: i for i, d in enumerate(ids)}
    donor_idx = np.array([pos[d] for d in don], dtype=np.int64)

    labels: list[str] = []
    cov_vals: list[list[float]] = [[] for _ in ids]
    cov_arrays = [_numeric(sub[c].tolist()) for c in covariates]
    for d in range(len(ids)):
        mask = donor_idx == d
        g = set(grp[mask].tolist())
        if len(g) != 1:
            _fail("donor: group label is inconsistent within a donor")
        labels.append("case" if g.pop() == case else "control")
        for arr in cov_arrays:
            vals = arr[mask]
            if not np.all(vals == vals[0]):
                _fail("covariates: value is inconsistent within a donor")
            cov_vals[d].append(float(vals[0]))

    counts = _sum_by_donor(mat, sel, donor_idx, len(ids))
    if counts.size and int(counts.max()) > MAX_COUNT:
        _fail("counts: pseudobulk value too large")
    if float(counts.sum(axis=0).max(initial=0)) >= 2.0**53:
        _fail("counts: library size too large")

    lines = ["\t".join(["gene", *ids])]
    for g, row in zip(genes, counts, strict=True):
        lines.append("\t".join([g, *map(str, row.tolist())]))
    dl = ["\t".join(["donor", "group", *covariates])]
    for d, name in enumerate(ids):
        dl.append("\t".join([name, labels[d], *(repr(v) for v in cov_vals[d])]))
    per_donor = np.bincount(donor_idx, minlength=len(ids)).tolist()
    cl = ["donor\tcells", *(f"{d}\t{n}" for d, n in zip(ids, per_donor, strict=True))]
    return "\n".join(lines) + "\n", "\n".join(dl) + "\n", "\n".join(cl) + "\n"


def pseudobulk_texts(adata: object, **kwargs: object) -> tuple[str, str]:
    """Return only the counts and donors texts of :func:`pseudobulk_tables`."""
    counts, donors, _ = pseudobulk_tables(adata, **kwargs)  # type: ignore[arg-type]
    return counts, donors
