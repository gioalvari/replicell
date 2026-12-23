"""Build a :class:`~replicell.sdk.Study` from a selected subset of an H5AD stream.

Only the requested elements are read from the HDF5 file (via ``h5py`` and
``anndata.io.read_elem``): the ``obs`` columns named in ``spec``, the gene
names of the chosen matrix axis and that single matrix. Everything else (other
layers, ``obsm``, ``uns``...) is never touched. The result is passed to the
validated :func:`replicell.anndata_input.pseudobulk_tables` and only the
aggregated texts are kept.

Limits (checked from HDF5 metadata BEFORE any data is read, which also bounds
decompression since only declared logical sizes are accepted):

- cells <= ``MAX_CELLS`` (5M); genes <= workbench ``MAX_GENES``;
- sparse CSR/CSC: stored values <= ``MAX_NNZ`` (800M); estimated peak memory
  ``nnz * (data+index itemsize) + 40 B/nnz`` (COO copy and int64 scatter)
  <= ``MAX_SPARSE_BYTES`` (40 GB). A 99k x 26,936 matrix with 337M float32
  values needs roughly 16 GB. Sparse matrices are never densified;
- dense matrices: <= ``MAX_DENSE_BYTES`` (2 GiB) in memory;
- every ``obs``/``var`` element read <= ``MAX_ELEM_BYTES`` (1 GiB) stored.

Error messages never contain file paths, IDs or data values.
"""

from __future__ import annotations

from typing import IO, Any

import numpy as np

from replicell.anndata_input import pseudobulk_tables
from replicell.sdk import Study
from replicell.workbench.inputs import MAX_GENES

__all__ = ["build_study"]

MAX_CELLS = 5_000_000
MAX_NNZ = 800_000_000
MAX_SPARSE_BYTES = 40 * 10**9
MAX_DENSE_BYTES = 2 * 2**30
MAX_ELEM_BYTES = 2**30
MIN_PAIRS = 6
MAX_PAIRS = 100
_SPARSE_WORK_PER_NNZ = 40
SPEC_KEYS = frozenset(
    {
        "id",
        "label",
        "layer",
        "gene_key",
        "donor",
        "group",
        "case",
        "control",
        "cell_type_key",
        "covariates",
    }
)


def _fail(msg: str) -> None:
    raise ValueError(msg)


def _name(value: object, what: str) -> str:
    if (
        not isinstance(value, str)
        or not value
        or len(value) > 200
        or "/" in value
        or not value.isprintable()
        or value in (".", "..")
    ):
        _fail(f"{what}: must be a plain non-empty name")
    return value  # type: ignore[return-value]


def _check_spec(spec: object) -> dict[str, Any]:
    if not isinstance(spec, dict) or set(spec) != SPEC_KEYS:
        _fail("spec: must contain exactly the documented keys")
    for k in ("id", "label", "case", "control"):
        if not isinstance(spec[k], str) or not spec[k]:
            _fail(f"spec.{k}: must be a non-empty string")
    layer = spec["layer"]
    if layer not in ("X", "raw.X"):
        _name(layer, "spec.layer")
    for k in ("donor", "group", "cell_type_key"):
        _name(spec[k], f"spec.{k}")
    if spec["gene_key"] is not None:
        _name(spec["gene_key"], "spec.gene_key")
    covs = spec["covariates"]
    if not isinstance(covs, list):
        _fail("spec.covariates: must be a list of names")
    for c in covs:
        _name(c, "spec.covariates")
        if c.startswith("_"):
            _fail("spec.covariates: names must not start with '_'")
    return spec


def _dset_bytes(node: Any) -> int:  # noqa: ANN401 - h5py node
    import h5py

    if isinstance(node, h5py.Dataset):
        return int(node.size) * max(int(node.dtype.itemsize), 1)
    if isinstance(node, h5py.Group):
        return sum(_dset_bytes(node[k]) for k in node)
    _fail("h5ad: unsupported element")
    return 0


def _read_column(group: Any, key: str, n: int, what: str) -> np.ndarray:  # noqa: ANN401
    from anndata.io import read_elem

    order = [str(c) for c in np.asarray(group.attrs.get("column-order", []))]
    index_key = group.attrs.get("_index")
    if key not in order and key != index_key:
        _fail(f"{what}: column not found")
    if key not in group:
        _fail(f"{what}: column not found")
    elem = group[key]
    if _dset_bytes(elem) > MAX_ELEM_BYTES:
        _fail(f"{what}: element too large")
    values = read_elem(elem)
    arr = np.asarray(values.to_numpy() if hasattr(values, "to_numpy") else values)
    if arr.ndim != 1 or arr.shape[0] != n:
        _fail(f"{what}: wrong length")
    return arr


def _check_obs_names(obs_g: Any, n: int) -> None:  # noqa: ANN401
    """Require the file's obs index: right length, text, nonblank, unique."""
    key = obs_g.attrs.get("_index")
    if not isinstance(key, str) or key not in obs_g:
        _fail("obs names: index not found")
    names = _read_column(obs_g, key, n, "obs names").tolist()
    if not all(isinstance(v, str) and v.strip() for v in names):
        _fail("obs names: must be nonblank text")
    if len(set(names)) != len(names):
        _fail("obs names: duplicate cell names")


def _matrix_node(f: Any, layer: str) -> tuple[Any, Any]:  # noqa: ANN401
    if layer == "X":
        node_path, var_path = "X", "var"
    elif layer == "raw.X":
        node_path, var_path = "raw/X", "raw/var"
    else:
        if "layers" not in f or layer not in f["layers"]:
            _fail("layer: named layer not found")
        node_path, var_path = f"layers/{layer}", "var"
    if node_path not in f or var_path not in f:
        _fail("layer: matrix or its var axis not found")
    return f[node_path], f[var_path]


def _check_matrix(node: Any) -> tuple[str, tuple[int, int]]:  # noqa: ANN401
    import h5py

    enc = node.attrs.get("encoding-type")
    if isinstance(node, h5py.Dataset):
        if enc not in (None, "array") or node.ndim != 2:
            _fail("layer: unsupported dense matrix encoding")
        if node.dtype.kind not in "biuf":
            _fail("counts: matrix must be numeric")
        shape = (int(node.shape[0]), int(node.shape[1]))
        if shape[0] * shape[1] * 8 > MAX_DENSE_BYTES:
            _fail("layer: dense matrix too large; store counts as sparse")
        return "dense", shape
    if enc not in ("csr_matrix", "csc_matrix"):
        _fail("layer: unsupported matrix encoding")
    for k in ("data", "indices", "indptr"):
        if k not in node or not isinstance(node[k], h5py.Dataset) or node[k].ndim != 1:
            _fail("layer: malformed sparse matrix")
    shape_attr = np.asarray(node.attrs.get("shape", []))
    if shape_attr.shape != (2,) or shape_attr.dtype.kind not in "iu":
        _fail("layer: malformed sparse shape")
    shape = (int(shape_attr[0]), int(shape_attr[1]))
    if min(shape) < 0:
        _fail("layer: malformed sparse shape")
    data, idx, ptr = node["data"], node["indices"], node["indptr"]
    nnz = int(data.shape[0])
    if data.dtype.kind not in "biuf" or data.dtype.itemsize > 8:
        _fail("counts: matrix must be numeric")
    if idx.dtype.kind not in "iu" or ptr.dtype.kind not in "iu":
        _fail("layer: sparse indices must be integers")
    major = shape[0] if enc == "csr_matrix" else shape[1]
    if int(idx.shape[0]) != nnz or int(ptr.shape[0]) != major + 1:
        _fail("layer: malformed sparse matrix")
    if nnz > MAX_NNZ:
        _fail("layer: too many stored values")
    per = data.dtype.itemsize + idx.dtype.itemsize + _SPARSE_WORK_PER_NNZ
    if nnz * per + (major + 1) * ptr.dtype.itemsize > MAX_SPARSE_BYTES:
        _fail("layer: sparse matrix exceeds the memory budget")
    return enc, shape


def _validate_sparse(mat: Any, kind: str, shape: tuple[int, int]) -> None:  # noqa: ANN401
    minor = shape[1] if kind == "csr_matrix" else shape[0]
    ptr = np.asarray(mat.indptr)
    idx = np.asarray(mat.indices)
    if ptr[0] != 0 or ptr[-1] != idx.shape[0] or np.any(ptr[1:] < ptr[:-1]):
        _fail("layer: invalid sparse index pointers")
    if idx.size and (int(idx.min()) < 0 or int(idx.max()) >= minor):
        _fail("layer: sparse indices out of range")


def _read_matrix(node: Any) -> tuple[Any, tuple[int, int]]:  # noqa: ANN401
    from anndata.io import read_elem
    from scipy import sparse

    kind, shape = _check_matrix(node)
    if kind == "dense":
        mat = np.asarray(node[()])
    else:
        mat = read_elem(node)
        if not sparse.issparse(mat) or tuple(mat.shape) != shape:
            _fail("layer: malformed sparse matrix")
        _validate_sparse(mat, kind, shape)
    return mat, shape


def _str_labels(values: np.ndarray, what: str) -> list[str]:
    out: list[str] = []
    for v in values.tolist():
        if v is None or (isinstance(v, float) and v != v):
            _fail(f"{what}: missing values among selected cells")
        out.append(v)
    if len({type(v) for v in out}) > 1:
        _fail(f"{what}: mixed value types")
    return [str(v) for v in out]


def _pair_ids(
    donors: np.ndarray, groups: np.ndarray, sel: np.ndarray, case: str, control: str
) -> np.ndarray:
    """Return per-cell generated IDs ``pNNNN_case``/``pNNNN_control``."""
    d = _str_labels(donors[sel], "donor")
    g = _str_labels(groups[sel], "group")
    if not set(g) <= {case, control}:
        _fail("group: selected cells contain an undeclared level")
    seen: dict[str, set[str]] = {}
    for dn, gr in zip(d, g, strict=True):
        seen.setdefault(dn, set()).add(gr)
    if any(len(s) != 2 for s in seen.values()):
        _fail("paired: every donor needs both case and control cells")
    if not MIN_PAIRS <= len(seen) <= MAX_PAIRS:
        _fail("paired: number of complete donors must be between 6 and 100")
    num = {dn: i + 1 for i, dn in enumerate(sorted(seen))}
    out = np.empty(donors.shape[0], dtype=object)
    out[:] = ""
    for pos, dn, gr in zip(sel.tolist(), d, g, strict=True):
        out[pos] = f"p{num[dn]:04d}_{'case' if gr == case else 'control'}"
    return out


def build_study(
    stream: IO[bytes],
    *,
    title: str,
    signature: str,
    expected: str,
    cell_type: str,
    spec: dict[str, object],
    paired: bool,
) -> Study:
    """Pseudobulk one cell type of an H5AD stream into a :class:`Study`.

    Parameters
    ----------
    stream : binary file object
        Open, seekable H5AD stream; the caller closes it.
    title, signature, expected : str
        Study title, shared signature CSV/TSV text, ``positive``/``negative``.
    cell_type : str
        Exact value of ``obs[spec["cell_type_key"]]`` to select.
    spec : dict
        Keys ``id, label, layer, gene_key, donor, group, case, control,
        cell_type_key, covariates``.
    paired : bool
        If True, each donor must have case and control cells; donors are
        replaced by generated IDs ``p0001_case``/``p0001_control``...

    Returns
    -------
    Study
        Aggregated study only (no cell-level data retained).

    Raises
    ------
    ValueError
        On invalid input; messages contain no paths, IDs or values.
    """
    import anndata as ad
    import h5py
    import pandas as pd

    if not isinstance(paired, bool):
        _fail("paired: must be a boolean")
    for k, v in (("title", title), ("signature", signature), ("cell_type", cell_type)):
        if not isinstance(v, str) or not v:
            _fail(f"{k}: must be a non-empty string")
    sp = _check_spec(spec)
    if paired and sp["covariates"]:
        _fail("paired: covariates are not supported")
    for attr in ("read", "seek", "tell"):
        if not hasattr(stream, attr):
            _fail("stream: must be an open seekable binary file")
    try:
        f = h5py.File(stream, "r")
    except Exception as exc:
        raise ValueError("h5ad: could not open the stream as HDF5") from exc
    try:
        with f:
            if "obs" not in f:
                _fail("h5ad: missing obs")
            node, var_group = _matrix_node(f, sp["layer"])
            _, shape = _check_matrix(node)
            n_cells, n_genes = shape
            if n_cells > MAX_CELLS:
                _fail("h5ad: too many cells")
            if n_genes > MAX_GENES:
                _fail("genes: too many genes for the workbench")
            obs_g = f["obs"]
            _check_obs_names(obs_g, n_cells)
            ct = _read_column(obs_g, sp["cell_type_key"], n_cells, "cell_type_key")
            sel = np.flatnonzero(
                [isinstance(v, str) and v == cell_type for v in ct.tolist()]
            )
            if sel.size == 0:
                _fail("cell_type: no cells of the requested type")
            donors = _read_column(obs_g, sp["donor"], n_cells, "donor")
            groups = _read_column(obs_g, sp["group"], n_cells, "group")
            covs = {
                c: _read_column(obs_g, c, n_cells, "covariates")
                for c in sp["covariates"]
            }
            gk = sp["gene_key"]
            if gk is None:
                gk = var_group.attrs.get("_index")
                if not isinstance(gk, str):
                    _fail("genes: var index not found")
            genes = _read_column(var_group, gk, n_genes, "gene_key")
            if not all(isinstance(g, str) for g in genes.tolist()):
                _fail("genes: names must be text")
            mat, _ = _read_matrix(node)
    except ValueError:
        raise
    except Exception as exc:
        raise ValueError("h5ad: could not read the requested elements") from exc

    case, control = sp["case"], sp["control"]
    donor_col = _pair_ids(donors, groups, sel, case, control) if paired else donors
    # obs names were validated in the file; pseudonyms keep IDs out of memory.
    index = pd.Index([str(i) for i in range(n_cells)])
    obs = pd.DataFrame(
        {"_ct": ct, "_donor": donor_col, "_group": groups, **covs}, index=index
    )
    var = pd.DataFrame({"_gene": genes}, index=[str(i) for i in range(n_genes)])
    adata = ad.AnnData(X=mat, obs=obs, var=var)
    del mat
    counts, donor_tsv, cells = pseudobulk_tables(
        adata,
        cell_type=cell_type,
        donor="_donor",
        group="_group",
        cell_type_key="_ct",
        case=case,
        control=control,
        layer="X",
        covariates=tuple(sp["covariates"]),
        gene_key="_gene",
    )
    return Study(
        title=title,
        cell_type=cell_type,
        expected=expected,
        _counts=counts,
        _donors=donor_tsv,
        _signature=signature,
        _cells=cells,
    )
