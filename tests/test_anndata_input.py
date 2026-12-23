"""Synthetic tests for replicell.anndata_input (no real data)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

ad = pytest.importorskip("anndata")
pd = pytest.importorskip("pandas")
sparse = pytest.importorskip("scipy.sparse")

from replicell.anndata_input import pseudobulk_texts  # noqa: E402
from replicell.workbench import inputs as wi  # noqa: E402

N_DONORS = 10
CELLS = 6
GENES = [f"G{i}" for i in range(120)]
KW = dict(
    cell_type="T",
    donor="donor",
    group="disease",
    cell_type_key="ct",
    case="sick",
    control="healthy",
    layer="X",
)


def _adata(fmt: str = "csr") -> ad.AnnData:
    rng = np.random.default_rng(0)
    rows = []
    for d in range(N_DONORS):
        for c in range(CELLS):
            rows.append(
                {
                    "donor": f"secret-{d:02d}",
                    "disease": "sick" if d < 5 else "healthy",
                    "ct": "T" if c < 4 else "B",
                    "age": 30.0 + d,
                }
            )
    obs = pd.DataFrame(rows, index=[f"cell{i}" for i in range(len(rows))])
    x = rng.integers(0, 6, (len(rows), len(GENES))).astype(np.float32)
    mat = {"csr": sparse.csr_matrix, "csc": sparse.csc_matrix, "dense": np.asarray}[
        fmt
    ](x)
    a = ad.AnnData(X=mat, obs=obs, var=pd.DataFrame(index=GENES))
    a.var["symbol"] = [f"S{g}" for g in GENES]
    return a


def _expected(a: ad.AnnData) -> dict[str, np.ndarray]:
    x = a.X.toarray() if sparse.issparse(a.X) else np.asarray(a.X)
    out = {}
    for d in sorted(set(a.obs["donor"])):
        m = ((a.obs["donor"] == d) & (a.obs["ct"] == "T")).to_numpy()
        out[d] = x[m].sum(axis=0).astype(np.int64)
    return out


def _parse(counts: str) -> tuple[list[str], dict[str, np.ndarray]]:
    lines = [ln.split("\t") for ln in counts.strip().split("\n")]
    donors = lines[0][1:]
    mat = np.array([[int(v) for v in r[1:]] for r in lines[1:]])
    return [r[0] for r in lines[1:]], {d: mat[:, i] for i, d in enumerate(donors)}


@pytest.mark.parametrize("fmt", ["csr", "csc", "dense"])
def test_sum_per_donor_matches(fmt: str) -> None:
    a = _adata(fmt)
    counts, donors = pseudobulk_texts(a, covariates=["age"], **KW)
    genes, got = _parse(counts)
    assert genes == GENES
    exp = _expected(a)
    assert list(got) == sorted(exp)
    for d in exp:
        np.testing.assert_array_equal(got[d], exp[d])
    assert donors.splitlines()[0] == "donor\tgroup\tage"
    assert donors.splitlines()[1] == "secret-00\tcase\t30.0"


def test_prepare_integration_and_deterministic() -> None:
    a = _adata()
    c1, d1 = pseudobulk_texts(a, covariates=["age"], **KW)
    c2, d2 = pseudobulk_texts(a.copy(), covariates=["age"], **KW)
    assert (c1, d1) == (c2, d2)
    sig = "gene\tdirection\nG0\tup\nG1\tup\nG2\tdown\n"
    p = wi.prepare(
        {
            "counts": c1,
            "donors": d1,
            "signature": sig,
            "title": "Synthetic",
            "cell_type": "T",
            "expected": "positive",
        }
    )
    assert p.audit is not None


def test_gene_key_and_raw_with_differing_axis() -> None:
    a = _adata()
    a.raw = a  # raw has all 120 genes
    b = a[:, GENES[:50]].copy()  # X now has fewer genes than raw
    assert b.raw.shape[1] == 120 and b.shape[1] == 50
    counts, _ = pseudobulk_texts(b, **{**KW, "layer": "raw.X"})
    assert _parse(counts)[0] == GENES
    counts, _ = pseudobulk_texts(b, **{**KW, "layer": "raw.X", "gene_key": "symbol"})
    assert _parse(counts)[0] == [f"S{g}" for g in GENES]
    counts, _ = pseudobulk_texts(b, **KW)
    assert len(_parse(counts)[0]) == 50


def test_named_layer_and_no_fallback() -> None:
    a = _adata()
    a.layers["counts"] = a.X.copy()
    a.X = a.X.multiply(0.5).tocsr()  # normalized-looking X
    pseudobulk_texts(a, **{**KW, "layer": "counts"})
    with pytest.raises(ValueError, match="whole"):
        pseudobulk_texts(a, **KW)
    with pytest.raises(ValueError, match="layer"):
        pseudobulk_texts(a, **{**KW, "layer": "missing"})
    with pytest.raises(ValueError, match="raw"):
        pseudobulk_texts(a, **{**KW, "layer": "raw.X"})


def test_h5ad_roundtrip_no_write(tmp_path: Path) -> None:
    a = _adata()
    path = tmp_path / "x.h5ad"
    a.write_h5ad(path)
    before = path.read_bytes()
    assert pseudobulk_texts(path, **KW) == pseudobulk_texts(a, **KW)
    assert pseudobulk_texts(str(path), **KW) == pseudobulk_texts(a, **KW)
    assert path.read_bytes() == before
    with pytest.raises(ValueError, match="path"):
        pseudobulk_texts(tmp_path / "nope.h5ad", **KW)


def test_sparse_duplicates_summed_and_checked() -> None:
    a = _adata()
    x = a.X.tocoo()
    # duplicate (0.5, 0.5) entries on one cell sum to a whole count
    r = np.concatenate([x.row, [0, 0]])
    c = np.concatenate([x.col, [119, 119]])
    v = np.concatenate([x.data, [0.5, 0.5]])
    a.X = sparse.csr_matrix((v, (r, c)), shape=x.shape)
    a.X.has_canonical_format = False
    pseudobulk_texts(a, **KW)
    a.X = sparse.csr_matrix(
        (np.array([0.5, 0.25]), np.array([0, 0]), np.array([0, 2] + [2] * 59)),
        shape=x.shape,
    )
    with pytest.raises(ValueError, match="whole"):
        pseudobulk_texts(a, **KW)


@pytest.mark.parametrize(
    ("value", "msg"), [(np.nan, "finite"), (-1.0, "nonnegative"), (1.5, "whole")]
)
def test_bad_values(value: float, msg: str) -> None:
    a = _adata("dense")
    a.X[0, 0] = value
    with pytest.raises(ValueError, match=msg):
        pseudobulk_texts(a, **KW)


def test_overflow() -> None:
    a = _adata("dense")
    a.X = a.X.astype(np.float64)
    a.X[0, 0] = 10.0**13
    with pytest.raises(ValueError, match="too large"):
        pseudobulk_texts(a, **KW)
    a.X[0, 0] = 10.0**12
    for i in range(1, 4):
        a.X[i, 0] = 10.0**12
    with pytest.raises(ValueError, match="too large"):
        pseudobulk_texts(a, **KW)


def test_label_and_key_errors_hide_ids() -> None:
    a = _adata()
    a.obs.loc["cell0", "disease"] = "other"
    with pytest.raises(ValueError, match="level") as e:
        pseudobulk_texts(a, **KW)
    assert "secret" not in str(e.value) and "other" not in str(e.value)
    b = _adata()
    b.obs.loc["cell1", "disease"] = "healthy"
    with pytest.raises(ValueError, match="inconsistent") as e:
        pseudobulk_texts(b, **KW)
    assert "secret" not in str(e.value)
    c = _adata()
    c.obs.loc["cell1", "age"] = 99.0
    with pytest.raises(ValueError, match="inconsistent"):
        pseudobulk_texts(c, covariates=["age"], **KW)
    c.obs["age"] = "x"
    with pytest.raises(ValueError, match="numeric"):
        pseudobulk_texts(c, covariates=["age"], **KW)
    for key in ("donor", "group", "cell_type_key"):
        with pytest.raises(ValueError, match="missing"):
            pseudobulk_texts(_adata(), **{**KW, key: "nokey"})
    with pytest.raises(ValueError, match="gene_key"):
        pseudobulk_texts(_adata(), **{**KW, "gene_key": "nokey"})
    with pytest.raises(ValueError, match="no cells"):
        pseudobulk_texts(_adata(), **{**KW, "cell_type": "t"})


def test_extra_group_outside_population_is_ok_and_missing_level_rejected() -> None:
    a = _adata()
    a.obs["disease"] = a.obs["disease"].astype(object)
    a.obs.loc[a.obs["ct"] == "B", "disease"] = "other"
    pseudobulk_texts(a, **KW)
    with pytest.raises(ValueError, match="both"):
        pseudobulk_texts(a, **{**KW, "control": "absent"})


def test_duplicate_obs_names_rejected() -> None:
    a = _adata()
    a.obs_names = ["same"] * a.n_obs
    with pytest.raises(ValueError, match="unique"):
        pseudobulk_texts(a, **KW)


def _raw_csr(a: ad.AnnData, extra: list[tuple[int, int, float]], dtype: type) -> None:
    """Append stored entries without canonicalising (duplicates kept, unsorted)."""
    x = a.X.tocoo()
    r = np.concatenate([x.row, [e[0] for e in extra]]).astype(np.int64)
    c = np.concatenate([x.col, [e[1] for e in extra]]).astype(np.int64)
    v = np.concatenate([x.data, [e[2] for e in extra]]).astype(dtype)
    order = np.lexsort((-c, r))  # rows grouped, columns descending (unsorted)
    r, c, v = r[order], c[order], v[order]
    indptr = np.searchsorted(r, np.arange(x.shape[0] + 1))
    m = sparse.csr_matrix((v, c, indptr), shape=x.shape)
    m.has_canonical_format = False
    m.has_sorted_indices = False
    a.X = m


def test_uint8_duplicates_do_not_wrap() -> None:
    a = _adata()
    exp = _expected(a)
    a.X = sparse.csr_matrix(a.X.astype(np.uint8))
    _raw_csr(a, [(0, 119, 200.0), (0, 119, 200.0)], np.uint8)
    counts, _ = pseudobulk_texts(a, **KW)
    rows = {ln.split("\t")[0]: ln.split("\t")[1:] for ln in counts.splitlines()}
    assert int(rows["G119"][0]) == int(exp["secret-00"][119]) + 400
    assert a.X.dtype == np.uint8 and not a.X.has_canonical_format  # untouched


def test_unsorted_valid_entries_match_dense() -> None:
    a = _adata()
    exp = _expected(a)
    _raw_csr(a, [], np.float32)
    counts, _ = pseudobulk_texts(a, **KW)
    first = [int(ln.split("\t")[1]) for ln in counts.splitlines()[1:]]
    assert first == exp["secret-00"].tolist()


@pytest.mark.parametrize(
    ("extra", "msg"),
    [
        ([(0, 5, -1.0), (0, 5, 2.0)], "nonnegative"),
        ([(0, 5, 0.5), (0, 5, 0.5)], "whole"),
    ],
)
def test_hidden_invalid_duplicates_rejected(
    extra: list[tuple[int, int, float]], msg: str
) -> None:
    a = _adata()
    _raw_csr(a, extra, np.float64)
    with pytest.raises(ValueError, match=msg):
        pseudobulk_texts(a, **KW)


def test_workbench_limits(monkeypatch: pytest.MonkeyPatch) -> None:
    import replicell.anndata_input as mod

    monkeypatch.setattr(mod, "MAX_DONORS", 5)
    with pytest.raises(ValueError, match="too many"):
        pseudobulk_texts(_adata(), **KW)
    monkeypatch.setattr(mod, "MAX_DONORS", 200)
    monkeypatch.setattr(mod, "MAX_ENTRIES", 10 * len(GENES) - 1)
    with pytest.raises(ValueError, match="too many"):
        pseudobulk_texts(_adata(), **KW)
    monkeypatch.setattr(mod, "MAX_GENES", len(GENES) - 1)
    with pytest.raises(ValueError, match="too many genes"):
        pseudobulk_texts(_adata(), **KW)


@pytest.mark.parametrize("bad", ["sec\tret", "sec\nret"])
def test_unsafe_donor_text_rejected(bad: str) -> None:
    a = _adata()
    a.obs["donor"] = a.obs["donor"].astype(object)
    a.obs.loc["cell0", "donor"] = bad
    with pytest.raises(ValueError, match="tabs") as e:
        pseudobulk_texts(a, **KW)
    assert "sec" not in str(e.value)


def test_mixed_donor_types_not_merged() -> None:
    a = _adata()
    a.obs["donor"] = a.obs["donor"].astype(object)
    a.obs.loc[a.obs["donor"] == "secret-00", "donor"] = 7
    a.obs.loc[a.obs["donor"] == "secret-01", "donor"] = "7"
    with pytest.raises(ValueError, match="mixed"):
        pseudobulk_texts(a, **KW)


@pytest.mark.parametrize("bad", ["age", b"age", ["ag\te"], [1]])
def test_covariates_validated_before_tuple(bad: object) -> None:
    with pytest.raises(ValueError, match="covariates"):
        pseudobulk_texts(_adata(), covariates=bad, **KW)  # type: ignore[arg-type]
