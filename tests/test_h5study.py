from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ad = pytest.importorskip("anndata")
sparse = pytest.importorskip("scipy.sparse")
h5py = pytest.importorskip("h5py")

from replicell.workbench import h5study  # noqa: E402
from replicell.workbench.h5study import build_study  # noqa: E402

SIG = "gene,direction\ng0,up\n"


def _spec(**kw: object) -> dict[str, object]:
    base: dict[str, object] = {
        "id": "s1",
        "label": "Study 1",
        "layer": "X",
        "gene_key": None,
        "donor": "donor",
        "group": "cond",
        "case": "AD",
        "control": "CT",
        "cell_type_key": "ct",
        "covariates": [],
    }
    base.update(kw)
    return base


def _adata(n_donors: int = 4, paired: bool = False, seed: int = 0) -> ad.AnnData:
    rng = np.random.default_rng(seed)
    rows = []
    for d in range(n_donors):
        conds = ["AD", "CT"] if paired else ["AD" if d % 2 == 0 else "CT"]
        for c in conds:
            for ct in ("mg", "ast"):
                rows += [(f"D{d}", c, ct, 50 + d)] * 3
    obs = pd.DataFrame(rows, columns=["donor", "cond", "ct", "age"])
    obs.index = [f"c{i}" for i in range(len(obs))]
    obs["ct"] = obs["ct"].astype("category")
    counts = rng.poisson(3, size=(len(obs), 5)).astype(np.float32)
    var = pd.DataFrame({"sym": [f"g{i}" for i in range(5)]})
    var.index = [f"ENS{i}" for i in range(5)]
    return ad.AnnData(X=counts, obs=obs, var=var)


def _write(a: ad.AnnData, tmp_path: Path) -> Path:
    p = tmp_path / "s.h5ad"
    a.write_h5ad(p)
    return p


def _build(path: Path, *, paired: bool = False, **kw: object) -> object:
    with path.open("rb") as fh:
        return build_study(
            fh,
            title="T",
            signature=SIG,
            expected="positive",
            cell_type="mg",
            spec=_spec(**kw),
            paired=paired,
        )


def _expected_counts(a: ad.AnnData, key: str) -> pd.DataFrame:
    sub = a[a.obs["ct"] == "mg"]
    x = sub.X.toarray() if sparse.issparse(sub.X) else np.asarray(sub.X)
    df = pd.DataFrame(x, index=sub.obs[key].to_numpy()).groupby(level=0).sum()
    return df.T.astype(np.int64)


def _parse(text: str) -> pd.DataFrame:
    lines = [ln.split("\t") for ln in text.strip().split("\n")]
    return pd.DataFrame(
        [[int(v) for v in r[1:]] for r in lines[1:]],
        index=[r[0] for r in lines[1:]],
        columns=lines[0][1:],
    )


@pytest.mark.parametrize("fmt", ["dense", "csr", "csc"])
def test_unpaired_matches_reference(tmp_path: Path, fmt: str) -> None:
    a = _adata()
    if fmt == "csr":
        a.X = sparse.csr_matrix(a.X)
    elif fmt == "csc":
        a.X = sparse.csc_matrix(a.X)
    st = _build(_write(a, tmp_path), covariates=["age"])
    got = _parse(st._counts)
    exp = _expected_counts(a, "donor")
    assert list(got.columns) == ["D0", "D1", "D2", "D3"]
    assert list(got.index) == list(a.var_names)
    np.testing.assert_array_equal(got.to_numpy(), exp.to_numpy())
    assert st._donors.splitlines()[1] == "D0\tcase\t50.0"
    assert st._signature == SIG and st.cell_type == "mg"


def test_gene_key_and_raw_axis(tmp_path: Path) -> None:
    a = _adata()
    raw = a.copy()
    a = a[:, :3].copy()
    a.raw = raw
    a.X = np.zeros(a.shape, dtype=np.float32) + 0.5  # normalized, wrong axis
    p = _write(a, tmp_path)
    st = _build(p, layer="raw.X", gene_key="sym")
    got = _parse(st._counts)
    assert list(got.index) == [f"g{i}" for i in range(5)]
    np.testing.assert_array_equal(got.to_numpy(), _expected_counts(raw, "donor"))
    with pytest.raises(ValueError, match="whole raw counts"):
        _build(p)


def test_named_layer_vs_normalized_x(tmp_path: Path) -> None:
    a = _adata()
    a.layers["counts"] = sparse.csr_matrix(a.X)
    a.X = a.X / 7.0
    p = _write(a, tmp_path)
    st = _build(p, layer="counts")
    np.testing.assert_array_equal(
        _parse(st._counts).to_numpy(), _expected_counts(_adata(), "donor")
    )
    with pytest.raises(ValueError, match="whole raw counts"):
        _build(p)
    with pytest.raises(ValueError, match="layer"):
        _build(p, layer="missing")


def test_paired_aggregation(tmp_path: Path) -> None:
    a = _adata(n_donors=6, paired=True)
    a.X = sparse.csr_matrix(a.X)
    st = _build(_write(a, tmp_path), paired=True)
    got = _parse(st._counts)
    exp_cols = [f"p{i:04d}_{c}" for i in range(1, 7) for c in ("case", "control")]
    assert list(got.columns) == exp_cols
    sub = a[(a.obs["ct"] == "mg") & (a.obs["donor"] == "D0") & (a.obs["cond"] == "CT")]
    np.testing.assert_array_equal(
        got["p0001_control"].to_numpy(), np.asarray(sub.X.sum(axis=0)).ravel()
    )
    assert "D0" not in st._counts + st._donors
    donors = st._donors.splitlines()
    assert donors[1] == "p0001_case\tcase" and donors[2] == "p0001_control\tcontrol"


def test_paired_rejections(tmp_path: Path) -> None:
    a = _adata(n_donors=6, paired=True)
    keep = ~((a.obs["donor"] == "D3") & (a.obs["cond"] == "CT"))
    p = _write(a[keep].copy(), tmp_path)
    with pytest.raises(ValueError, match="both case and control"):
        _build(p, paired=True)
    p2 = _write(_adata(n_donors=5, paired=True), tmp_path)
    with pytest.raises(ValueError, match="between 6 and 100"):
        _build(p2, paired=True)
    with pytest.raises(ValueError, match="covariates"):
        _build(p2, paired=True, covariates=["age"])


def test_third_group_and_missing(tmp_path: Path) -> None:
    a = _adata(n_donors=6, paired=True)
    a.obs.loc[a.obs.index[0], "cond"] = "OTHER"
    p = _write(a, tmp_path)
    with pytest.raises(ValueError, match="undeclared"):
        _build(p, paired=True)
    with pytest.raises(ValueError, match="undeclared|inconsistent"):
        _build(p)


def test_invalid_spec_and_stream(tmp_path: Path) -> None:
    p = _write(_adata(), tmp_path)
    for bad in (
        {"donor": "a/b"},
        {"covariates": "age"},
        {"covariates": ["_ct"]},
        {"donor": "nope"},
        {"gene_key": "nope"},
    ):
        with pytest.raises(ValueError):
            _build(p, **bad)
    spec = _spec()
    del spec["id"]
    with p.open("rb") as fh, pytest.raises(ValueError, match="spec"):
        build_study(
            fh,
            title="T",
            signature=SIG,
            expected="positive",
            cell_type="mg",
            spec=spec,
            paired=False,
        )
    junk = tmp_path / "j.h5ad"
    junk.write_bytes(b"not hdf5")
    with pytest.raises(ValueError) as ei:
        _build(junk)
    assert str(tmp_path) not in str(ei.value)
    with pytest.raises(ValueError, match="no cells"), p.open("rb") as fh:
        build_study(
            fh,
            title="T",
            signature=SIG,
            expected="positive",
            cell_type="zz",
            spec=_spec(),
            paired=False,
        )


def test_corrupt_sparse_indices(tmp_path: Path) -> None:
    a = _adata()
    a.X = sparse.csr_matrix(a.X)
    p = _write(a, tmp_path)
    with h5py.File(p, "r+") as f:
        idx = f["X/indices"][()]
        idx[0] = 99
        f["X/indices"][...] = idx
    with pytest.raises(ValueError, match="out of range"):
        _build(p)


def test_limits_checked_before_read(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    a = _adata()
    p = _write(a, tmp_path)
    monkeypatch.setattr(h5study, "MAX_DENSE_BYTES", 10)
    with pytest.raises(ValueError, match="dense matrix too large"):
        _build(p)
    a.X = sparse.csr_matrix(a.X)
    p2 = tmp_path / "sp.h5ad"
    a.write_h5ad(p2)
    monkeypatch.setattr(h5study, "MAX_NNZ", 3)
    with pytest.raises(ValueError, match="too many stored"):
        _build(p2)
    monkeypatch.setattr(h5study, "MAX_NNZ", 10**9)
    monkeypatch.setattr(h5study, "MAX_SPARSE_BYTES", 100)
    with pytest.raises(ValueError, match="memory budget"):
        _build(p2)


def test_mixed_donor_types_rejected() -> None:
    donors = np.array(["a", 1, "b", "b"], dtype=object)
    groups = np.array(["AD", "CT", "AD", "CT"], dtype=object)
    with pytest.raises(ValueError, match="mixed"):
        h5study._pair_ids(donors, groups, np.arange(4), "AD", "CT")


def _set_obs_names(p: Path, names: list[str]) -> None:
    with h5py.File(p, "r+") as f:
        key = f["obs"].attrs["_index"]
        del f["obs"][key]
        f["obs"].create_dataset(
            key, data=np.array(names, dtype=object), dtype=h5py.string_dtype()
        )


def test_duplicate_obs_names_rejected(tmp_path: Path) -> None:
    a = _adata()
    p = _write(a, tmp_path)
    names = list(a.obs_names)
    names[-1] = names[0]  # different donors, same cell name
    assert a.obs["donor"].iloc[-1] != a.obs["donor"].iloc[0]
    _set_obs_names(p, names)
    with pytest.raises(ValueError, match="duplicate") as ei:
        _build(p)
    assert names[0] not in str(ei.value)


@pytest.mark.parametrize("bad", ["", "  "])
def test_blank_obs_names_rejected(tmp_path: Path, bad: str) -> None:
    a = _adata()
    p = _write(a, tmp_path)
    names = list(a.obs_names)
    names[3] = bad
    _set_obs_names(p, names)
    with pytest.raises(ValueError, match="nonblank"):
        _build(p)


def test_obs_names_wrong_length_rejected(tmp_path: Path) -> None:
    a = _adata()
    p = _write(a, tmp_path)
    _set_obs_names(p, list(a.obs_names)[:-1])
    with pytest.raises(ValueError, match="obs names"):
        _build(p)


def test_identical_labels_not_collapsed(tmp_path: Path) -> None:
    a = _adata()
    a.X = sparse.csr_matrix(np.ones(a.shape, dtype=np.float32))
    st = _build(_write(a, tmp_path))
    got = _parse(st._counts)
    n_mg = int((a.obs["ct"] == "mg").sum())
    assert int(got.to_numpy().sum()) == n_mg * a.n_vars
    assert (got.to_numpy() == 3).all()


def test_sparse_pointer_guard_unsigned() -> None:
    m = sparse.csr_matrix(np.ones((2, 2)))
    m.indptr = np.array([0, 3, 2], dtype=np.uint64)
    m.indices = np.array([0, 1], dtype=np.int32)
    with pytest.raises(ValueError, match="pointers"):
        h5study._validate_sparse(m, "csr_matrix", (2, 2))
