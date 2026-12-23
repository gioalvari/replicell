from __future__ import annotations

import os
import threading
from pathlib import Path

import h5py
import numpy as np
import pytest

from replicell.workbench.catalog import Catalog


def _frame(grp: h5py.Group, n: int, cols: list[str]) -> None:
    grp.attrs["_index"] = "_index"
    grp.attrs["column-order"] = np.array(cols, dtype=object) if cols else []
    grp.create_dataset("_index", data=np.array([f"s{i}" for i in range(n)], "S"))
    for c in cols:
        grp.create_dataset(c, data=np.zeros(n))


def _write(path: Path, *, sparse: bool = False, n_obs: int = 3, n_vars: int = 4):
    with h5py.File(path, "w") as f:
        _frame(f.create_group("obs"), n_obs, ["donor", "group"])
        _frame(f.create_group("var"), n_vars, ["symbol"])
        if sparse:
            x = f.create_group("X")
            x.attrs["encoding-type"] = "csr_matrix"
            x.attrs["shape"] = np.array([n_obs, n_vars])
            x.create_dataset("data", data=np.ones(2))
            x.create_dataset("indices", data=np.array([0, 1]))
            x.create_dataset("indptr", data=np.array([0, 1, 2] + [2] * (n_obs - 2)))
        else:
            f.create_dataset("X", data=np.zeros((n_obs, n_vars)))
        f.create_group("layers").create_dataset("counts", data=np.ones((3, 4)))
        raw = f.create_group("raw")
        _frame(raw.create_group("var"), 5, [])
        raw.create_dataset("X", data=np.zeros((n_obs, 5)))


def test_disabled() -> None:
    cat = Catalog(None)
    assert not cat.enabled and cat.list_files() == []
    with pytest.raises(ValueError):
        cat.inspect("0" * 32)


def test_list_inspect_dense_and_sparse(tmp_path: Path) -> None:
    _write(tmp_path / "a.h5ad")
    _write(tmp_path / "b.h5ad", sparse=True)
    (tmp_path / "note.txt").write_text("x")
    sub = tmp_path / "sub"
    sub.mkdir()
    _write(sub / "deep.h5ad")
    os.symlink(tmp_path / "a.h5ad", tmp_path / "link.h5ad")
    cat = Catalog(tmp_path)
    files = cat.list_files()
    assert [f["name"] for f in files] == ["a.h5ad", "b.h5ad"]
    assert all(set(f) == {"id", "name", "size"} for f in files)
    assert cat.list_files() == files
    for f in files:
        meta = cat.inspect(f["id"])
        assert meta["n_obs"] == 3 and meta["n_vars"] == 4
        assert meta["obs_keys"] == ["donor", "group"]
        assert [lay["name"] for lay in meta["layers"]] == ["X", "raw.X", "counts"]
        assert meta["layers"][1] == {"name": "raw.X", "n_vars": 5, "var_keys": []}
        assert str(tmp_path) not in repr(meta)
        with cat.open_file(f["id"]) as stream, h5py.File(stream, "r") as h:
            assert h["X"].attrs is not None


def test_stale_and_bad_ids(tmp_path: Path) -> None:
    p = tmp_path / "a.h5ad"
    _write(p)
    cat = Catalog(tmp_path)
    fid = cat.list_files()[0]["id"]
    for bad in ["", "../a.h5ad", str(p), "z" * 32, "0" * 32, 5]:
        with pytest.raises(ValueError):
            cat.inspect(bad)  # type: ignore[arg-type]
    p.unlink()
    _write(p, n_obs=4)
    with pytest.raises(ValueError):
        cat.inspect(fid)
    assert cat.list_files()[0]["id"] != fid


@pytest.mark.parametrize("kind", ["soft", "external", "shape", "garbage"])
def test_rejects_unsafe(tmp_path: Path, kind: str) -> None:
    p = tmp_path / "x.h5ad"
    if kind == "garbage":
        p.write_bytes(b"not hdf5")
    else:
        _write(p)
        with h5py.File(p, "a") as f:
            if kind == "soft":
                f["uns_link"] = h5py.SoftLink("/X")
            elif kind == "external":
                f["ext"] = h5py.ExternalLink("/etc/other.h5", "/")
            else:
                del f["layers/counts"]
                f["layers"].create_dataset("counts", data=np.ones((2, 4)))
    cat = Catalog(tmp_path)
    fid = cat.list_files()[0]["id"]
    with pytest.raises(ValueError) as exc:
        cat.inspect(fid)
    assert str(tmp_path) not in str(exc.value)


def test_rejects_external_storage(tmp_path: Path) -> None:
    p = tmp_path / "x.h5ad"
    _write(p)
    with h5py.File(p, "a") as f:
        f.create_dataset("ext", shape=(4,), dtype="f8", external=[("raw.bin", 0, 32)])
    cat = Catalog(tmp_path)
    with pytest.raises(ValueError):
        cat.inspect(cat.list_files()[0]["id"])


def test_concurrent(tmp_path: Path) -> None:
    _write(tmp_path / "a.h5ad")
    cat = Catalog(tmp_path)
    fid = cat.list_files()[0]["id"]
    errors: list[BaseException] = []

    def work() -> None:
        try:
            for _ in range(5):
                assert cat.list_files()[0]["id"] == fid
                assert cat.inspect(fid)["n_obs"] == 3
        except BaseException as e:  # noqa: BLE001
            errors.append(e)

    threads = [threading.Thread(target=work) for _ in range(6)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert not errors


def test_root_must_be_dir(tmp_path: Path) -> None:
    with pytest.raises(ValueError):
        Catalog(tmp_path / "missing")


def test_inspect_accepts_anndata_written_string_index(tmp_path: Path) -> None:
    """AnnData may store string indices as a nullable group (values + mask)."""
    ad = pytest.importorskip("anndata")
    pd = pytest.importorskip("pandas")
    adata = ad.AnnData(
        X=np.ones((3, 2)),
        obs=pd.DataFrame({"donor": ["a", "b", "c"]}, index=["c1", "c2", "c3"]),
        var=pd.DataFrame(index=["g1", "g2"]),
    )
    adata.write_h5ad(tmp_path / "written.h5ad")
    catalog = Catalog(tmp_path)
    info = catalog.inspect(catalog.list_files()[0]["id"])
    assert (info["n_obs"], info["n_vars"]) == (3, 2)
    assert info["obs_keys"] == ["donor"]
