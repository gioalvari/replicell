"""Tests for replicell.pseudobulk with synthetic H5AD-like HDF5 files."""

from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np
import pytest

from replicell.pseudobulk import aggregate_counts

GENES = ["ENSG_A", "ENSG_B", "ENSG_C"]


def _dense() -> np.ndarray:
    # 6 cells x 3 genes, every cell has at least one positive count
    return np.array(
        [
            [1, 0, 2],
            [0, 3, 0],
            [4, 0, 0],
            [0, 2, 0],
            [0, 5, 6],
            [7, 0, 1],
        ],
        dtype=np.float32,
    )


def _write(
    path: Path,
    dense: np.ndarray | None = None,
    *,
    genes: list[str] | None = None,
    data: np.ndarray | None = None,
    indices: np.ndarray | None = None,
    indptr: np.ndarray | None = None,
    shape: tuple[int, int] | None = None,
) -> Path:
    dense = _dense() if dense is None else dense
    genes = GENES if genes is None else genes
    d, ix, ip = [], [], [0]
    for row in dense:
        nz = np.nonzero(row)[0]
        ix.extend(nz.tolist())
        d.extend(row[nz].tolist())
        ip.append(len(ix))
    with h5py.File(path, "w") as f:
        x = f.create_group("raw/X")
        x.attrs["encoding-type"] = "csr_matrix"
        x.attrs["shape"] = np.array(shape or dense.shape)
        x["data"] = np.asarray(d, dtype=np.float32) if data is None else data
        x["indices"] = np.asarray(ix, dtype=np.int32) if indices is None else indices
        x["indptr"] = np.asarray(ip, dtype=np.int64) if indptr is None else indptr
        var = f["raw"].create_group("var")
        var.attrs["_index"] = "_index"
        var["_index"] = np.array(genes, dtype=h5py.string_dtype())
    return path


def _run(path: Path, groups: list[int], n: int, chunk: int = 1024):  # noqa: ANN202
    with h5py.File(path, "r") as f:
        return aggregate_counts(f, np.array(groups), n, chunk_size=chunk)


def test_orientation_interleaved_and_pd_exclusion(tmp_path: Path) -> None:
    p = _write(tmp_path / "a.h5ad")
    groups = [0, 1, 0, -1, 1, 0]
    ids, m = _run(p, groups, 2)
    assert ids == GENES
    assert m.dtype == np.int64 and m.shape == (3, 2)
    dense = _dense().astype(np.int64)
    g = np.array(groups)
    expected = np.stack([dense[g == k].sum(axis=0) for k in range(2)], axis=1)
    np.testing.assert_array_equal(m, expected)
    assert m[:, 0].tolist() == [12, 0, 3]


@pytest.mark.parametrize("chunk", [1, 2, 4, 5, 6, 100])
def test_chunk_invariance(tmp_path: Path, chunk: int) -> None:
    p = _write(tmp_path / "a.h5ad")
    groups = [0, 1, 0, -1, 1, 0]
    _, ref = _run(p, groups, 2)
    _, m = _run(p, groups, 2, chunk)
    np.testing.assert_array_equal(m, ref)


def _sparse(
    path: Path, data: np.ndarray, indices: list[int], indptr: list[int]
) -> Path:
    n_cells = len(indptr) - 1
    return _write(
        path,
        np.zeros((n_cells, 3), np.float32),
        data=data,
        indices=np.array(indices, np.int32),
        indptr=np.array(indptr, np.int64),
    )


def test_explicit_zero_alongside_positive_allowed(tmp_path: Path) -> None:
    p = _sparse(
        tmp_path / "z.h5ad", np.array([0.0, 3.0, 2.0], np.float32), [0, 1, 1], [0, 2, 3]
    )
    _, m = _run(p, [0, 1], 2)
    assert m[:, 0].tolist() == [0, 3, 0]
    assert m[:, 1].tolist() == [0, 2, 0]


@pytest.mark.parametrize("chunk", [1, 1024])
@pytest.mark.parametrize(
    ("data", "indices", "indptr"),
    [
        ([1.0], [0], [0, 1, 1]),  # row with no stored values
        ([1.0, 0.0], [0, 2], [0, 1, 2]),  # row with only a stored zero
        ([1.0, 0.0, 0.0], [0, 1, 2], [0, 1, 3]),  # several stored zeros
    ],
)
@pytest.mark.parametrize("groups", [[0, 0], [0, -1]])  # excluded cell too
def test_empty_or_all_zero_cell_rejected(
    tmp_path: Path,
    data: list[float],
    indices: list[int],
    indptr: list[int],
    groups: list[int],
    chunk: int,
) -> None:
    p = _sparse(tmp_path / "e.h5ad", np.array(data, np.float32), indices, indptr)
    with pytest.raises(ValueError, match="no positive counts"):
        _run(p, groups, 1, chunk)


def test_uint64_values_supported(tmp_path: Path) -> None:
    big = 2**62
    p = _sparse(tmp_path / "u.h5ad", np.array([big, 1], np.uint64), [0, 1], [0, 1, 2])
    _, m = _run(p, [0, 0], 1)
    assert m[:, 0].tolist() == [big, 1, 0]


def test_uint64_value_above_int64_rejected(tmp_path: Path) -> None:
    p = _sparse(tmp_path / "u.h5ad", np.array([2**63], np.uint64), [0], [0, 1])
    with pytest.raises(ValueError, match="out of range"):
        _run(p, [0], 1)


@pytest.mark.parametrize("chunk", [1, 1024])
def test_overflow_int64_rejected(tmp_path: Path, chunk: int) -> None:
    v = 2**62
    p = _sparse(tmp_path / "o.h5ad", np.array([v, v], np.int64), [0, 0], [0, 1, 2])
    with pytest.raises(ValueError, match="overflow"):
        _run(p, [0, 0], 1, chunk)


def test_overflow_beyond_uint64_sum_rejected(tmp_path: Path) -> None:
    # 3 * (2**63 - 1) > 2**64: a uint64 accumulator would wrap silently.
    v = 2**63 - 1
    p = _sparse(
        tmp_path / "w.h5ad", np.array([v, v, v], np.uint64), [0, 0, 0], [0, 1, 2, 3]
    )
    with pytest.raises(ValueError, match="overflow"):
        _run(p, [0, 0, 0], 1)


def test_overflow_check_ignores_excluded_cells(tmp_path: Path) -> None:
    v = 2**62
    p = _sparse(
        tmp_path / "x.h5ad", np.array([v, v, v], np.int64), [0, 0, 0], [0, 1, 2, 3]
    )
    _, m = _run(p, [0, -1, -1], 1)
    assert m[0, 0] == v


def test_uint64_max_group_rejected(tmp_path: Path) -> None:
    p = _write(tmp_path / "g.h5ad")
    groups = np.array([0, 1, 0, np.iinfo(np.uint64).max, 1, 0], dtype=np.uint64)
    with h5py.File(p, "r") as f, pytest.raises(ValueError, match="out of range"):
        aggregate_counts(f, groups, 2)


def test_unsigned_groups_accepted(tmp_path: Path) -> None:
    p = _write(tmp_path / "g.h5ad")
    groups = np.array([0, 1, 0, 1, 1, 0], dtype=np.uint64)
    with h5py.File(p, "r") as f:
        _, m = aggregate_counts(f, groups, 2)
    assert m.sum() == int(_dense().sum())


@pytest.mark.parametrize("bad", [np.nan, np.inf, -1.0, 1.5])
def test_bad_values(tmp_path: Path, bad: float) -> None:
    dense = _dense()
    dense[0, 0] = bad
    p = _write(tmp_path / "b.h5ad", dense)
    with pytest.raises(ValueError):
        _run(p, [0, 1, 0, -1, 1, 0], 2)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"indptr": np.array([0, 2, 1, 3, 3, 5, 7])},
        {"indptr": np.array([0, 2, 3, 4, 4, 6])},
        {"indices": np.array([0, 2, 1, 0, 1, 1, 2, 0, 9], np.int32)},
        {"indices": np.array([0, 0, 1, 0, 1, 1, 2, 0, 2], np.int32)},
        {"shape": (6, 4)},
        {"shape": (5, 3)},
        {"genes": ["ENSG_A", "ENSG_A", "ENSG_C"]},
    ],
)
def test_bad_structure(tmp_path: Path, kwargs: dict) -> None:
    p = _write(tmp_path / "s.h5ad", **kwargs)
    with pytest.raises(ValueError):
        _run(p, [0, 1, 0, -1, 1, 0], 2)


@pytest.mark.parametrize(
    ("groups", "n"),
    [
        ([0, 0, 0, -1, 0, 0], 2),  # donor 1 uncovered
        ([0, 1, 0, -1, 1, 2], 2),  # out of range
        ([0, 1, 0, -2, 1, 0], 2),
        ([0, 1, 0], 2),  # wrong length
        ([0, 1, 0, 1, 0, 0], 2),  # donor 1 -> rows 1,3: nonzero; ok control below
    ],
)
def test_bad_groups(tmp_path: Path, groups: list[int], n: int) -> None:
    p = _write(tmp_path / "g.h5ad")
    if groups == [0, 1, 0, 1, 0, 0]:
        _run(p, groups, n)
        return
    with pytest.raises(ValueError):
        _run(p, groups, n)


def test_float_groups_rejected(tmp_path: Path) -> None:
    p = _write(tmp_path / "f.h5ad")
    with h5py.File(p, "r") as f, pytest.raises(ValueError):
        aggregate_counts(f, np.zeros(6, dtype=float), 1)
