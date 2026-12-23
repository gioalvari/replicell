"""Tests for replicell.features using synthetic HDF5/TSV fixtures only."""

from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np
import pytest

from replicell.features import COLUMNS, validate_mapping

# (match_type, direction, count) reproducing the frozen aggregate design.
_PLAN = [
    ("exact", "up", 50),
    ("exact", "down", 16),
    ("hgnc_previous", "up", 1),
    ("hgnc_previous", "down", 3),
    ("historical_gencode", "up", 7),
    ("historical_gencode", "down", 1),
    ("absent_target", "up", 1),
]
_FLAGS = {
    "exact": "1\t1",
    "hgnc_previous": "1\t0",
    "historical_gencode": "1\t0",
    "absent_target": "0\t0",
}


def _rows() -> list[list[str]]:
    rows: list[list[str]] = []
    n = 0
    for match, direction, count in _PLAN:
        for _ in range(count):
            n += 1
            ensg = f"ENSG{n:011d}"
            sym = f"SYN{n}"
            target = {"exact": sym, "absent_target": ""}.get(match, f"NEW{n}")
            rows.append(
                [sym, direction, ensg, target, "v32", match, *_FLAGS[match].split()]
            )
    return rows


def _write_tsv(path: Path, rows: list[list[str]]) -> Path:
    lines = ["\t".join(COLUMNS)] + ["\t".join(r) for r in rows]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _write_h5(
    path: Path,
    rows: list[list[str]],
    *,
    categorical: bool = True,
    filtered_first: bool = False,
    include_absent: bool = False,
) -> Path:
    present = [r for r in rows if r[5] != "absent_target" or include_absent]
    ids = [f"{r[2]}.1" for r in present] + ["ENSG99999999999"]
    names = [r[3] or "X" for r in present] + ["OTHER"]
    str_dt = h5py.string_dtype()
    with h5py.File(path, "w") as h5:
        raw_var = h5.create_group("raw/var")
        raw_var.attrs["_index"] = "_index"
        raw_var.create_dataset("_index", data=np.array(ids, dtype=object), dtype=str_dt)
        if categorical:
            cats = sorted(set(names))
            fn = raw_var.create_group("feature_name")
            fn.attrs["encoding-type"] = "categorical"
            fn.create_dataset(
                "categories", data=np.array(cats, dtype=object), dtype=str_dt
            )
            fn.create_dataset(
                "codes", data=np.array([cats.index(x) for x in names], dtype=np.int16)
            )
        else:
            raw_var.create_dataset(
                "feature_name", data=np.array(names, dtype=object), dtype=str_dt
            )
        var = h5.create_group("var")
        var.attrs["_index"] = "_index"
        var.create_dataset("_index", data=np.array(ids, dtype=object), dtype=str_dt)
        flt = np.zeros(len(ids), dtype=bool)
        flt[0] = filtered_first
        var.create_dataset("feature_is_filtered", data=flt)
    return path


@pytest.mark.parametrize("categorical", [True, False])
def test_valid(tmp_path: Path, categorical: bool) -> None:
    rows = _rows()
    h5p = _write_h5(tmp_path / "a.h5", rows, categorical=categorical)
    with h5py.File(h5p, "r") as h5:
        out = validate_mapping(h5, _write_tsv(tmp_path / "m.tsv", rows))
    assert out["source_total"] == 79
    assert (out["primary_total"], out["primary_up"], out["primary_down"]) == (
        78,
        58,
        20,
    )
    assert (out["exact_total"], out["exact_up"], out["exact_down"]) == (66, 50, 16)
    assert out["hgnc_previous_total"] == 4 and out["historical_gencode_total"] == 8
    assert out["absent_target_up"] == 1
    assert all(isinstance(v, int) for v in out.values())


def _mutate(rows: list[list[str]], kind: str) -> list[list[str]]:
    if kind == "dup_symbol":
        rows[1][0] = rows[0][0]
    elif kind == "dup_ensg":
        rows[1][2] = rows[0][2]
    elif kind == "bad_direction":
        rows[0][1] = "Up"
    elif kind == "bad_flags":
        rows[0][7] = "0"
    elif kind == "bad_ensg":
        rows[0][2] = "ENSG1.2"
    elif kind == "flip_direction":
        rows[0][1] = "down"
    elif kind == "drop_row":
        rows.pop()
    elif kind == "exact_mismatch":
        rows[0][3] = "OTHER"
    elif kind == "bad_version":
        rows[0][4] = "v40"
    return rows


@pytest.mark.parametrize(
    "kind",
    [
        "dup_symbol",
        "dup_ensg",
        "bad_direction",
        "bad_flags",
        "bad_ensg",
        "flip_direction",
        "drop_row",
        "exact_mismatch",
        "bad_version",
    ],
)
def test_manifest_failures(tmp_path: Path, kind: str) -> None:
    rows = _rows()
    h5p = _write_h5(tmp_path / "a.h5", rows)
    tsv = _write_tsv(tmp_path / "m.tsv", _mutate(_rows(), kind))
    with h5py.File(h5p, "r") as h5, pytest.raises(ValueError):
        validate_mapping(h5, tsv)


def test_bad_header(tmp_path: Path) -> None:
    rows = _rows()
    h5p = _write_h5(tmp_path / "a.h5", rows)
    tsv = tmp_path / "m.tsv"
    tsv.write_text("a\tb\n", encoding="utf-8")
    with h5py.File(h5p, "r") as h5, pytest.raises(ValueError, match="header"):
        validate_mapping(h5, tsv)


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"filtered_first": True}, "filtered"),
        ({"include_absent": True}, "absent"),
    ],
)
def test_target_failures(tmp_path: Path, kwargs: dict[str, bool], match: str) -> None:
    rows = _rows()
    h5p = _write_h5(tmp_path / "a.h5", rows, **kwargs)
    with h5py.File(h5p, "r") as h5, pytest.raises(ValueError, match=match):
        validate_mapping(h5, _write_tsv(tmp_path / "m.tsv", rows))


def test_target_name_mismatch(tmp_path: Path) -> None:
    rows = _rows()
    h5p = _write_h5(tmp_path / "a.h5", rows)
    rows[70][3] = "WRONG"  # historical_gencode row, name only checked vs target
    with h5py.File(h5p, "r") as h5, pytest.raises(ValueError, match="feature_name"):
        validate_mapping(h5, _write_tsv(tmp_path / "m.tsv", rows))
