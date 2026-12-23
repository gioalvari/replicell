"""Donor-level cohort construction from H5AD ``obs`` and Table EV1.

Reads only the ``obs`` group of the H5AD file and the ``Donor_Demographics``
sheet of Table EV1. Raw donor identifiers are never returned and never placed
in error messages; included donors are pseudonymised (``D001`` ...).
"""

from __future__ import annotations

import math
import re
from collections.abc import Iterable, Sequence
from pathlib import Path

import h5py
import numpy as np
import openpyxl

__all__ = ["build_cohort"]

OBS_COLUMNS = (
    "donor_id",
    "disease",
    "sex",
    "assay",
    "development_stage",
    "BMI",
    "cell_type",
)
DISEASE_MAP = {
    "normal": "ND",
    "type 2 diabetes mellitus": "T2D",
    "prediabetes syndrome": "PD",
}
SEX_H5AD = {"female": "female", "male": "male"}
ASSAY_MAP = {"10x 3' v2": "v2", "10x 3' v3": "v3"}
CELL_TYPE = "type B pancreatic cell"
STAGE_RE = re.compile(r"^(\d{1,3})-year-old stage$")

EV1_SHEET = "Donor_Demographics"
EV1_FOOTNOTE_PREFIXES = ("Diabetes status- ND:", "Ancestry- E:", "NR:")
EV1_HEADERS = {
    "id": "Donor ID",
    "dx": "Diabetes status",
    "age": "Age (years)",
    "sex": "Sex",
    "bmi": "BMI (kg/m2)",
    "chem": "10X scRNA-seq Chemistry",
}
EV1_DX = {"ND": "ND", "PD": "PD", "T2D": "T2D"}
EV1_SEX = {"Female": "female", "Male": "male"}
EV1_CHEM = {"V2": "v2", "V3": "v3"}

EXPECTED_TOTAL = 48
EXPECTED_COUNTS = {"ND": 17, "T2D": 17, "PD": 14}
INCLUDED = ("ND", "T2D")
DESIGN_RANK = 5  # intercept, diagnosis, age, sex, chemistry
OUTPUT_KEYS = (
    "pseudonym",
    "diagnosis",
    "age",
    "sex",
    "chemistry",
    "bmi_ev1",
    "bmi_h5ad",
    "n_cells",
)


def _decode(value: object) -> object:
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return value


def _read_obs_column(obs: h5py.Group, name: str) -> np.ndarray:
    """Return a column as a 1-D object/numeric array, resolving categoricals."""
    if name not in obs:
        raise ValueError(f"H5AD obs is missing required column {name!r}")
    node = obs[name]
    if isinstance(node, h5py.Group):
        if "codes" not in node or "categories" not in node:
            raise ValueError(f"H5AD obs column {name!r} is a malformed categorical")
        codes = np.asarray(node["codes"][()])
        cats = np.array([_decode(c) for c in node["categories"][()]], dtype=object)
        if codes.ndim != 1 or not np.issubdtype(codes.dtype, np.integer):
            raise ValueError(f"H5AD obs column {name!r} has invalid codes")
        if codes.size and (codes.min() < 0 or codes.max() >= cats.size):
            raise ValueError(f"H5AD obs column {name!r} has missing or bad codes")
        return cats[codes]
    data = node[()]
    arr = np.asarray(data)
    if arr.ndim != 1:
        raise ValueError(f"H5AD obs column {name!r} is not one-dimensional")
    if arr.dtype.kind in "OSU":
        return np.array([_decode(v) for v in arr], dtype=object)
    return arr


def _norm_id(raw: object) -> str:
    if not isinstance(raw, str):
        raise ValueError("Donor ID is not a string")
    key = re.sub(r"[\s\-]+", "", raw)
    if not key:
        raise ValueError("Donor ID is empty after normalisation")
    return key


def _as_float(value: object, what: str) -> float:
    if isinstance(value, bool) or value is None:
        raise ValueError(f"{what} is missing or non-numeric")
    try:
        out = float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{what} is non-numeric") from exc
    if not math.isfinite(out):
        raise ValueError(f"{what} is not finite")
    return out


def _as_int_age(value: object, what: str) -> int:
    age = _as_float(value, what)
    if age != int(age) or age < 0:
        raise ValueError(f"{what} is not a non-negative integer")
    return int(age)


def _fmt_float(x: float) -> str:
    return repr(float(x))


def _single(values: Iterable[object], what: str) -> object:
    uniq = set(values)
    if len(uniq) != 1:
        raise ValueError(f"Inconsistent {what} within a donor")
    return next(iter(uniq))


def _h5ad_donors(
    h5: h5py.File,
) -> tuple[dict[str, dict[str, object]], np.ndarray]:
    if "obs" not in h5 or not isinstance(h5["obs"], h5py.Group):
        raise ValueError("H5AD file has no obs group")
    obs = h5["obs"]
    index_key = _decode(obs.attrs.get("_index", "_index"))
    if not isinstance(index_key, str) or index_key not in obs:
        raise ValueError("H5AD obs has no index")
    index = _read_obs_column(obs, index_key)
    n_obs = index.shape[0]
    if len(set(index.tolist())) != n_obs:
        raise ValueError("H5AD obs index is not unique")
    cols = {name: _read_obs_column(obs, name) for name in OBS_COLUMNS}
    for name, col in cols.items():
        if col.shape[0] != n_obs:
            raise ValueError(f"H5AD obs column {name!r} length mismatch")

    for value in set(cols["cell_type"].tolist()):
        if value != CELL_TYPE:
            raise ValueError("Unexpected cell_type in H5AD obs")

    keys = np.array([_norm_id(v) for v in cols["donor_id"]], dtype=object)
    raw_by_key: dict[str, set[object]] = {}
    for raw, key in zip(cols["donor_id"], keys, strict=True):
        raw_by_key.setdefault(key, set()).add(raw)
    if any(len(v) > 1 for v in raw_by_key.values()):
        raise ValueError("H5AD donor IDs collide after normalisation")

    def mapped(name: str, table: dict[str, str]) -> list[str]:
        out = []
        for v in cols[name]:
            if not isinstance(v, str) or v not in table:
                raise ValueError(f"Unexpected value in H5AD obs column {name!r}")
            out.append(table[v])
        return out

    dx = mapped("disease", DISEASE_MAP)
    sex = mapped("sex", SEX_H5AD)
    chem = mapped("assay", ASSAY_MAP)
    ages = []
    for v in cols["development_stage"]:
        m = STAGE_RE.match(v) if isinstance(v, str) else None
        if m is None:
            raise ValueError("Unexpected development_stage in H5AD obs")
        ages.append(int(m.group(1)))
    if cols["BMI"].dtype.kind not in "iuf":
        raise ValueError("H5AD obs column 'BMI' is not numeric")
    bmi = [_as_float(v, "H5AD BMI") for v in cols["BMI"]]

    donors: dict[str, dict[str, object]] = {}
    for key in sorted(raw_by_key):
        idx = np.flatnonzero(keys == key)
        donors[key] = {
            "diagnosis": _single((dx[i] for i in idx), "diagnosis"),
            "sex": _single((sex[i] for i in idx), "sex"),
            "chemistry": _single((chem[i] for i in idx), "chemistry"),
            "age": _single((ages[i] for i in idx), "age"),
            "bmi": _single((bmi[i] for i in idx), "BMI"),
            "n_cells": int(idx.size),
        }
    return donors, keys


def _ev1_donors(ev1: Path) -> dict[str, dict[str, object]]:
    wb = openpyxl.load_workbook(ev1, read_only=True, data_only=True)
    try:
        if EV1_SHEET not in wb.sheetnames:
            raise ValueError(f"EV1 has no sheet {EV1_SHEET!r}")
        rows = [tuple(r) for r in wb[EV1_SHEET].iter_rows(values_only=True)]
    finally:
        wb.close()

    def clean(v: object) -> object:
        return v.strip() if isinstance(v, str) else v

    header_at = None
    for i, row in enumerate(rows):
        if any(clean(c) == EV1_HEADERS["id"] for c in row):
            header_at = i
            break
    if header_at is None:
        raise ValueError("EV1 header row with 'Donor ID' not found")
    header = [clean(c) for c in rows[header_at]]
    pos: dict[str, int] = {}
    for field, label in EV1_HEADERS.items():
        hits = [j for j, h in enumerate(header) if h == label]
        if len(hits) != 1:
            raise ValueError(f"EV1 column {label!r} missing or duplicated")
        pos[field] = hits[0]

    def cell(row: Sequence[object], field: str) -> object:
        j = pos[field]
        return clean(row[j]) if j < len(row) else None

    def blank(c: object) -> bool:
        return c is None or (isinstance(c, str) and not c.strip())

    def is_footnote(row: Sequence[object]) -> bool:
        # Known legend rows: only column B filled, with a known prefix.
        if len(row) < 2 or not isinstance(row[1], str):
            return False
        others = [c for j, c in enumerate(row) if j != 1]
        return all(blank(c) for c in others) and row[1].strip().startswith(
            EV1_FOOTNOTE_PREFIXES
        )

    donors: dict[str, dict[str, object]] = {}
    seen_blank = False
    in_footer = False
    for row in rows[header_at + 1 :]:
        if all(blank(c) for c in row):
            seen_blank = True
            continue
        if donors and seen_blank and is_footnote(row):
            in_footer = True
            continue
        if in_footer:
            raise ValueError("EV1 unexpected row after footnotes")
        raw = cell(row, "id")
        if raw is None or raw == "":
            raise ValueError("EV1 row without donor ID")
        key = _norm_id(str(raw))
        if key in donors:
            raise ValueError("EV1 donor IDs collide after normalisation")

        def lookup(
            field: str, table: dict[str, str], row: Sequence[object] = row
        ) -> str:
            v = cell(row, field)
            if not isinstance(v, str) or v not in table:
                raise ValueError(f"Unexpected EV1 value in {EV1_HEADERS[field]!r}")
            return table[v]

        donors[key] = {
            "diagnosis": lookup("dx", EV1_DX),
            "sex": lookup("sex", EV1_SEX),
            "chemistry": lookup("chem", EV1_CHEM),
            "age": _as_int_age(cell(row, "age"), "EV1 age"),
            "bmi": _as_float(cell(row, "bmi"), "EV1 BMI"),
        }
    return donors


def _check_design(rows: list[dict[str, object]]) -> None:
    x = np.array(
        [
            [
                1.0,
                1.0 if r["diagnosis"] == "T2D" else 0.0,
                float(r["age"]),  # type: ignore[arg-type]
                1.0 if r["sex"] == "male" else 0.0,
                1.0 if r["chemistry"] == "v3" else 0.0,
            ]
            for r in rows
        ]
    )
    x[:, 2] = x[:, 2] - x[:, 2].mean()
    if np.linalg.matrix_rank(x) != DESIGN_RANK:
        raise ValueError(
            "Design matrix (intercept+diagnosis+age+sex+chemistry) is not full rank"
        )


def build_cohort(h5: h5py.File, ev1: Path) -> tuple[list[dict[str, str]], np.ndarray]:
    """Build the donor-level ND vs T2D cohort.

    Parameters
    ----------
    h5 : h5py.File
        Open H5AD file; only ``obs`` is read.
    ev1 : Path
        Table EV1 workbook; only ``Donor_Demographics`` is read.

    Returns
    -------
    rows : list of dict of str to str
        One row per included donor (ND, T2D) with keys ``OUTPUT_KEYS``.
    cell_groups : numpy.ndarray
        Integer array of obs length: 0-based row index into ``rows`` or ``-1``
        for excluded (PD) donors.

    Raises
    ------
    ValueError
        On any stop-rule violation. Messages never contain donor IDs.
    """
    h_donors, keys = _h5ad_donors(h5)
    e_donors = _ev1_donors(ev1)
    if set(h_donors) != set(e_donors):
        raise ValueError(
            f"Donor ID join is not one-to-one "
            f"({len(set(h_donors) - set(e_donors))} H5AD-only, "
            f"{len(set(e_donors) - set(h_donors))} EV1-only)"
        )
    for key, h in h_donors.items():
        e = e_donors[key]
        for field in ("diagnosis", "age", "sex", "chemistry"):
            if h[field] != e[field]:
                raise ValueError(f"Discordant core covariate {field!r} H5AD vs EV1")

    if len(h_donors) != EXPECTED_TOTAL:
        raise ValueError(f"Expected {EXPECTED_TOTAL} donors, got {len(h_donors)}")
    counts = {g: 0 for g in EXPECTED_COUNTS}
    for h in h_donors.values():
        counts[str(h["diagnosis"])] += 1
    if counts != EXPECTED_COUNTS:
        raise ValueError(f"Unexpected diagnosis counts {counts}")

    included = [k for k in sorted(h_donors) if h_donors[k]["diagnosis"] in INCLUDED]
    _check_design([h_donors[k] for k in included])

    rows: list[dict[str, str]] = []
    row_of: dict[str, int] = {}
    for i, key in enumerate(included):
        h, e = h_donors[key], e_donors[key]
        row_of[key] = i
        values = (
            f"D{i + 1:03d}",
            str(h["diagnosis"]),
            str(h["age"]),
            str(h["sex"]),
            str(h["chemistry"]),
            _fmt_float(e["bmi"]),  # type: ignore[arg-type]
            _fmt_float(h["bmi"]),  # type: ignore[arg-type]
            str(h["n_cells"]),
        )
        rows.append(dict(zip(OUTPUT_KEYS, values, strict=True)))

    cell_groups = np.fromiter(
        (row_of.get(k, -1) for k in keys), dtype=np.int64, count=keys.shape[0]
    )
    return rows, cell_groups
