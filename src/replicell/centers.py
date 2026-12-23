"""Centre flags for protocol §8.3 (centres contributing both ND and T2D).

Centres come from Table EV1 ``Donor_Demographics`` (``Source Center``),
joined on the same normalised ``Donor ID`` key used by :mod:`cohort`. Labels
are normalised for case and whitespace only. No donor ID or centre label is
ever returned, logged or placed in an error message.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

import openpyxl

from replicell.cohort import (
    EV1_FOOTNOTE_PREFIXES,
    EV1_HEADERS,
    EV1_SHEET,
    INCLUDED,
    _ev1_donors,
    _norm_id,
)

__all__ = ["common_center_flags"]

CENTER_HEADER = "Source Center"
CHECK_FIELDS = ("diagnosis", "age", "sex", "chemistry")


def _norm_center(raw: object) -> str:
    if not isinstance(raw, str):
        raise ValueError("EV1 source centre missing or not text")
    label = re.sub(r"\s+", " ", raw).strip().casefold()
    if not label:
        raise ValueError("EV1 source centre missing")
    return label


def _blank(c: object) -> bool:
    return c is None or (isinstance(c, str) and not c.strip())


def _ev1_centers(ev1: Path) -> dict[str, str]:
    wb = openpyxl.load_workbook(ev1, read_only=True, data_only=True)
    try:
        if EV1_SHEET not in wb.sheetnames:
            raise ValueError(f"EV1 has no sheet {EV1_SHEET!r}")
        rows = [tuple(r) for r in wb[EV1_SHEET].iter_rows(values_only=True)]
    finally:
        wb.close()

    def clean(v: object) -> object:
        return v.strip() if isinstance(v, str) else v

    header_at = next(
        (
            i
            for i, r in enumerate(rows)
            if any(clean(c) == EV1_HEADERS["id"] for c in r)
        ),
        None,
    )
    if header_at is None:
        raise ValueError("EV1 header row with 'Donor ID' not found")
    header = [clean(c) for c in rows[header_at]]
    pos = {}
    for label in (EV1_HEADERS["id"], CENTER_HEADER):
        hits = [j for j, h in enumerate(header) if h == label]
        if len(hits) != 1:
            raise ValueError(f"EV1 column {label!r} missing or duplicated")
        pos[label] = hits[0]

    def is_footnote(row: tuple[object, ...]) -> bool:
        filled = [c for c in row if not _blank(c)]
        return (
            len(filled) == 1
            and isinstance(filled[0], str)
            and filled[0].strip().startswith(EV1_FOOTNOTE_PREFIXES)
        )

    centers: dict[str, str] = {}
    for row in rows[header_at + 1 :]:
        if all(_blank(c) for c in row) or is_footnote(row):
            continue
        j_id, j_c = pos[EV1_HEADERS["id"]], pos[CENTER_HEADER]
        raw = clean(row[j_id]) if j_id < len(row) else None
        if _blank(raw):
            raise ValueError("EV1 row without donor ID")
        key = _norm_id(str(raw))
        if key in centers:
            raise ValueError("EV1 donor IDs collide after normalisation")
        centers[key] = _norm_center(row[j_c] if j_c < len(row) else None)
    return centers


def _prepared(donors_tsv: Path) -> dict[str, dict[str, str]]:
    with donors_tsv.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        need = ("pseudonym", *CHECK_FIELDS)
        if reader.fieldnames is None or any(f not in reader.fieldnames for f in need):
            raise ValueError("donors.tsv lacks required columns")
        out: dict[str, dict[str, str]] = {}
        for row in reader:
            p = row["pseudonym"]
            if not p or p in out:
                raise ValueError("donors.tsv pseudonyms missing or duplicated")
            out[p] = {f: row[f] for f in CHECK_FIELDS}
    return out


def common_center_flags(ev1: Path, donors_tsv: Path) -> dict[str, bool]:
    """Flag included donors whose centre contributes both ND and T2D.

    Parameters
    ----------
    ev1 : Path
        Table EV1 workbook.
    donors_tsv : Path
        Prepared ``donors.tsv`` (pseudonymised).

    Returns
    -------
    dict of str to bool
        ``pseudonym -> True`` if the donor's centre has both included groups.

    Raises
    ------
    ValueError
        If the pseudonym bijection or covariates disagree, or a centre is
        missing. Messages contain no identifiers or labels.
    """
    donors = _ev1_donors(ev1)
    centers = _ev1_centers(ev1)
    if set(centers) != set(donors):
        raise ValueError("EV1 centre rows do not match validated donor rows")
    included = [k for k in sorted(donors) if donors[k]["diagnosis"] in INCLUDED]
    pseudo = {k: f"D{i + 1:03d}" for i, k in enumerate(included)}

    prepared = _prepared(donors_tsv)
    if set(prepared) != set(pseudo.values()):
        raise ValueError("donors.tsv pseudonyms do not biject with EV1 cohort")
    for key, p in pseudo.items():
        for f in CHECK_FIELDS:
            if str(donors[key][f]) != prepared[p][f]:
                raise ValueError(f"donors.tsv {f!r} disagrees with EV1")

    groups: dict[str, set[str]] = {}
    for key in included:  # PD excluded before deciding centres
        groups.setdefault(centers[key], set()).add(str(donors[key]["diagnosis"]))
    both = {c for c, g in groups.items() if g >= set(INCLUDED)}
    return {pseudo[k]: centers[k] in both for k in included}
