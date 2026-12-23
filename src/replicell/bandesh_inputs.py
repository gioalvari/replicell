"""Build 48-donor β-cell pseudobulk inputs for the Bandesh Fig. 2A reproduction.

This is separate from the frozen primary analysis (protocol §10) and reuses the
validated cohort and aggregation helpers without changing them. All three
glycaemic groups (ND, PD, T2D) are kept. The 34 ND/T2D donors keep the
``prepare`` pseudonyms and ordering (``D001``-``D034``) and their pseudobulk
columns must match the prepared ``counts.tsv`` exactly; the 14 PD donors are
appended as ``D035``-``D048`` in sorted-key order. No statistics are computed.
Donor identifiers never appear in outputs, logs or error messages.

Usage::

    python -m replicell.bandesh_inputs --h5ad F --ev1 F --prepared DIR --output NEW
"""

from __future__ import annotations

import argparse
import logging
import os
import shutil
import sys
import tempfile
from collections import Counter
from collections.abc import Sequence
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np

from replicell.cli import (
    DIR_MODE,
    DONOR_COLUMNS,
    EXPECTED_SHA256,
    PROTOCOL_VERSION,
    PrepareError,
    _write_tsv,
    package_versions,
    sha256_file,
)
from replicell.primary import (
    REPO_ROOT,
    _load_prepared,
    _regular_file,
    _verify_frozen,
    _verify_tsvs,
    _write_json,
)

logger = logging.getLogger(__name__)

N_CELLS = 99029
N_GENES = 26936
GROUP_COUNTS = {"ND": 17, "PD": 14, "T2D": 17}
N_SHARED = GROUP_COUNTS["ND"] + GROUP_COUNTS["T2D"]
N_TOTAL = sum(GROUP_COUNTS.values())
ANCESTRY_HEADER = "Ancestry"
OUT_COLUMNS: tuple[str, ...] = (*DONOR_COLUMNS, "ancestry")
OUTPUTS: tuple[str, ...] = ("counts.tsv", "donors.tsv", "gene_names.tsv")


class BandeshInputError(PrepareError):
    """Failure; messages never contain paths or donor identifiers."""


def _ev1_ancestry(ev1: Path, keys: set[str]) -> dict[str, str]:
    """Return the exact EV1 ancestry label per normalised donor key."""
    import openpyxl

    from replicell.cohort import EV1_HEADERS, EV1_SHEET, _norm_id

    wb = openpyxl.load_workbook(ev1, read_only=True, data_only=True)
    try:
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
        raise BandeshInputError("EV1 header row not found")
    header = [clean(c) for c in rows[header_at]]
    id_col = header.index(EV1_HEADERS["id"])
    hits = [j for j, h in enumerate(header) if h == ANCESTRY_HEADER]
    if len(hits) != 1:
        raise BandeshInputError("EV1 ancestry column missing or duplicated")
    out: dict[str, str] = {}
    for row in rows[header_at + 1 :]:
        raw = clean(row[id_col]) if id_col < len(row) else None
        if not isinstance(raw, (str, int)) or raw == "":
            continue
        key = _norm_id(str(raw))
        if key not in keys:
            continue
        value = row[hits[0]] if hits[0] < len(row) else None
        if key in out or not isinstance(value, str) or not value:
            raise BandeshInputError("EV1 ancestry missing or duplicated")
        if any(c in value for c in "\t\r\n"):
            raise BandeshInputError("EV1 ancestry contains invalid characters")
        out[key] = value
    if set(out) != keys:
        raise BandeshInputError("EV1 ancestry does not cover every donor")
    return out


def _read_prepared_tsv(path: Path) -> tuple[list[str], list[list[str]]]:
    lines = path.read_text(encoding="utf-8").rstrip("\n").split("\n")
    return lines[0].split("\t"), [line.split("\t") for line in lines[1:]]


def build_inputs(h5ad: Path, ev1: Path, prepared: Path) -> dict[str, Any]:
    """Validate inputs and build the 48-donor tables in memory.

    Returns
    -------
    dict[str, Any]
        ``rows`` (donor dicts with ``OUT_COLUMNS``), ``gene_ids``,
        ``gene_names``, ``counts`` (int64, genes x 48) and ``summary``.

    Raises
    ------
    BandeshInputError
        On any validation failure.
    """
    import h5py

    from replicell.cohort import _ev1_donors, _fmt_float, _h5ad_donors, build_cohort
    from replicell.features import _read_strings
    from replicell.pseudobulk import aggregate_counts

    prep_manifest = _load_prepared(prepared)
    _verify_tsvs(prepared, prep_manifest)
    _verify_frozen(h5ad, "h5ad")
    _verify_frozen(ev1, "ev1")

    try:
        with h5py.File(h5ad, "r") as h5:
            shared_rows, groups = build_cohort(h5, ev1)
            h_donors, keys = _h5ad_donors(h5)
            e_donors = _ev1_donors(ev1)
            if set(h_donors) != set(e_donors):
                raise BandeshInputError("donor ID join is not one-to-one")
            for key, h in h_donors.items():
                if any(
                    h[f] != e_donors[key][f]
                    for f in ("diagnosis", "age", "sex", "chemistry")
                ):
                    raise BandeshInputError("discordant core metadata H5AD vs EV1")
            dx = Counter(str(h["diagnosis"]) for h in h_donors.values())
            if dict(dx) != GROUP_COUNTS or len(shared_rows) != N_SHARED:
                raise BandeshInputError("unexpected glycaemic group counts")
            if keys.shape[0] != N_CELLS:
                raise BandeshInputError("unexpected number of cells")
            pd_keys = sorted(k for k, h in h_donors.items() if h["diagnosis"] == "PD")
            groups = np.asarray(groups, dtype=np.int64).copy()
            for i, key in enumerate(pd_keys):
                sel = keys == key
                if np.any(groups[sel] != -1):
                    raise BandeshInputError("PD cells already assigned")
                groups[sel] = N_SHARED + i
            if np.any(groups < 0):
                raise BandeshInputError("not every cell is assigned to a donor")
            ancestry = _ev1_ancestry(ev1, set(h_donors))
            gene_ids, counts = aggregate_counts(h5, groups, N_TOTAL)
            names = _read_strings(h5["raw/var/feature_name"], "raw/var/feature_name")
    except ValueError as exc:  # component messages carry no identifiers
        raise BandeshInputError(str(exc)) from None

    gene_ids = list(gene_ids)
    counts = np.asarray(counts)
    if (
        len(gene_ids) != N_GENES
        or len(set(gene_ids)) != N_GENES
        or any(not g.startswith("ENSG") or "." in g for g in gene_ids)
    ):
        raise BandeshInputError("gene identifiers are not 26936 unique ENSG IDs")
    if len(names) != N_GENES or any(
        not n or any(c in n for c in "\t\r\n") for n in names
    ):
        raise BandeshInputError("feature names malformed")
    if counts.dtype != np.int64 or counts.shape != (N_GENES, N_TOTAL):
        raise BandeshInputError("count matrix has unexpected shape")

    # Map pseudonyms of the shared donors back to keys through the cell groups.
    key_of_row: dict[int, str] = {}
    for key in h_donors:
        values = set(groups[keys == key].tolist())
        if len(values) != 1:
            raise BandeshInputError("donor cells split across columns")
        key_of_row[values.pop()] = key

    rows: list[dict[str, str]] = []
    for i in range(N_TOTAL):
        key = key_of_row[i]
        if i < N_SHARED:
            row = dict(shared_rows[i])
        else:
            h, e = h_donors[key], e_donors[key]
            row = {
                "pseudonym": f"D{i + 1:03d}",
                "diagnosis": str(h["diagnosis"]),
                "age": str(h["age"]),
                "sex": str(h["sex"]),
                "chemistry": str(h["chemistry"]),
                "bmi_ev1": _fmt_float(e["bmi"]),  # type: ignore[arg-type]
                "bmi_h5ad": _fmt_float(h["bmi"]),  # type: ignore[arg-type]
                "n_cells": str(h["n_cells"]),
            }
        if int(row["n_cells"]) != int((groups == i).sum()):
            raise BandeshInputError("donor cell counts disagree")
        row["ancestry"] = ancestry[key]
        rows.append(row)

    # The 34 shared columns must reproduce the frozen prepared outputs exactly.
    header, prep_counts = _read_prepared_tsv(prepared / "counts.tsv")
    if header != ["stable_ensg", *(r["pseudonym"] for r in rows[:N_SHARED])]:
        raise BandeshInputError("prepared donor order mismatch")
    if [r[0] for r in prep_counts] != gene_ids:
        raise BandeshInputError("prepared gene order mismatch")
    prepared_matrix = np.array([r[1:] for r in prep_counts], dtype=np.int64)
    if not np.array_equal(prepared_matrix, counts[:, :N_SHARED]):
        raise BandeshInputError("shared pseudobulk columns differ from prepared")
    d_header, d_rows = _read_prepared_tsv(prepared / "donors.tsv")
    if tuple(d_header) != DONOR_COLUMNS or d_rows != [
        [r[c] for c in DONOR_COLUMNS] for r in rows[:N_SHARED]
    ]:
        raise BandeshInputError("shared donor metadata differs from prepared")

    summary = {
        "n_genes": N_GENES,
        "n_donors": N_TOTAL,
        "n_cells": N_CELLS,
        "group_counts": dict(sorted(dx.items())),
        "ancestry_counts": dict(sorted(Counter(r["ancestry"] for r in rows).items())),
        "shared_columns_match_prepared": N_SHARED,
    }
    return {
        "rows": rows,
        "gene_ids": gene_ids,
        "gene_names": names,
        "counts": counts,
        "summary": summary,
        "prepared_manifest_sha256": sha256_file(prepared / "manifest.json"),
    }


def write_inputs(h5ad: Path, ev1: Path, prepared: Path, output: Path) -> dict[str, Any]:
    """Build, validate and atomically publish the 48-donor inputs.

    Raises
    ------
    BandeshInputError
        On any failure. Nothing is left at ``output``.
    """
    output = output.absolute()
    if output.exists() or output.is_symlink():
        raise BandeshInputError("output directory already exists")
    if not output.parent.is_dir():
        raise BandeshInputError("output parent directory does not exist")
    if output.resolve().is_relative_to(REPO_ROOT):
        raise BandeshInputError("output must be outside the repository")
    prepared = prepared.absolute()
    for path, label in ((h5ad, "input 'h5ad'"), (ev1, "input 'ev1'")):
        _regular_file(path, label)
    built = build_inputs(h5ad, ev1, prepared)
    rows, counts = built["rows"], built["counts"]

    staging = Path(tempfile.mkdtemp(prefix=".replicell-", dir=output.parent))
    try:
        os.chmod(staging, DIR_MODE)
        _write_tsv(
            staging / "counts.tsv",
            ["stable_ensg", *(r["pseudonym"] for r in rows)],
            (
                [g, *(str(int(v)) for v in line)]
                for g, line in zip(built["gene_ids"], counts, strict=True)
            ),
        )
        _write_tsv(
            staging / "donors.tsv",
            OUT_COLUMNS,
            ([r[c] for c in OUT_COLUMNS] for r in rows),
        )
        _write_tsv(
            staging / "gene_names.tsv",
            ("stable_ensg", "feature_name"),
            zip(built["gene_ids"], built["gene_names"], strict=True),
        )
        manifest: dict[str, Any] = {
            "purpose": "Bandesh Fig. 2A reproduction inputs (protocol §10)",
            "protocol_version": PROTOCOL_VERSION,
            "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
            "input_sha256": {r: EXPECTED_SHA256[r] for r in ("h5ad", "ev1")},
            "prepared_manifest_sha256": built["prepared_manifest_sha256"],
            "code_sha256": {
                "replicell/bandesh_inputs.py": sha256_file(Path(__file__).resolve())
            },
            "package_versions": package_versions(),
            **built["summary"],
            "output_sha256": {n: sha256_file(staging / n) for n in OUTPUTS},
        }
        _write_json(staging / "manifest.json", manifest)
        if output.exists() or output.is_symlink():
            raise BandeshInputError("output directory already exists")
        os.rename(staging, output)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    logger.info("wrote %d genes x %d donors", N_GENES, N_TOTAL)
    return manifest


def main(argv: Sequence[str] | None = None) -> int:
    """Run the command and return a process exit code."""
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    parser = argparse.ArgumentParser(prog="python -m replicell.bandesh_inputs")
    for name in ("h5ad", "ev1", "prepared", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        write_inputs(args.h5ad, args.ev1, args.prepared, args.output)
    except PrepareError as exc:
        logger.error("bandesh inputs failed: %s", exc)
        return 2
    except Exception as exc:  # component messages may include paths
        logger.error("bandesh inputs failed: unexpected %s", type(exc).__name__)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
