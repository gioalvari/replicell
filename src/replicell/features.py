"""Validation of the frozen feature-mapping manifest against an H5AD file.

The manifest is a local, non-redistributed TSV. This module checks its schema,
its frozen aggregate counts and its consistency with the target features in an
H5AD file opened with :mod:`h5py`. It never reads expression values or ``obs``.
"""

from __future__ import annotations

import csv
import re
from collections import Counter
from pathlib import Path

import h5py
import numpy as np

COLUMNS: tuple[str, ...] = (
    "source_symbol",
    "direction",
    "stable_ensg",
    "target_feature_name",
    "gencode_versions",
    "match_type",
    "include_primary",
    "include_exact66",
)
DIRECTIONS: frozenset[str] = frozenset({"up", "down"})
VERSIONS: frozenset[str] = frozenset({"v28", "v32", "v38"})
# match_type -> (include_primary, include_exact66)
MATCH_FLAGS: dict[str, tuple[str, str]] = {
    "exact": ("1", "1"),
    "hgnc_previous": ("1", "0"),
    "historical_gencode": ("1", "0"),
    "absent_target": ("0", "0"),
}
# Frozen aggregate counts (DATA_AUDIT.md section 5): (total, up, down).
EXPECTED: dict[str, tuple[int, int, int]] = {
    "source": (79, 59, 20),
    "exact": (66, 50, 16),
    "hgnc_previous": (4, 1, 3),
    "historical_gencode": (8, 7, 1),
    "absent_target": (1, 1, 0),
    "primary": (78, 58, 20),
}
_ENSG_RE = re.compile(r"^ENSG\d{11}$")
_VERSION_SUFFIX_RE = re.compile(r"^(ENSG\d{11})\.\d+$")


def _strip_version(ensg: str) -> str:
    """Strip a version suffix from an ENSG identifier only.

    Parameters
    ----------
    ensg : str
        Feature identifier.

    Returns
    -------
    str
        Identifier without ``.N`` suffix when it is a versioned ENSG.
    """
    match = _VERSION_SUFFIX_RE.match(ensg)
    return match.group(1) if match else ensg


def _decode(values: np.ndarray) -> list[str]:
    """Decode an array of bytes or str to a list of str."""
    return [v.decode("utf-8") if isinstance(v, bytes) else str(v) for v in values]


def _read_strings(node: h5py.Dataset | h5py.Group, label: str) -> list[str]:
    """Read a string array or AnnData categorical as a list of str.

    Parameters
    ----------
    node : h5py.Dataset or h5py.Group
        String dataset or categorical group (``categories``/``codes``).
    label : str
        Name used in error messages.

    Returns
    -------
    list of str
        Decoded values; missing categorical codes raise.
    """
    if isinstance(node, h5py.Dataset):
        return _decode(node[()])
    if "categories" in node and "codes" in node:
        categories = _decode(node["categories"][()])
        codes = np.asarray(node["codes"][()])
        if codes.size and (codes.min() < 0 or codes.max() >= len(categories)):
            raise ValueError(f"{label}: missing or invalid categorical codes")
        return [categories[int(c)] for c in codes]
    raise ValueError(f"{label}: unsupported encoding")


def _var_index(h5: h5py.File, group: str) -> list[str]:
    """Return the stripped index of a ``var`` dataframe group."""
    if group not in h5:
        raise ValueError(f"missing {group}")
    var = h5[group]
    key = var.attrs.get("_index", "_index")
    key = key.decode("utf-8") if isinstance(key, bytes) else str(key)
    if key not in var:
        raise ValueError(f"missing {group}/{key}")
    return [_strip_version(v) for v in _read_strings(var[key], f"{group}/{key}")]


def _read_manifest(mapping: Path) -> list[dict[str, str]]:
    """Read and schema-check the TSV manifest."""
    with mapping.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != COLUMNS:
            raise ValueError("mapping: unexpected TSV header")
        rows = list(reader)
    for i, row in enumerate(rows, start=2):
        if None in row or any(row[c] is None for c in COLUMNS):
            raise ValueError(f"mapping line {i}: wrong number of fields")
        if any(row[c] != row[c].strip() for c in COLUMNS):
            raise ValueError(f"mapping line {i}: surrounding whitespace")
    return rows


def _check_row(i: int, row: dict[str, str]) -> None:
    """Validate a single manifest row in isolation."""
    if not row["source_symbol"]:
        raise ValueError(f"mapping line {i}: empty source_symbol")
    if row["direction"] not in DIRECTIONS:
        raise ValueError(f"mapping line {i}: invalid direction")
    if not _ENSG_RE.match(row["stable_ensg"]):
        raise ValueError(f"mapping line {i}: invalid stable ENSG")
    versions = row["gencode_versions"].split(";")
    if not set(versions) <= VERSIONS or len(set(versions)) != len(versions):
        raise ValueError(f"mapping line {i}: invalid gencode_versions")
    flags = MATCH_FLAGS.get(row["match_type"])
    if flags is None:
        raise ValueError(f"mapping line {i}: invalid match_type")
    if (row["include_primary"], row["include_exact66"]) != flags:
        raise ValueError(f"mapping line {i}: flags inconsistent with match_type")
    absent = row["match_type"] == "absent_target"
    if absent != (row["target_feature_name"] == ""):
        raise ValueError(f"mapping line {i}: target_feature_name inconsistent")
    if row["match_type"] == "exact" and (
        row["source_symbol"] != row["target_feature_name"]
    ):
        raise ValueError(f"mapping line {i}: exact match with differing symbol")


def _count(rows: list[dict[str, str]]) -> dict[str, int]:
    """Aggregate gene totals per category and direction."""
    out: dict[str, int] = {}
    groups = {
        "source": rows,
        "primary": [r for r in rows if r["include_primary"] == "1"],
        **{m: [r for r in rows if r["match_type"] == m] for m in MATCH_FLAGS},
    }
    for name, members in groups.items():
        dirs = Counter(r["direction"] for r in members)
        out[f"{name}_total"] = len(members)
        out[f"{name}_up"] = dirs["up"]
        out[f"{name}_down"] = dirs["down"]
    return out


def validate_mapping(h5: h5py.File, mapping: Path) -> dict[str, int]:
    """Validate the frozen feature mapping against an H5AD file.

    Parameters
    ----------
    h5 : h5py.File
        Open H5AD file. Only ``raw/var`` and ``var`` are read.
    mapping : Path
        Local ``FEATURE_MAPPING.tsv`` manifest.

    Returns
    -------
    dict of str to int
        JSON-safe aggregate gene totals (``<category>_{total,up,down}``).

    Raises
    ------
    ValueError
        On any schema, count or target inconsistency.
    """
    rows = _read_manifest(mapping)
    for i, row in enumerate(rows, start=2):
        _check_row(i, row)
    for col in ("source_symbol", "stable_ensg"):
        if len({r[col] for r in rows}) != len(rows):
            raise ValueError(f"mapping: duplicate {col}")

    counts = _count(rows)
    for name, (total, up, down) in EXPECTED.items():
        got = (counts[f"{name}_total"], counts[f"{name}_up"], counts[f"{name}_down"])
        if got != (total, up, down):
            raise ValueError(f"mapping: {name} counts {got} != {(total, up, down)}")

    raw_ids = _var_index(h5, "raw/var")
    if len(set(raw_ids)) != len(raw_ids):
        raise ValueError("raw/var: duplicate stable ENSG after version stripping")
    if "feature_name" not in h5["raw/var"]:
        raise ValueError("missing raw/var/feature_name")
    raw_names = _read_strings(h5["raw/var/feature_name"], "raw/var/feature_name")
    if len(raw_names) != len(raw_ids):
        raise ValueError("raw/var: feature_name length mismatch")
    raw_pos = {ensg: k for k, ensg in enumerate(raw_ids)}

    var_ids = _var_index(h5, "var")
    if len(set(var_ids)) != len(var_ids):
        raise ValueError("var: duplicate stable ENSG after version stripping")
    if "feature_is_filtered" not in h5["var"]:
        raise ValueError("missing var/feature_is_filtered")
    filtered = np.asarray(h5["var/feature_is_filtered"][()])
    if filtered.dtype != np.bool_ or filtered.shape != (len(var_ids),):
        raise ValueError("var/feature_is_filtered: expected boolean per feature")
    var_pos = {ensg: k for k, ensg in enumerate(var_ids)}

    for i, row in enumerate(rows, start=2):
        ensg = row["stable_ensg"]
        if row["match_type"] == "absent_target":
            if ensg in raw_pos or ensg in var_pos:
                raise ValueError(f"mapping line {i}: absent target is present")
            continue
        if ensg not in raw_pos:
            raise ValueError(f"mapping line {i}: ENSG not in raw/var")
        if raw_names[raw_pos[ensg]] != row["target_feature_name"]:
            raise ValueError(f"mapping line {i}: raw feature_name mismatch")
        if ensg not in var_pos:
            raise ValueError(f"mapping line {i}: ENSG not in var")
        if bool(filtered[var_pos[ensg]]):
            raise ValueError(f"mapping line {i}: included feature is filtered")
    return counts
