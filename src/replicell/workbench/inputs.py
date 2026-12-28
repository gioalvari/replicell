"""Input validation and normalisation for the local workbench (v0.2).

Implements the ``replicell.workbench.inputs`` boundary of
``docs/workbench-contract.md``: :func:`prepare` validates one audit/run payload
(counts, donors, signature texts plus public labels), returns a
:class:`Prepared` with a plain-dict ``audit`` and writes private normalised TSVs
under pseudonyms (genes ``G000001``..., donors ``D001``...).

No outcome contrast is computed here. Error messages never contain input
values; the audit contains donor-free aggregates, covariate column names and
unmapped signature gene IDs only.
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import os
import re
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import cast

import numpy as np

__all__ = ["METHOD_VERSION", "Prepared", "prepare"]

METHOD_VERSION = (
    "replicell-workbench-0.9/score-tmm-logcpm2-control/ols-hc2-satterthwaite/"
    "robustness-2/diagnostics-2"
)

MAX_TEXT_BYTES = 32 * 1024 * 1024
MAX_DONORS = 200
MAX_GENES = 60_000
MAX_ENTRIES = 4_000_000
MAX_COVARIATES = 5
MIN_PER_GROUP = 4
MIN_DF = 3
MIN_BACKGROUND = 100
WARN_BACKGROUND = 1_000
WARN_PER_GROUP = 10
MAX_COUNT = 10**12  # per entry; keeps column sums exact in float64 (< 2**53)
MAX_ID_LEN = 200
MAX_COV_NAME = 40
MAX_LEVERAGE = 0.99
PARTIAL_WARN = 0.2
TITLE_MAX = 100
CELL_TYPE_MAX = 80

GROUPS = ("case", "control")
DIRECTIONS = ("up", "down")
EXPECTED = ("positive", "negative")
TEXT_KEYS = ("counts", "donors", "signature")
LABEL_KEYS = ("title", "cell_type", "expected")
RUN_KEYS = ("confirmed", "protocol_sha256")

_INT_RE = re.compile(r"^[0-9]+$")
_NUM_RE = re.compile(r"^[+-]?([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][+-]?[0-9]+)?$")

WARN_INDEPENDENCE = (
    "Donor independence is not checked automatically: each donor must be a "
    "distinct person, with no repeated or paired samples."
)
WARN_OVERLAP = (
    "Possible overlap with the cohort that produced the signature is not "
    "checked; overlapping donors would bias the test towards confirmation."
)
WARN_EXPLORATORY = (
    "Exploratory analysis: not a preregistration and not a clinical classifier."
)


def _fail(msg: str) -> None:
    raise ValueError(msg)


# --------------------------------------------------------------------- parsing
def _text(payload: dict[str, object], key: str) -> str:
    value = payload.get(key)
    if not isinstance(value, str):
        _fail(f"{key}: expected a text value")
    value = cast(str, value)
    try:
        size = len(value.encode("utf-8"))
    except UnicodeEncodeError:
        _fail(f"{key}: text is not valid UTF-8")
    if size > MAX_TEXT_BYTES:
        _fail(f"{key}: text too large")
    if "\x00" in value:
        _fail(f"{key}: text contains a NUL character")
    return value


def _table(text: str, name: str, max_rows: int) -> tuple[list[str], list[list[str]]]:
    """Parse CSV/TSV text into a stripped header and rows of stripped cells."""
    if text.startswith("\ufeff"):
        text = text[1:]
    first = text.split("\n", 1)[0]
    delim = "\t" if "\t" in first else ","
    reader = csv.reader(io.StringIO(text, newline=""), delimiter=delim, strict=True)
    rows: list[list[str]] = []
    trailing_blank = False
    try:
        for raw in reader:
            if not raw or all(c.strip() == "" for c in raw):
                trailing_blank = True
                continue
            if trailing_blank:
                _fail(f"{name}: blank line inside the table")
            rows.append([c.strip() for c in raw])
            if len(rows) > max_rows + 1:
                _fail(f"{name}: too many rows")
    except csv.Error:
        _fail(f"{name}: malformed CSV/TSV")
    if not rows:
        _fail(f"{name}: empty table")
    header, body = rows[0], rows[1:]
    if not body:
        _fail(f"{name}: no data rows")
    if any(len(r) != len(header) for r in body):
        _fail(f"{name}: rows have a different number of fields than the header")
    if any(c == "" for r in body for c in r):
        _fail(f"{name}: blank cells are not allowed")
    if any(c == "" for c in header):
        _fail(f"{name}: blank column name")
    if len(set(header)) != len(header):
        _fail(f"{name}: duplicate column names")
    return header, body


def _check_ids(ids: Sequence[str], what: str) -> None:
    if len(set(ids)) != len(ids):
        _fail(f"{what}: duplicate identifiers")
    for i in ids:
        if len(i) > MAX_ID_LEN or not i.isprintable():
            _fail(f"{what}: identifiers must be printable, at most {MAX_ID_LEN} chars")


def _label(payload: dict[str, object], key: str, limit: int) -> str:
    v = payload.get(key)
    if not isinstance(v, str) or not 1 <= len(v) <= limit or not v.isprintable():
        _fail(f"{key}: must be 1-{limit} printable characters")
    v = cast(str, v)
    if v.strip() == "":
        _fail(f"{key}: must not be blank")
    return v


# --------------------------------------------------------------------- tables
def _parse_counts(text: str) -> tuple[list[str], list[str], np.ndarray]:
    header, body = _table(text, "counts", MAX_GENES)
    if header[0] != "gene":
        _fail("counts: first column must be named 'gene'")
    donors = header[1:]
    if len(donors) > MAX_DONORS:
        _fail(f"counts: more than {MAX_DONORS} donors")
    if len(body) > MAX_GENES:
        _fail(f"counts: more than {MAX_GENES} genes")
    if len(donors) * len(body) > MAX_ENTRIES:
        _fail(f"counts: more than {MAX_ENTRIES} count entries")
    genes = [r[0] for r in body]
    _check_ids(donors, "counts donors")
    _check_ids(genes, "counts genes")
    vals = [c for r in body for c in r[1:]]
    if not all(_INT_RE.match(c) for c in vals):
        _fail("counts: values must be raw nonnegative integers")
    if any(len(c.lstrip("0")) > 13 for c in vals):
        _fail("counts: count value too large")
    mat = np.array([int(c) for c in vals], dtype=np.int64).reshape(
        len(genes), len(donors)
    )
    if mat.size and int(mat.max()) > MAX_COUNT:
        _fail("counts: count value too large")
    lib = mat.sum(axis=0)
    if np.any(lib <= 0):
        _fail("counts: every donor library must have a positive total")
    if float(lib.max()) >= 2.0**53:
        _fail("counts: library size too large")
    return genes, donors, mat


def _parse_donors(text: str) -> tuple[list[str], list[str], list[str], np.ndarray]:
    header, body = _table(text, "donors", MAX_DONORS)
    if header[:2] != ["donor", "group"]:
        _fail("donors: first columns must be 'donor,group'")
    covs = header[2:]
    if len(covs) > MAX_COVARIATES:
        _fail(f"donors: at most {MAX_COVARIATES} adjustment columns")
    for c in covs:
        if len(c) > MAX_COV_NAME or not c.isprintable():
            _fail(
                f"donors: adjustment column names must be printable, max {MAX_COV_NAME}"
            )
    if len(body) > MAX_DONORS:
        _fail(f"donors: more than {MAX_DONORS} donors")
    ids = [r[0] for r in body]
    _check_ids(ids, "donors")
    groups = [r[1] for r in body]
    if not all(g in GROUPS for g in groups):
        _fail("donors: group must be 'case' or 'control'")
    raw = [r[2:] for r in body]
    if not all(_NUM_RE.match(c) for r in raw for c in r):
        _fail("donors: adjustment values must be numeric (no categories or missing)")
    x = np.array([[float(c) for c in r] for r in raw], dtype=float).reshape(
        len(body), len(covs)
    )
    if not np.all(np.isfinite(x)):
        _fail("donors: adjustment values must be finite")
    return ids, groups, covs, x


def _parse_signature(text: str) -> list[tuple[str, str]]:
    header, body = _table(text, "signature", MAX_GENES)
    if header != ["gene", "direction"]:
        _fail("signature: columns must be exactly 'gene,direction'")
    genes = [r[0] for r in body]
    _check_ids(genes, "signature genes")
    if not all(r[1] in DIRECTIONS for r in body):
        _fail("signature: direction must be 'up' or 'down'")
    return [(r[0], r[1]) for r in body]


# --------------------------------------------------------------------- design
def _design(case: np.ndarray, x: np.ndarray) -> tuple[int, float]:
    """Return residual df and max leverage; raise on rank deficiency."""
    n = case.shape[0]
    cols = [np.ones(n), case.astype(float)]
    for j in range(x.shape[1]):
        v = x[:, j]
        sd = float(v.std())
        if not sd > 0:
            _fail("design: an adjustment column is constant")
        cols.append((v - v.mean()) / sd)  # scaling for numerical rank only
    xm = np.column_stack(cols)
    if np.linalg.matrix_rank(xm) < xm.shape[1]:
        _fail("design: the design matrix is rank deficient")
    df = n - xm.shape[1]
    if df < MIN_DF:
        _fail(f"design: fewer than {MIN_DF} residual degrees of freedom")
    q, _ = np.linalg.qr(xm)
    lev = float((q**2).sum(axis=1).max())
    if lev >= MAX_LEVERAGE:
        _fail("design: a donor has leverage approaching one")
    return df, lev


# --------------------------------------------------------------------- result
@dataclass(frozen=True)
class Prepared:
    """Validated, pseudonymised inputs ready for the engine.

    Attributes
    ----------
    audit : dict
        Plain JSON-serialisable audit record (contract fields).
    """

    audit: dict[str, object]
    _counts: np.ndarray = field(repr=False)
    _groups: tuple[str, ...] = field(repr=False)
    _covariates: np.ndarray = field(repr=False)
    _signature: tuple[tuple[int, str], ...] = field(repr=False)
    _cells: tuple[int, ...] | None = field(default=None, repr=False)

    @property
    def has_cells(self) -> bool:
        """Whether cells per donor are known (AnnData input only)."""
        return self._cells is not None

    def write(self, directory: Path) -> None:
        """Write ``counts.tsv``, ``donors.tsv``, ``signature.tsv``, known ``cells.tsv``.

        Parameters
        ----------
        directory : Path
            Existing directory or a new one (created 0700). Files are created
            exclusively with mode 0600; existing files are never overwritten.
        """
        directory = Path(directory)
        names = ("counts.tsv", "donors.tsv", "signature.tsv", "cells.tsv")
        if directory.exists():
            if not directory.is_dir():
                _fail("output path is not a directory")
            if any((directory / n).exists() for n in names):
                _fail("output files already exist")
        else:
            directory.mkdir(mode=0o700, parents=False)
        n_genes, n_donors = self._counts.shape
        dons = [f"D{i + 1:03d}" for i in range(n_donors)]
        lines = ["\t".join(["gene", *dons])]
        for g in range(n_genes):
            lines.append(
                "\t".join([f"G{g + 1:06d}", *map(str, self._counts[g].tolist())])
            )
        k = self._covariates.shape[1]
        dl = ["\t".join(["donor", "group", *[f"cov{j + 1}" for j in range(k)]])]
        for i in range(n_donors):
            covs = [repr(float(v)) for v in self._covariates[i]]
            dl.append("\t".join([dons[i], self._groups[i], *covs]))
        sl = ["gene\tdirection"] + [f"G{g + 1:06d}\t{d}" for g, d in self._signature]
        tables = [lines, dl, sl]
        if self._cells is not None:
            tables.append(
                ["donor\tcells"]
                + [f"{d}\t{n}" for d, n in zip(dons, self._cells, strict=True)]
            )
        for name, rows in zip(names, tables, strict=False):
            fd = os.open(directory / name, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
            with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
                fh.write("\n".join(rows) + "\n")


def _parse_cells(text: str, donors: list[str]) -> tuple[int, ...]:
    """Parse cells per donor and return them in counts-column order."""
    header, body = _table(text, "cells", MAX_DONORS)
    ids = [r[0] for r in body]
    if header != ["donor", "cells"] or sorted(ids) != sorted(donors):
        _fail("cells: must list every donor once")
    if not all(re.fullmatch(r"[1-9][0-9]{0,11}", r[1]) for r in body):
        _fail("cells: values must be positive integers")
    by_id = {r[0]: int(r[1]) for r in body}
    return tuple(by_id[d] for d in donors)


def _digest(texts: dict[str, str], labels: dict[str, str]) -> str:
    body = {
        "method_version": METHOD_VERSION,
        "inputs_sha256": {
            k: hashlib.sha256(texts[k].encode("utf-8")).hexdigest() for k in texts
        },
        "labels": labels,
    }
    canon = json.dumps(body, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(canon.encode("ascii")).hexdigest()


def prepare(payload: dict[str, object]) -> Prepared:
    """Validate an audit/run payload and build the normalised inputs.

    Parameters
    ----------
    payload : dict
        ``counts``, ``donors``, ``signature`` (file texts), ``title``,
        ``cell_type``, ``expected``; ``confirmed`` and ``protocol_sha256`` are
        tolerated (run requests) and do not affect the digest. Optional
        ``cells`` (donor, cells) is used for balance diagnostics only.

    Returns
    -------
    Prepared
        Audit record and private normalised data.

    Raises
    ------
    ValueError
        With an input-independent message on any invalid input.
    """
    if not isinstance(payload, dict):
        _fail("payload must be an object")
    allowed = set(TEXT_KEYS) | set(LABEL_KEYS) | set(RUN_KEYS) | {"cells"}
    if set(payload) - allowed:
        _fail("payload contains unknown fields")
    texts = {k: _text(payload, k) for k in TEXT_KEYS}
    if payload.get("cells") is not None:
        texts["cells"] = _text(payload, "cells")
    title = _label(payload, "title", TITLE_MAX)
    cell_type = _label(payload, "cell_type", CELL_TYPE_MAX)
    expected = payload.get("expected")
    if expected not in EXPECTED:
        _fail("expected: must be 'positive' or 'negative'")
    expected = cast(str, expected)

    genes, cdonors, mat = _parse_counts(texts["counts"])
    ddonors, groups, covs, x = _parse_donors(texts["donors"])
    sig = _parse_signature(texts["signature"])
    cells = _parse_cells(texts["cells"], cdonors) if "cells" in texts else None

    if len(ddonors) != len(cdonors) or set(ddonors) != set(cdonors):
        _fail("donors and counts columns must contain exactly the same donor IDs")
    order = {d: i for i, d in enumerate(ddonors)}
    idx = np.array([order[d] for d in cdonors])  # align donor rows to counts columns
    groups_c = tuple(groups[i] for i in idx)
    x_c = x[idx]
    case = np.array([g == "case" for g in groups_c])
    n_case, n_control = int(case.sum()), int((~case).sum())
    if min(n_case, n_control) < MIN_PER_GROUP:
        _fail(f"donors: need at least {MIN_PER_GROUP} donors in each group")
    df, _lev = _design(case, x_c)

    gpos = {g: i for i, g in enumerate(genes)}
    mapped = [(gpos[g], d) for g, d in sig if g in gpos]
    missing = [g for g, _ in sig if g not in gpos]
    n_up = sum(d == "up" for _, d in mapped)
    n_down = sum(d == "down" for _, d in mapped)
    if n_up == 0 or n_down == 0:
        _fail("signature: both 'up' and 'down' arms need at least one gene in counts")
    background = len(genes) - len(mapped)
    if background < MIN_BACKGROUND:
        _fail(f"counts: need at least {MIN_BACKGROUND} background genes")

    warnings = [WARN_INDEPENDENCE, WARN_OVERLAP, WARN_EXPLORATORY]
    if missing:
        frac = len(missing) / len(sig)
        warnings.append(
            f"Partial coverage: {len(missing)} of {len(sig)} signature genes are "
            "not in counts and are omitted (no imputation)."
        )
        if frac > PARTIAL_WARN:
            warnings.append(
                "More than 20% of the signature is missing; transport may be weak."
            )
    if min(n_case, n_control) < WARN_PER_GROUP:
        warnings.append(f"Small sample: fewer than {WARN_PER_GROUP} donors in a group.")
    if background < WARN_BACKGROUND:
        warnings.append(
            f"Small background: fewer than {WARN_BACKGROUND} non-signature genes."
        )
    zero = mat.sum(axis=1) == 0
    n_zero_sig = sum(bool(zero[g]) for g, _ in mapped)
    if n_zero_sig:
        warnings.append(
            f"{n_zero_sig} mapped signature genes have zero total counts "
            "(kept in the score, excluded from TMM)."
        )
    for arm in DIRECTIONS:
        if all(zero[g] for g, d in mapped if d == arm):
            warnings.append(
                f"All mapped '{arm}' genes have zero counts; "
                "the score may be degenerate."
            )
    if df < 10:
        warnings.append(
            "Few residual degrees of freedom (<10); the interval may be unstable."
        )

    labels = {"title": title, "cell_type": cell_type, "expected": expected}
    audit: dict[str, object] = {
        "title": title,
        "cell_type": cell_type,
        "expected": expected,
        "n_case": n_case,
        "n_control": n_control,
        "n_genes": len(genes),
        "n_up": n_up,
        "n_down": n_down,
        "signature_total": len(sig),
        "missing_genes": missing,
        "covariates": list(covs),
        "df": int(df),
        "warnings": warnings,
        "protocol_sha256": _digest(texts, labels),
    }
    return Prepared(audit, mat, groups_c, x_c, tuple(mapped), cells)
