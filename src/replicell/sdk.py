"""Portable Python SDK for the Replicell v0.4 research toolkit.

Thin, validated wrapper around the v0.3 Workbench pipeline
(``workbench.inputs.prepare`` -> ``workbench.engine.fit`` -> aggregate record).
No new statistics. Optional components (AnnData adapter, YAML project loader,
runtime resolver) are imported lazily so that importing ``replicell`` never
requires them. Errors are input-independent: messages never contain data
values. Nothing is logged or printed. Results are for research only.
"""

from __future__ import annotations

import copy
import csv
import datetime as dt
import hmac
import io
import json
import math
import os
import re
import stat
import uuid
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from replicell.workbench.diagnostics import CSV_FIELDS, flat_fields

__all__ = ["AnalysisResult", "Signature", "Study"]

MAX_FILE_BYTES = 32 * 1024 * 1024  # mirrors workbench.inputs.MAX_TEXT_BYTES
_SHA = re.compile(r"^[0-9a-f]{64}$")
_FORMULA_START = ("=", "+", "-", "@", "\t", "\r")
SUMMARY_FIELDS = (
    "title",
    "cell_type",
    "expected",
    "n_case",
    "n_control",
    "n_genes",
    "n_up",
    "n_down",
    "signature_total",
    "n_missing_genes",
    "covariates",
    "df",
    "estimate",
    "se",
    "ci_low",
    "ci_high",
    "p_value",
    "verdict",
    "r_version",
    "edger_version",
    "sandwich_version",
    "protocol_sha256",
    "created_utc",
    *CSV_FIELDS,
)
PathLike = str | os.PathLike[str]


# ------------------------------------------------------------------ helpers
def _read_text(path: object, what: str) -> str:
    """Read a bounded UTF-8 file; errors never echo the path or content."""
    if not isinstance(path, (str, os.PathLike)):
        raise ValueError(f"{what}: expected a file path")
    p = Path(path)
    try:
        if not p.is_file():
            raise ValueError(f"{what}: file not found")
        if p.stat().st_size > MAX_FILE_BYTES:
            raise ValueError(f"{what}: file too large")
        return p.read_text(encoding="utf-8")
    except UnicodeDecodeError:
        raise ValueError(f"{what}: file is not valid UTF-8") from None
    except OSError:
        raise ValueError(f"{what}: file could not be read") from None


def _pseudobulk_tables(adata: Any, **kwargs: Any) -> tuple[str, str, str]:  # noqa: ANN401
    """Lazy bridge to the optional AnnData adapter."""
    try:
        from replicell.anndata_input import pseudobulk_tables
    except ImportError:
        raise RuntimeError(
            "AnnData support is unavailable; install replicell[anndata]"
        ) from None
    return pseudobulk_tables(adata, **kwargs)


def _read_h5ad(path: PathLike) -> Any:  # noqa: ANN401
    """Load an H5AD file with the optional ``anndata`` dependency."""
    try:
        import anndata
    except ImportError:
        raise RuntimeError(
            "AnnData support is unavailable; install replicell[anndata]"
        ) from None
    p = Path(path)
    if not p.is_file():
        raise ValueError("h5ad: file not found")
    try:
        return anndata.read_h5ad(p)
    except Exception:  # noqa: BLE001 - any reader failure is an invalid input
        raise ValueError("h5ad: file could not be read") from None


def _load_study(path: PathLike) -> Any:  # noqa: ANN401
    """Lazy bridge to ``replicell.project.load_study``."""
    from replicell.project import load_study

    return load_study(path)


def _resolve_rscript(value: PathLike | None) -> Path:
    """Lazy bridge to ``replicell.runtime.resolve_rscript``."""
    from replicell.runtime import resolve_rscript

    try:
        return resolve_rscript(value)
    except (ValueError, RuntimeError, OSError, LookupError):
        raise RuntimeError("Rscript could not be resolved") from None


def _now_utc() -> str:
    return dt.datetime.now(dt.UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


_PRIVATE_MSG = "workspace: use a private workspace directory"


def _private_dir(path: Path) -> None:
    """Create ``path`` with mode 0700 or accept an existing private directory.

    Existing directories are never chmod-ed: they must be real directories
    owned by the current user with no group/world permission bits.
    """
    try:
        st = path.lstat()
    except FileNotFoundError:
        try:
            path.mkdir(mode=0o700)
            st = path.lstat()
        except OSError:
            raise ValueError("workspace: directory could not be created") from None
    except OSError:
        raise ValueError(_PRIVATE_MSG) from None
    if stat.S_ISLNK(st.st_mode):
        raise ValueError("workspace: symbolic links are not allowed")
    if not stat.S_ISDIR(st.st_mode):
        raise ValueError("workspace: not a directory")
    if st.st_mode & 0o077 or (hasattr(os, "getuid") and st.st_uid != os.getuid()):
        raise ValueError(_PRIVATE_MSG)


def _private_workspace(workspace: PathLike) -> Path:
    """Validate or create a private workspace and its ``runs`` directory.

    Called before ``History`` so that History's own mkdir/chmod is a no-op on
    already-private directories; no existing permissions are ever changed.
    """
    if not isinstance(workspace, (str, os.PathLike)):
        raise ValueError("workspace: expected a directory path")
    ws = Path(workspace)
    if not ws.is_symlink() and not ws.exists() and not ws.parent.is_dir():
        raise ValueError("workspace: parent directory does not exist")
    _private_dir(ws)
    _private_dir(ws / "runs")
    return ws


def _csv_cell(value: object) -> str:
    """Render one summary cell; text cells are neutralised against formulas."""
    if isinstance(value, bool) or value is None:
        text = "" if value is None else str(value).lower()
    elif isinstance(value, (int, float)):
        return repr(value) if math.isfinite(value) else ""
    elif isinstance(value, list):
        text = ";".join(str(v) for v in value)
    else:
        text = str(value)
    if text.startswith(_FORMULA_START):
        text = "'" + text
    return text


def _write_new(path: Path, text: str) -> None:
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
        handle.write(text)


# ------------------------------------------------------------------ public
@dataclass(frozen=True)
class Signature:
    """External gene signature as ``gene,direction`` CSV/TSV text.

    Attributes
    ----------
    text : str
        Raw table text; validated when a study is audited.
    """

    text: str

    def __post_init__(self) -> None:
        """Reject non-text signatures."""
        if not isinstance(self.text, str):
            raise ValueError("signature: expected text")

    @classmethod
    def from_file(cls, path: PathLike) -> Signature:
        """Read a ``gene,direction`` CSV/TSV file.

        Parameters
        ----------
        path : str or PathLike
            Local signature file.

        Returns
        -------
        Signature
        """
        return cls(_read_text(path, "signature"))


def _signature_text(signature: object) -> str:
    if isinstance(signature, Signature):
        return signature.text
    return _read_text(signature, "signature")


@dataclass(frozen=True)
class Study:
    """One validated-on-demand study: pseudobulk texts plus protocol labels.

    Inputs are snapshotted as immutable text at construction, so later
    changes to source files or AnnData objects do not affect the study.
    """

    title: str
    cell_type: str
    expected: str
    _counts: str = field(repr=False)
    _donors: str = field(repr=False)
    _signature: str = field(repr=False)
    _cells: str | None = field(default=None, repr=False)

    def __post_init__(self) -> None:
        """Type-check fields (content is validated by ``audit``)."""
        for name in ("title", "cell_type", "expected"):
            if not isinstance(getattr(self, name), str):
                raise ValueError(f"{name}: expected text")
        if self.expected not in ("positive", "negative"):
            raise ValueError("expected: must be 'positive' or 'negative'")
        for name in ("_counts", "_donors", "_signature"):
            if not isinstance(getattr(self, name), str):
                raise ValueError("study inputs must be text")
        if self._cells is not None and not isinstance(self._cells, str):
            raise ValueError("study inputs must be text")

    # ---------------------------------------------------------- constructors
    @classmethod
    def from_files(
        cls,
        *,
        counts: PathLike,
        donors: PathLike,
        signature: PathLike | Signature,
        title: str,
        cell_type: str,
        expected: str,
    ) -> Study:
        """Build a study from pseudobulk counts, donor table and signature files.

        Returns
        -------
        Study
        """
        return cls(
            title=title,
            cell_type=cell_type,
            expected=expected,
            _counts=_read_text(counts, "counts"),
            _donors=_read_text(donors, "donors"),
            _signature=_signature_text(signature),
        )

    @classmethod
    def from_anndata(
        cls,
        adata: Any,  # noqa: ANN401 - AnnData object or H5AD path
        *,
        signature: PathLike | Signature,
        title: str,
        cell_type: str,
        expected: str,
        donor: str,
        group: str,
        cell_type_key: str,
        case: str,
        control: str,
        layer: str,
        covariates: Sequence[str] = (),
        gene_key: str | None = None,
    ) -> Study:
        """Build a study by pseudobulking an in-memory AnnData or H5AD file.

        Requires the optional ``replicell[anndata]`` extra. ``cell_type`` is
        both the label and the exact population filter.

        Returns
        -------
        Study
        """
        sig = _signature_text(signature)
        if isinstance(adata, (str, os.PathLike)):
            adata = _read_h5ad(adata)
        if isinstance(covariates, str):
            raise ValueError("covariates: expected a sequence of names")
        counts, donors, cells = _pseudobulk_tables(
            adata,
            cell_type=cell_type,
            donor=donor,
            group=group,
            cell_type_key=cell_type_key,
            case=case,
            control=control,
            layer=layer,
            covariates=tuple(covariates),
            gene_key=gene_key,
        )
        if not all(isinstance(t, str) for t in (counts, donors, cells)):
            raise RuntimeError("AnnData adapter returned an invalid result")
        return cls(
            title=title,
            cell_type=cell_type,
            expected=expected,
            _counts=counts,
            _donors=donors,
            _signature=sig,
            _cells=cells,
        )

    @classmethod
    def from_yaml(cls, path: PathLike) -> Study:
        """Load a ``replicell.yaml`` project via ``replicell.project.load_study``.

        Returns
        -------
        Study
        """
        study = _load_study(path)
        if not isinstance(study, Study):
            raise RuntimeError("project loader returned an invalid study")
        return study

    # ---------------------------------------------------------- operations
    def _payload(self) -> dict[str, object]:
        cells = {} if self._cells is None else {"cells": self._cells}
        return {
            **cells,
            "counts": self._counts,
            "donors": self._donors,
            "signature": self._signature,
            "title": self.title,
            "cell_type": self.cell_type,
            "expected": self.expected,
        }

    def _prepare(self) -> Any:  # noqa: ANN401
        from replicell.workbench import inputs

        return inputs.prepare(self._payload())

    def audit(self) -> dict[str, Any]:
        """Validate the inputs and return a fresh plain audit dict.

        The ``protocol_sha256`` binds the analysis matrix, donor labels,
        signature and labels; it does not attest raw-H5AD lineage.

        Returns
        -------
        dict
        """
        return copy.deepcopy(dict(self._prepare().audit))

    def run(
        self,
        *,
        protocol_sha256: str,
        confirmed: bool,
        rscript: PathLike | None = None,
        workspace: PathLike | None = None,
    ) -> AnalysisResult:
        """Revalidate, check the lock, fit and return an aggregate result.

        Parameters
        ----------
        protocol_sha256 : str
            Digest from a prior :meth:`audit`; must match the recomputed one.
        confirmed : bool
            Must be literally ``True`` (independent donors, external
            signature and coverage confirmed by the user).
        rscript : str or PathLike, optional
            Explicit ``Rscript``; otherwise resolved by ``replicell.runtime``.
        workspace : str or PathLike, optional
            Private directory for the run history. ``None`` persists nothing.

        Returns
        -------
        AnalysisResult

        Raises
        ------
        ValueError
            Invalid inputs, missing confirmation or stale lock.
        RuntimeError
            Engine unavailable or invalid fit.
        """
        if confirmed is not True:
            raise ValueError(
                "confirm independent donors, external signature and coverage"
            )
        if not isinstance(protocol_sha256, str) or not _SHA.match(protocol_sha256):
            raise ValueError("protocol_sha256: run the audit first")
        prepared = self._prepare()
        audit = copy.deepcopy(dict(prepared.audit))
        if not hmac.compare_digest(str(audit["protocol_sha256"]), protocol_sha256):
            raise ValueError("inputs or settings changed since the audit; audit again")
        ws = _private_workspace(workspace) if workspace is not None else None
        exe = _resolve_rscript(rscript)

        from replicell.workbench import engine
        from replicell.workbench.history import (
            RECORD_KEYS_V7,
            History,
            valid_new_fit,
            valid_record,
        )

        try:
            fit = engine.fit(prepared, exe)
        except RuntimeError:
            raise
        except Exception:  # noqa: BLE001 - fail closed without details
            raise RuntimeError("statistical engine failed") from None
        if not valid_new_fit(fit, audit):
            raise RuntimeError("the fit returned an invalid result")
        created = _now_utc()
        if ws is not None:
            try:
                record = History(ws).save(audit, fit, created)
            except OSError:
                raise RuntimeError("run could not be saved") from None
        else:
            record = {"id": uuid.uuid4().hex, "created_utc": created, **audit, **fit}
            if set(record) != RECORD_KEYS_V7 or not valid_record(record):
                raise RuntimeError("run record failed validation")
        return AnalysisResult(record)


class AnalysisResult:
    """Aggregate result of one run (same flat record as the Workbench).

    Parameters
    ----------
    record : dict
        A valid stored run record; it is deep-copied.
    """

    def __init__(self, record: dict[str, Any]) -> None:
        """Validate and snapshot ``record``."""
        from replicell.workbench.history import valid_record

        if not valid_record(record):
            raise ValueError("invalid run record")
        self._record: dict[str, Any] = copy.deepcopy(dict(record))

    @property
    def record(self) -> dict[str, Any]:
        """Return a copy of the flat aggregate record."""
        return copy.deepcopy(self._record)

    def to_dict(self) -> dict[str, Any]:
        """Return a copy of the flat aggregate record."""
        return self.record

    def __repr__(self) -> str:
        """Short, data-free representation."""
        return f"AnalysisResult(verdict={self._record['verdict']!r})"

    def export(self, directory: PathLike) -> Path:
        """Write ``result.json`` and ``summary.csv`` into a new directory.

        Run IDs are omitted. JSON keeps robustness (planning, LOO); the CSV
        holds primary fields only, neutralised against spreadsheet formulas.

        Parameters
        ----------
        directory : str or PathLike
            Must not exist; its parent must exist.

        Returns
        -------
        Path
            The created directory.
        """
        if not isinstance(directory, (str, os.PathLike)):
            raise ValueError("output: expected a directory path")
        out = Path(directory)
        if out.exists() or out.is_symlink():
            raise ValueError("output: directory already exists")
        try:
            out.mkdir(mode=0o700)
        except OSError:
            raise ValueError("output: directory could not be created") from None
        public = {k: v for k, v in self._record.items() if k != "id"}
        row = dict(public)
        row |= flat_fields(public.get("diagnostics"))
        row["n_missing_genes"] = len(public["missing_genes"])
        buf = io.StringIO()
        writer = csv.writer(buf, lineterminator="\n")
        writer.writerow(SUMMARY_FIELDS)
        writer.writerow([_csv_cell(row[k]) for k in SUMMARY_FIELDS])
        _write_new(
            out / "result.json",
            json.dumps(public, allow_nan=False, indent=2, sort_keys=True) + "\n",
        )
        _write_new(out / "summary.csv", buf.getvalue())
        return out
