"""Research-only multi-study replication over a YAML manifest.

The audit is a pure read of an immutable input snapshot. A run recomputes the
snapshot, requires an explicit literal confirmation and the exact protocol
digest, refuses any blocker, fits every study and exports one new private
directory. Nothing is written on failure and no paths or identifiers are
printed.
"""

from __future__ import annotations

import csv
import hashlib
import hmac
import io
import json
import os
import shutil
from pathlib import Path
from typing import Any

from replicell.workbench.diagnostics import CSV_FIELDS, flat_fields

DIR_MODE = 0o700
FILE_MODE = 0o600
ESTIMATE_FIELDS = (
    "estimate",
    "se",
    "df",
    "p_value",
    "ci_low",
    "ci_high",
    "verdict",
    "r_version",
    "edger_version",
    "sandwich_version",
)
RUNTIME_FIELDS = ("r_version", "edger_version", "sandwich_version")
ROW_FIELDS = (
    "label",
    "protocol_sha256",
    "n_case",
    "n_control",
    "cell_type",
    "expected",
    "n_up",
    "n_down",
    "signature_total",
    *ESTIMATE_FIELDS,
    *CSV_FIELDS,
)
LOO_FIELDS = ("omitted", "estimate", "ci_low", "ci_high", "tau2")
CAVEAT = (
    "Research use only; not for clinical decisions. Independence and "
    "comparability are manual reviews recorded by the user, not verified "
    "automatically."
)
PROXY_CAVEAT = (
    "Partial proxy: at least one study measured only part of the signature "
    "(n_up + n_down < signature_total), so its score covers a subset of the "
    "genes and pooled results are indicative only."
)


class MultiStudyError(RuntimeError):
    """Raised when a multi-study audit or run is refused or fails."""


def audit_many(path: str | Path) -> dict[str, Any]:
    """Audit a multi-study manifest without fitting.

    Parameters
    ----------
    path : str or Path
        YAML manifest.

    Returns
    -------
    dict
        Aggregate audit with blockers and the manifest protocol digest.
    """
    from replicell import multi_audit

    audit, _ = multi_audit.snapshot(path)
    return audit


def _safe_cell(value: object) -> object:
    if isinstance(value, str):
        try:
            float(value)
        except ValueError:
            pass
        else:
            return value
    if isinstance(value, str) and value[:1] in ("=", "+", "-", "@", "\t", "\r"):
        return "'" + value
    return value


def _csv(fields: tuple[str, ...], rows: list[dict[str, Any]]) -> str:
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=fields, extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: _safe_cell(row.get(k)) for k in fields})
    return buf.getvalue()


def _write(path: Path, text: str) -> None:
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, FILE_MODE)
    with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
        handle.write(text)


def _partial(row: dict[str, Any]) -> bool:
    try:
        return int(row["n_up"]) + int(row["n_down"]) < int(row["signature_total"])
    except (KeyError, TypeError, ValueError):
        return True


def _caveats(rows: list[dict[str, Any]]) -> list[str]:
    notes = [CAVEAT]
    if any(_partial(r) for r in rows):
        notes.append(PROXY_CAVEAT)
    return notes


def run_many(
    path: str | Path,
    *,
    protocol_sha256: str,
    confirmed: bool,
    output: str | Path,
    rscript: str | Path | None = None,
) -> dict[str, Any]:
    """Fit every study of a locked manifest and export a new result directory.

    Parameters
    ----------
    path : str or Path
        YAML manifest.
    protocol_sha256 : str
        Digest returned by :func:`audit_many`; must match exactly.
    confirmed : bool
        Must be the literal ``True``.
    output : str or Path
        New directory to create; must not exist (nor be a dangling link).
    rscript : str or Path, optional
        Rscript executable forwarded to each study fit.

    Returns
    -------
    dict
        Synthesised result.
    """
    if confirmed is not True:
        raise MultiStudyError("run requires explicit confirmation")
    from replicell import multi_audit

    audit, studies = multi_audit.snapshot(path)
    rows_in = _check_locked(audit, studies, protocol_sha256, confirmed)
    out = Path(output)
    if os.path.lexists(out):
        raise MultiStudyError("output already exists")
    result = _fit(audit, studies, rows_in, rscript)
    files = export_texts(result)

    if os.path.lexists(out):
        raise MultiStudyError("output already exists")
    os.mkdir(out, DIR_MODE)
    try:
        os.chmod(out, DIR_MODE)
        for name, text in files.items():
            _write(out / name, text)
        sums = "".join(
            f"{hashlib.sha256(text.encode()).hexdigest()}  {name}\n"
            for name, text in sorted(files.items())
        )
        _write(out / "SHA256SUMS", sums)
    except BaseException:
        shutil.rmtree(out, ignore_errors=True)
        raise
    return result


def run_snapshot(
    audit: dict[str, Any],
    studies: list[Any],
    *,
    protocol_sha256: str,
    confirmed: bool,
    rscript: str | Path | None = None,
) -> dict[str, Any]:
    """Fit a server-built snapshot in memory; nothing is written.

    Internal, server-side only: ``audit`` and ``studies`` must come from
    :func:`replicell.multi_audit.snapshot_studies` (never from a client).

    Parameters
    ----------
    audit : dict
        Aggregate audit of the snapshot.
    studies : list of Study
        In-memory studies, same order as ``audit["studies"]``.
    protocol_sha256 : str
        Must match the audit digest exactly.
    confirmed : bool
        Must be the literal ``True``.
    rscript : str or Path, optional
        Rscript executable forwarded to each study fit.

    Returns
    -------
    dict
        Synthesised result (same shape as :func:`run_many`).
    """
    if confirmed is not True:
        raise MultiStudyError("run requires explicit confirmation")
    rows_in = _check_locked(audit, studies, protocol_sha256, confirmed)
    return _fit(audit, studies, rows_in, rscript)


def _check_locked(
    audit: object, studies: object, protocol_sha256: object, confirmed: object
) -> list[dict[str, Any]]:
    if confirmed is not True:
        raise MultiStudyError("run requires explicit confirmation")
    if not isinstance(audit, dict) or not isinstance(studies, list):
        raise MultiStudyError("study snapshot is inconsistent")
    expected = audit.get("protocol_sha256")
    if (
        not isinstance(expected, str)
        or not expected
        or not isinstance(protocol_sha256, str)
        or not hmac.compare_digest(expected.encode(), protocol_sha256.encode())
    ):
        raise MultiStudyError("protocol digest does not match the current manifest")
    if audit.get("blockers"):
        raise MultiStudyError("manifest has blockers; run the audit")
    rows_in = audit.get("studies")
    if (
        not isinstance(rows_in, list)
        or len(rows_in) != len(studies)
        or len(studies) < 2
        or not all(isinstance(r, dict) for r in rows_in)
    ):
        raise MultiStudyError("study snapshot is inconsistent")
    return list(rows_in)


def _fit(
    audit: dict[str, Any],
    studies: list[Any],
    rows_in: list[dict[str, Any]],
    rscript: str | Path | None,
) -> dict[str, Any]:
    fits: list[dict[str, Any]] = []
    for row, study in zip(rows_in, studies, strict=True):
        digest = str(row["protocol_sha256"])
        try:
            fit = study.run(
                protocol_sha256=digest, confirmed=True, rscript=rscript, workspace=None
            ).to_dict()
        except Exception:  # noqa: BLE001 - abort, no partial output or details
            raise MultiStudyError("a study fit failed; nothing was written") from None
        if not isinstance(fit, dict) or fit.get("protocol_sha256") != digest:
            raise MultiStudyError("a study fit used a different protocol")
        fits.append(fit)
    runtimes = {tuple(f.get(k) for k in RUNTIME_FIELDS) for f in fits}
    if len(runtimes) != 1 or not all(
        isinstance(v, str) and v.strip() for v in next(iter(runtimes))
    ):
        raise MultiStudyError("studies ran under different runtime versions")

    rows = [
        {
            **row,
            **{k: fit.get(k) for k in ESTIMATE_FIELDS},
            "diagnostics": fit.get("diagnostics"),
        }
        for row, fit in zip(rows_in, fits, strict=True)
    ]
    from replicell import meta

    synth = meta.synthesize(rows)
    notes = [*list(synth.get("notes") or []), *_caveats(rows)]
    return {
        "title": audit.get("title"),
        "contrast": audit.get("contrast"),
        "expected": audit.get("expected", rows_in[0].get("expected")),
        "protocol_sha256": audit["protocol_sha256"],
        "method_version": audit.get("method_version"),
        "independence": audit.get("independence"),
        "comparability": audit.get("comparability"),
        "studies": rows,
        **synth,
        "notes": notes,
    }


def export_texts(result: dict[str, Any]) -> dict[str, str]:
    """Render the export files of a result as text (no I/O).

    Parameters
    ----------
    result : dict
        Result of :func:`run_many` or :func:`run_snapshot`.

    Returns
    -------
    dict of str to str
        ``summary.json``, ``estimates.csv``, ``leave-one-out.csv``,
        ``report.html`` and ``forest.svg`` contents.
    """
    from replicell import forest

    html_text, svg_text = forest.render_forest(result)
    return {
        "summary.json": json.dumps(result, indent=2, sort_keys=True, default=str)
        + "\n",
        "estimates.csv": _csv(
            ROW_FIELDS,
            [
                {**s, **flat_fields(s.get("diagnostics"))}
                for s in result.get("studies") or []
            ],
        ),
        "leave-one-out.csv": _csv(LOO_FIELDS, list(result.get("leave_one_out") or [])),
        "report.html": html_text,
        "forest.svg": svg_text,
    }
