"""Aggregate-only run history: one private JSON file per run, UUID filenames."""

from __future__ import annotations

import json
import math
import os
import re
import uuid
from pathlib import Path

from replicell.workbench.diagnostics import valid_diagnostics

AUDIT_KEYS = (
    "title",
    "cell_type",
    "expected",
    "n_case",
    "n_control",
    "n_genes",
    "n_up",
    "n_down",
    "signature_total",
    "missing_genes",
    "covariates",
    "df",
    "warnings",
    "protocol_sha256",
)
FIT_KEYS = (
    "estimate",
    "se",
    "df",
    "ci_low",
    "ci_high",
    "p_value",
    "verdict",
    "r_version",
    "edger_version",
    "sandwich_version",
)
RECORD_KEYS = frozenset({"id", "created_utc", *AUDIT_KEYS, *FIT_KEYS})
RECORD_KEYS_V3 = RECORD_KEYS | {"robustness"}  # v0.2 legacy records lack it
RECORD_KEYS_V7 = RECORD_KEYS_V3 | {"diagnostics"}  # added in v0.7
VERDICTS = ("supported", "opposite", "inconclusive")
MAX_RUNS = 50
_NAME = re.compile(r"^[0-9a-f]{32}\.json$")
_SHA = re.compile(r"^[0-9a-f]{64}$")
_UTC = re.compile(r"^\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ$")
Rec = dict[str, object]


def _finite(v: object) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def _count(v: object) -> bool:
    return isinstance(v, int) and not isinstance(v, bool) and v >= 0


def _strs(v: object, max_len: int = 200) -> bool:
    return isinstance(v, list) and all(
        isinstance(s, str) and 0 < len(s) <= max_len and s.isprintable() for s in v
    )


def _label(v: object, max_len: int) -> bool:
    return isinstance(v, str) and 0 < len(v) <= max_len and v.isprintable()


def valid_audit(a: object) -> bool:
    """Return whether ``a`` is a well-formed aggregate audit dict."""
    if not isinstance(a, dict) or set(a) != set(AUDIT_KEYS):
        return False
    return (
        _label(a["title"], 100)
        and _label(a["cell_type"], 80)
        and a["expected"] in ("positive", "negative")
        and all(
            _count(a[k])
            for k in (
                "n_case",
                "n_control",
                "n_genes",
                "n_up",
                "n_down",
                "signature_total",
            )
        )
        and _finite(a["df"])
        and _strs(a["missing_genes"])
        and _strs(a["covariates"])
        and _strs(a["warnings"], 500)
        and isinstance(a["protocol_sha256"], str)
        and bool(_SHA.match(a["protocol_sha256"]))
    )


def valid_fit(f: object) -> bool:
    """Return whether ``f`` is a well-formed engine result."""
    if not isinstance(f, dict) or set(f) != set(FIT_KEYS):
        return False
    nums = ("estimate", "se", "df", "ci_low", "ci_high", "p_value")
    return (
        all(_finite(f[k]) for k in nums)
        and f["se"] > 0
        and f["df"] > 0
        and 0 <= f["p_value"] <= 1
        and f["ci_low"] <= f["estimate"] <= f["ci_high"]
        and f["verdict"] in VERDICTS
        and all(
            _label(f[k], 40) for k in ("r_version", "edger_version", "sandwich_version")
        )
    )


def check_robustness(value: object, audit: Rec, estimate: object) -> bool:
    """Validate a robustness object with the sibling validator; fail closed."""
    try:
        from replicell.workbench.robustness import valid_robustness
    except ImportError:
        return False
    try:
        return valid_robustness(value, audit, estimate) is True
    except Exception:  # noqa: BLE001 - any validator failure means invalid
        return False


def valid_new_fit(f: object, audit: Rec) -> bool:
    """Validate a new engine result: primary fields plus required sidecars."""
    if not isinstance(f, dict) or set(f) != {*FIT_KEYS, "robustness", "diagnostics"}:
        return False
    primary = {k: f[k] for k in FIT_KEYS}
    return (
        valid_fit(primary)
        and primary["df"] <= audit["df"] + 1e-6
        and check_robustness(f["robustness"], audit, f["estimate"])
        and valid_diagnostics(f["diagnostics"])
    )


def valid_record(r: object) -> bool:
    """Return whether ``r`` is a stored (v0.2, v0.3 or v0.7) run record."""
    if not isinstance(r, dict) or set(r) not in (
        RECORD_KEYS,
        RECORD_KEYS_V3,
        RECORD_KEYS_V7,
    ):
        return False
    if not (isinstance(r["id"], str) and re.fullmatch(r"[0-9a-f]{32}", r["id"])):
        return False
    if not (isinstance(r["created_utc"], str) and _UTC.match(r["created_utc"])):
        return False
    audit = {k: r[k] for k in AUDIT_KEYS}
    fit = {k: r[k] for k in FIT_KEYS}
    if not (valid_audit(audit) and valid_fit(fit) and audit["df"] == fit["df"]):
        return False
    if "diagnostics" in r and not valid_diagnostics(r["diagnostics"]):
        return False
    return "robustness" not in r or check_robustness(
        r["robustness"], audit, r["estimate"]
    )


class History:
    """Store run records under ``<workspace>/runs`` (0700 dir, 0600 files).

    Parameters
    ----------
    workspace : Path
        Private workspace directory.
    """

    def __init__(self, workspace: Path) -> None:
        self.dir = workspace / "runs"
        self.dir.mkdir(mode=0o700, parents=True, exist_ok=True)
        self.dir.chmod(0o700)

    def save(self, audit: Rec, fit: Rec, created_utc: str) -> Rec:
        """Validate and persist a new record (robustness and diagnostics required)."""
        run_id = uuid.uuid4().hex
        record: Rec = {"id": run_id, "created_utc": created_utc, **audit, **fit}
        if set(record) != RECORD_KEYS_V7 or not valid_record(record):
            raise ValueError("run record failed validation")
        fd = os.open(
            self.dir / f"{run_id}.json", os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600
        )
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(record, handle, allow_nan=False)
        return record

    def list(self) -> list[Rec]:
        """Return valid records, most recent first, at most 50."""
        out = []
        for path in self.dir.iterdir():
            if not _NAME.match(path.name) or path.is_symlink() or not path.is_file():
                continue
            try:
                rec = json.loads(path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                continue
            if valid_record(rec) and rec["id"] == path.stem:
                out.append(rec)
        out.sort(key=lambda r: (r["created_utc"], r["id"]), reverse=True)
        return out[:MAX_RUNS]
