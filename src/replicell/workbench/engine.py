"""Bridge between a prepared workbench run and the local R fit script.

The engine writes normalized pseudonymous inputs to a private temporary
directory, runs
``Rscript --vanilla stats/workbench.R INPUT_DIR OUTPUT_TSV ROBUSTNESS_TSV
DIAGNOSTICS_TSV`` with a minimal environment, validates the one-row TSV
contract and both sidecars, and returns aggregate fit fields only.
"""

from __future__ import annotations

import math
import os
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Protocol

from replicell.runtime import stats_dir
from replicell.workbench.diagnostics import parse_diagnostics
from replicell.workbench.robustness import parse_robustness

STATS_DIR = stats_dir()
WORKBENCH_SCRIPT = STATS_DIR / "workbench.R"
SCORE_SCRIPT = STATS_DIR / "R" / "score.R"

FIT_TIMEOUT_S = 300
READY_TIMEOUT_S = 30
MAX_OUTPUT_BYTES = 16_384

COLUMNS = (
    "estimate",
    "se",
    "df",
    "ci_low",
    "ci_high",
    "p_value",
    "r_version",
    "edger_version",
    "sandwich_version",
)
NUMERIC = COLUMNS[:6]
VERSIONS = COLUMNS[6:]
_VERSION_RE = re.compile(r"^[0-9]+(?:[.-][0-9]+){1,3}$")
_READY_EXPR = (
    "ok <- requireNamespace('edgeR', quietly=TRUE) && "
    "requireNamespace('sandwich', quietly=TRUE); "
    "quit(status=if (ok) 0L else 1L)"
)
_FIT_ERROR = "statistical engine failed to produce a valid fit"


class PreparedLike(Protocol):
    """Structural type of ``replicell.workbench.inputs.Prepared``."""

    audit: dict[str, Any]

    def write(self, directory: Path) -> None:
        """Write normalized private inputs into ``directory``."""


def _env() -> dict[str, str]:
    """Return a minimal environment without credentials or user config."""
    env = {
        "PATH": "/usr/bin:/bin",
        "LANG": "C.UTF-8",
        "LC_ALL": "C.UTF-8",
        "R_ENVIRON_USER": os.devnull,
        "R_PROFILE_USER": os.devnull,
        "R_LIBS_USER": os.devnull,
    }
    tmp = tempfile.gettempdir()
    env["TMPDIR"] = tmp
    env["HOME"] = tmp
    return env


def _executable(rscript: Path) -> Path | None:
    try:
        path = Path(rscript).resolve(strict=True)
    except (OSError, RuntimeError):
        return None
    if not path.is_file() or not os.access(path, os.X_OK):
        return None
    return path


def ready(rscript: Path) -> bool:
    """Report whether Rscript, edgeR, sandwich and the R scripts are usable.

    Parameters
    ----------
    rscript : Path
        Explicit path to the ``Rscript`` executable.

    Returns
    -------
    bool
        ``True`` only when every dependency is present.
    """
    exe = _executable(rscript)
    if exe is None or not WORKBENCH_SCRIPT.is_file() or not SCORE_SCRIPT.is_file():
        return False
    try:
        proc = subprocess.run(  # noqa: S603 - fixed argv, explicit executable
            [str(exe), "--vanilla", "-e", _READY_EXPR],
            env=_env(),
            cwd=tempfile.gettempdir(),
            stdin=subprocess.DEVNULL,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            timeout=READY_TIMEOUT_S,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return False
    return proc.returncode == 0


def _verdict(ci_low: float, ci_high: float, expected: str) -> str:
    if ci_low > 0:
        side = "positive"
    elif ci_high < 0:
        side = "negative"
    else:
        return "inconclusive"
    return "supported" if side == expected else "opposite"


def parse_output(text: str, audit: dict[str, Any]) -> dict[str, Any]:
    """Validate the one-row fit TSV and return the public fit fields.

    Parameters
    ----------
    text : str
        Content of ``OUTPUT_TSV``.
    audit : dict
        Audit dict with ``df`` and ``expected``.

    Returns
    -------
    dict
        Fit fields plus ``verdict``.

    Raises
    ------
    RuntimeError
        If the output breaks the contract (input-independent message).
    """
    lines = [ln for ln in text.replace("\r\n", "\n").split("\n") if ln != ""]
    if len(lines) != 2 or tuple(lines[0].split("\t")) != COLUMNS:
        raise RuntimeError(_FIT_ERROR)
    cells = lines[1].split("\t")
    if len(cells) != len(COLUMNS):
        raise RuntimeError(_FIT_ERROR)
    row = dict(zip(COLUMNS, cells, strict=True))
    out: dict[str, Any] = {}
    for key in NUMERIC:
        try:
            value = float(row[key])
        except ValueError:
            raise RuntimeError(_FIT_ERROR) from None
        if not math.isfinite(value):
            raise RuntimeError(_FIT_ERROR)
        out[key] = value
    for key in VERSIONS:
        if not _VERSION_RE.fullmatch(row[key].strip()):
            raise RuntimeError(_FIT_ERROR)
        out[key] = row[key].strip()
    expected = audit.get("expected")
    audit_df = audit.get("df")
    if expected not in ("positive", "negative") or isinstance(audit_df, bool):
        raise RuntimeError(_FIT_ERROR)
    if not isinstance(audit_df, int | float) or audit_df < 3:
        raise RuntimeError(_FIT_ERROR)
    df = out["df"]
    # Satterthwaite df: at most the residual df, usually not a whole number.
    if not 0 < df <= audit_df + 1e-6:
        raise RuntimeError(_FIT_ERROR)
    if not (out["se"] > 0 and out["ci_low"] < out["estimate"] < out["ci_high"]):
        raise RuntimeError(_FIT_ERROR)
    if not 0.0 <= out["p_value"] <= 1.0:
        raise RuntimeError(_FIT_ERROR)
    out["verdict"] = _verdict(out["ci_low"], out["ci_high"], expected)
    return {key: out[key] for key in (*COLUMNS, "verdict")}


def fit(prepared: PreparedLike, rscript: Path) -> dict[str, Any]:
    """Fit the signature contrast with R and return aggregate results only.

    Parameters
    ----------
    prepared : PreparedLike
        Object from ``inputs.prepare`` with ``.audit`` and ``.write``.
    rscript : Path
        Explicit path to the ``Rscript`` executable.

    Returns
    -------
    dict
        estimate, se, df, ci_low, ci_high, p_value, verdict, versions and
        the validated ``robustness`` and ``diagnostics`` objects.

    Raises
    ------
    RuntimeError
        On unavailable engine or any failed/invalid fit.
    """
    exe = _executable(rscript)
    if exe is None or not WORKBENCH_SCRIPT.is_file():
        raise RuntimeError("statistical engine is unavailable")
    with tempfile.TemporaryDirectory(prefix="replicell-fit-") as tmp:
        root = Path(tmp)
        os.chmod(root, 0o700)
        inputs = root / "input"
        inputs.mkdir(mode=0o700)
        output = root / "fit.tsv"
        sidecar = root / "robustness.tsv"
        diag = root / "diagnostics.tsv"
        try:
            prepared.write(inputs)
            proc = subprocess.run(  # noqa: S603 - fixed argv, explicit executable
                [
                    str(exe),
                    "--vanilla",
                    str(WORKBENCH_SCRIPT),
                    str(inputs),
                    str(output),
                    str(sidecar),
                    str(diag),
                ],
                env=_env(),
                cwd=root,
                stdin=subprocess.DEVNULL,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                timeout=FIT_TIMEOUT_S,
                check=False,
            )
        except subprocess.TimeoutExpired:
            raise RuntimeError("statistical engine timed out") from None
        except (OSError, subprocess.SubprocessError, ValueError):
            raise RuntimeError(_FIT_ERROR) from None
        if proc.returncode != 0:
            raise RuntimeError(_FIT_ERROR)
        text = _read(output)
        side = _read(sidecar)
        diag_text = _read(diag)
    out = parse_output(text, prepared.audit)
    try:
        out["robustness"] = parse_robustness(side, prepared.audit, out["estimate"])
        out["diagnostics"] = parse_diagnostics(
            diag_text,
            prepared.audit.get("expected"),
            cells=getattr(prepared, "has_cells", False),
        )
    except ValueError:
        raise RuntimeError(_FIT_ERROR) from None
    return out


def _read(path: Path) -> str:
    """Read a bounded UTF-8 engine output file or fail closed."""
    try:
        if not path.is_file() or path.stat().st_size > MAX_OUTPUT_BYTES:
            raise RuntimeError(_FIT_ERROR)
        return path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError):
        raise RuntimeError(_FIT_ERROR) from None
