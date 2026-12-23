"""Primary endpoint driver: verify prepared data, run the frozen R model.

The ``primary`` command re-verifies the ``prepare`` outputs and the frozen
protocol and mapping, records a pre-run manifest with every hash and runtime
version, runs ``stats/run_primary.R`` with ``Rscript --vanilla`` (no shell) and
validates its single-row TSV output before writing an aggregate ``result.json``.
Errors never echo paths, identifiers, raw input or R stderr.
"""

from __future__ import annotations

import json
import logging
import math
import os
import re
import shutil
import stat
import subprocess
import tempfile
from collections.abc import Callable
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from replicell.cli import (
    DIR_MODE,
    EXPECTED_SHA256,
    FILE_MODE,
    PROTOCOL_VERSION,
    PrepareError,
    package_versions,
    sha256_file,
)

logger = logging.getLogger(__name__)

REPO_ROOT = Path(__file__).resolve().parents[2]
STATS_DIR = REPO_ROOT / "stats"
RUNNER = "run_primary.R"
TRUSTED_FILES: tuple[str, ...] = (
    RUNNER,
    "R/score.R",
    "R/model.R",
    "replicell-r-osx-arm64.lock.txt",
)
PREPARED_TSVS: tuple[str, ...] = ("counts.tsv", "donors.tsv")
EXPECTED_PREPARED: dict[str, int] = {
    "n_genes": 26936,
    "n_donors": 34,
    "cells_included": 63350,
    "cells_excluded": 35679,
}
EXPECTED_MAPPING: dict[str, int] = {
    "primary_total": 78,
    "primary_up": 58,
    "primary_down": 20,
}
SOURCE_GENES = 79
EXPECTED_DF = 29.0
RESULT_FIELDS: tuple[str, ...] = (
    "estimate",
    "se",
    "df",
    "p_value",
    "ci_low",
    "ci_high",
    "conclusion",
)
CONCLUSIONS = frozenset({"supported", "opposite", "inconclusive"})
RUN_TIMEOUT_S = 120
PREFLIGHT_TIMEOUT_S = 30
MAX_STDOUT = 4096
R_PACKAGES: tuple[str, ...] = ("edgeR", "limma", "sandwich")
PREFLIGHT_EXPR = (
    'cat(paste(R.version$major, R.version$minor, sep="."), '
    + ", ".join(f'as.character(packageVersion("{p}"))' for p in R_PACKAGES)
    + ', sep="\\t")'
)
_VERSION_RE = re.compile(r"^\d+([.-]\d+){1,3}$")
# Startup variables that could inject code or libraries into R.
_R_STARTUP_VARS = frozenset(
    {
        "R_PROFILE",
        "R_PROFILE_USER",
        "R_ENVIRON",
        "R_ENVIRON_USER",
        "R_DEFAULT_PACKAGES",
        "R_LIBS_USER",
        "R_HISTFILE",
        "R_TESTS",
    }
)

Runner = Callable[..., subprocess.CompletedProcess[bytes]]


class PrimaryError(PrepareError):
    """Primary-run failure; messages never contain paths or identifiers."""


def _regular_file(path: Path, label: str) -> Path:
    try:
        mode = path.lstat().st_mode
    except OSError:
        raise PrimaryError(f"{label} is missing") from None
    if not stat.S_ISREG(mode):
        raise PrimaryError(f"{label} is not a regular file")
    return path.absolute()


def _load_prepared(prepared: Path) -> dict[str, Any]:
    try:
        mode = prepared.lstat().st_mode
    except OSError:
        raise PrimaryError("prepared directory is missing") from None
    if not stat.S_ISDIR(mode):
        raise PrimaryError("prepared path is not a directory")
    path = _regular_file(prepared / "manifest.json", "prepared manifest")
    try:
        manifest = json.loads(path.read_text(encoding="utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError):
        raise PrimaryError("prepared manifest is not valid JSON") from None
    if not isinstance(manifest, dict):
        raise PrimaryError("prepared manifest is not an object")
    if manifest.get("protocol_version") != PROTOCOL_VERSION:
        raise PrimaryError("prepared manifest protocol version mismatch")
    if manifest.get("input_sha256") != EXPECTED_SHA256:
        raise PrimaryError("prepared manifest input hashes mismatch")
    for key, value in EXPECTED_PREPARED.items():
        if manifest.get(key) != value:
            raise PrimaryError(f"prepared manifest field '{key}' mismatch")
    summary = manifest.get("mapping_summary")
    if not isinstance(summary, dict) or any(
        summary.get(k) != v for k, v in EXPECTED_MAPPING.items()
    ):
        raise PrimaryError("prepared manifest mapping summary mismatch")
    outputs = manifest.get("output_sha256")
    if not isinstance(outputs, dict) or set(outputs) != set(PREPARED_TSVS):
        raise PrimaryError("prepared manifest output hashes malformed")
    return manifest


def _verify_tsvs(prepared: Path, manifest: dict[str, Any]) -> dict[str, str]:
    hashes: dict[str, str] = {}
    for name in PREPARED_TSVS:
        path = _regular_file(prepared / name, f"prepared '{name}'")
        digest = sha256_file(path)
        if digest != manifest["output_sha256"][name]:
            raise PrimaryError(f"SHA-256 mismatch for prepared '{name}'")
        hashes[name] = digest
    return hashes


def _verify_frozen(path: Path, role: str) -> str:
    digest = sha256_file(_regular_file(path, f"input '{role}'"))
    if digest != EXPECTED_SHA256[role]:
        raise PrimaryError(f"SHA-256 mismatch for input '{role}'")
    return digest


def _trusted_hashes(stats_dir: Path) -> dict[str, str]:
    if not stats_dir.is_dir():
        raise PrimaryError("trusted stats directory not found (editable install)")
    return {
        name: sha256_file(_regular_file(stats_dir / name, f"stats file '{name}'"))
        for name in TRUSTED_FILES
    }


def r_environment() -> dict[str, str]:
    """Return the current environment without R startup hooks, locale fixed."""
    env = {k: v for k, v in os.environ.items() if k not in _R_STARTUP_VARS}
    env["LC_ALL"] = "C"
    return env


def _resolve_rscript(rscript: str) -> str:
    found = shutil.which(rscript)
    if found is None:
        raise PrimaryError("Rscript executable not found")
    return str(Path(found).absolute())


def _call(runner: Runner, argv: list[str], cwd: Path, timeout: int, label: str) -> str:
    try:
        proc = runner(
            argv,
            cwd=cwd,
            env=r_environment(),
            stdin=subprocess.DEVNULL,
            capture_output=True,
            timeout=timeout,
            check=False,
            shell=False,
        )
    except subprocess.TimeoutExpired:
        raise PrimaryError(f"{label} timed out") from None
    except OSError:
        raise PrimaryError(f"{label} could not be started") from None
    if proc.returncode != 0:
        raise PrimaryError(f"{label} failed with exit code {proc.returncode}")
    if len(proc.stdout) > MAX_STDOUT:
        raise PrimaryError(f"{label} output too large")
    try:
        return proc.stdout.decode("utf-8")
    except UnicodeDecodeError:
        raise PrimaryError(f"{label} output is not UTF-8") from None


def runtime_versions(runner: Runner, rscript: str, cwd: Path) -> dict[str, str]:
    """Capture R and R package versions with a fixed expression."""
    out = _call(
        runner,
        [rscript, "--vanilla", "-e", PREFLIGHT_EXPR],
        cwd,
        PREFLIGHT_TIMEOUT_S,
        "R preflight",
    )
    fields = out.strip().split("\t")
    if len(fields) != 1 + len(R_PACKAGES) or not all(
        _VERSION_RE.match(f) for f in fields
    ):
        raise PrimaryError("R preflight output malformed")
    return dict(zip(("R", *R_PACKAGES), fields, strict=True))


def _conclusion(ci_low: float, ci_high: float) -> str:
    if ci_low > 0:
        return "supported"
    if ci_high < 0:
        return "opposite"
    return "inconclusive"


def parse_result(stdout: str) -> dict[str, Any]:
    """Validate the runner's exact header plus one TSV row.

    Parameters
    ----------
    stdout : str
        Runner standard output.

    Returns
    -------
    dict[str, Any]
        Numeric fields as floats and the conclusion label.

    Raises
    ------
    PrimaryError
        If the format or any value is invalid.
    """
    text = stdout[:-1] if stdout.endswith("\n") else stdout
    lines = text.split("\n")
    if len(lines) != 2 or lines[0] != "\t".join(RESULT_FIELDS):
        raise PrimaryError("runner output does not match the expected format")
    values = lines[1].split("\t")
    if len(values) != len(RESULT_FIELDS):
        raise PrimaryError("runner output row has the wrong number of fields")
    result: dict[str, Any] = {}
    for name, raw in zip(RESULT_FIELDS[:-1], values[:-1], strict=True):
        try:
            value = float(raw)
        except ValueError:
            raise PrimaryError(f"runner field '{name}' is not numeric") from None
        if not math.isfinite(value):
            raise PrimaryError(f"runner field '{name}' is not finite")
        result[name] = value
    if result["df"] != EXPECTED_DF:
        raise PrimaryError("runner residual df is not 29")
    if result["se"] <= 0:
        raise PrimaryError("runner standard error is not positive")
    if not 0 <= result["p_value"] <= 1:
        raise PrimaryError("runner p-value out of range")
    if not result["ci_low"] <= result["estimate"] <= result["ci_high"]:
        raise PrimaryError("runner CI does not enclose the estimate")
    label = values[-1]
    if label not in CONCLUSIONS:
        raise PrimaryError("runner conclusion label unsupported")
    if label != _conclusion(result["ci_low"], result["ci_high"]):
        raise PrimaryError("runner conclusion disagrees with the CI")
    result["conclusion"] = label
    return result


def _write_json(path: Path, payload: dict[str, Any]) -> None:
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, FILE_MODE)
    with os.fdopen(fd, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")


def run_primary(
    prepared: Path,
    mapping: Path,
    protocol: Path,
    output: Path,
    rscript: str = "Rscript",
    *,
    runner: Runner = subprocess.run,
    stats_dir: Path = STATS_DIR,
) -> dict[str, Any]:
    """Verify prepared data, run the primary model and write the result.

    Parameters
    ----------
    prepared : Path
        Directory written by ``replicell prepare``.
    mapping, protocol : Path
        Frozen inputs, verified against the frozen SHA-256 values.
    output : Path
        New directory; must not exist. Its parent must exist.
    rscript : str
        Rscript executable name or path, resolved on ``PATH``.
    runner : Callable
        ``subprocess.run`` compatible callable (injected in tests).
    stats_dir : Path
        Trusted ``stats`` directory of the source checkout.

    Returns
    -------
    dict[str, Any]
        The final manifest written to ``manifest.json``.

    Raises
    ------
    PrimaryError
        On any failure. Nothing is left at ``output``.
    """
    output = output.absolute()
    if output.exists() or output.is_symlink():
        raise PrimaryError("output directory already exists")
    if not output.parent.is_dir():
        raise PrimaryError("output parent directory does not exist")
    prepared = prepared.absolute()
    prep_manifest = _load_prepared(prepared)
    tsv_hashes = _verify_tsvs(prepared, prep_manifest)
    _verify_frozen(mapping, "mapping")
    _verify_frozen(protocol, "protocol")
    stats_dir = stats_dir.resolve()
    trusted = _trusted_hashes(stats_dir)
    rscript_path = _resolve_rscript(rscript)
    logger.info("primary inputs verified")

    staging = Path(tempfile.mkdtemp(prefix=".replicell-", dir=output.parent))
    try:
        os.chmod(staging, DIR_MODE)
        manifest: dict[str, Any] = {
            "protocol_version": PROTOCOL_VERSION,
            "started_utc": datetime.now(UTC).isoformat(timespec="seconds"),
            "prepared_manifest_sha256": sha256_file(prepared / "manifest.json"),
            "prepared_sha256": tsv_hashes,
            "input_sha256": dict(prep_manifest["input_sha256"]),
            "code_sha256": {
                "replicell/primary.py": sha256_file(Path(__file__).resolve()),
                **{f"stats/{k}": v for k, v in trusted.items()},
            },
            "runtime_versions": {
                **package_versions(),
                **runtime_versions(runner, rscript_path, staging),
            },
        }
        _write_json(staging / "manifest.json", manifest)
        stdout = _call(
            runner,
            [
                rscript_path,
                "--vanilla",
                str(stats_dir / RUNNER),
                str(prepared / "counts.tsv"),
                str(prepared / "donors.tsv"),
                str(mapping.absolute()),
            ],
            staging,
            RUN_TIMEOUT_S,
            "primary model",
        )
        result = parse_result(stdout)
        if _verify_tsvs(prepared, prep_manifest) != tsv_hashes:
            raise PrimaryError("prepared files changed during the run")
        n_mapped = EXPECTED_MAPPING["primary_total"]
        result.update(
            {
                "partial_proxy": n_mapped < SOURCE_GENES,
                "n_genes_mapped": n_mapped,
                "n_genes_source": SOURCE_GENES,
            }
        )
        _write_json(staging / "result.json", result)
        manifest["result_sha256"] = sha256_file(staging / "result.json")
        os.unlink(staging / "manifest.json")
        _write_json(staging / "manifest.json", manifest)
        if output.exists() or output.is_symlink():
            raise PrimaryError("output directory already exists")
        os.rename(staging, output)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    logger.info("primary result: %s", result["conclusion"])
    return manifest
