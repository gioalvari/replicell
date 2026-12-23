"""Prespecified sensitivity and secondary analyses (protocol §§8-9).

The ``robustness`` command re-verifies the prepared data, the frozen inputs
(including Table EV1) and a completed primary run, then runs
``stats/run_robustness.R`` with ``Rscript --vanilla`` (no shell). The runner
writes ``sensitivities.tsv`` and ``secondary.tsv`` into a private staging
directory; both are validated before an atomic publish. The per-donor centre
flags are a private temporary input and are never retained. Errors never echo
paths, identifiers, raw input or R stderr.
"""

from __future__ import annotations

import csv
import json
import logging
import math
import os
import re
import shutil
import subprocess
import tempfile
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from replicell import primary as primary_module
from replicell.cli import (
    DIR_MODE,
    EXPECTED_DONORS,
    EXPECTED_SHA256,
    PROTOCOL_VERSION,
    _write_tsv,
    package_versions,
    sha256_file,
)
from replicell.primary import (
    EXPECTED_DF,
    EXPECTED_MAPPING,
    RESULT_FIELDS,
    RUN_TIMEOUT_S,
    STATS_DIR,
    TRUSTED_FILES,
    PrimaryError,
    Runner,
    _call,
    _conclusion,
    _load_prepared,
    _regular_file,
    _resolve_rscript,
    _verify_frozen,
    _verify_tsvs,
    _write_json,
    parse_result,
    runtime_versions,
)

logger = logging.getLogger(__name__)

RUNNER = "run_robustness.R"
ROBUSTNESS_FILES: tuple[str, ...] = (
    RUNNER,
    "R/sensitivity.R",
    "R/secondary.R",
    "R/model.R",
    "R/score.R",
    "replicell-r-osx-arm64.lock.txt",
)
PRIMARY_CODE_KEY = "replicell/primary.py"
SENSITIVITY_COLUMNS: tuple[str, ...] = (
    "analysis",
    "status",
    "n_nd",
    "n_t2d",
    "estimate",
    "se",
    "df",
    "p_value",
    "ci_low",
    "ci_high",
    "conclusion",
)
SINGLE_ANALYSES: tuple[str, ...] = (
    "primary_check",
    "exact66",
    "bmi_ev1",
    "bmi_h5ad",
    "common_centers",
    "up_only",
    "down_only",
)
LOO = "loo"
# Signature direction expected by each analysis; down_only is reported signed.
EXPECTED_SIGN: dict[str, int] = {"down_only": -1}
BMI_ANALYSES = frozenset({"bmi_ev1", "bmi_h5ad"})
# Intercept, T2D, centred age, sex, chemistry.
BASE_PARAMETERS = 5
SECONDARY_COLUMNS: tuple[str, ...] = (
    "stable_ensg",
    "direction",
    "testable",
    "log2fc",
    "p_value",
    "fdr",
)
OUTPUTS: tuple[str, ...] = ("sensitivities.tsv", "secondary.tsv")
NA = frozenset({"", "NA"})
TOLERANCE = 1e-10
GROUP_SIZE = EXPECTED_DONORS // 2
_ENSG_RE = re.compile(r"^ENSG\d{11}$")
_TRUE = frozenset({"1", "TRUE"})
_FALSE = frozenset({"0", "FALSE"})
WORK_DIR = ".work"
CENTERS = "centers.tsv"


class RobustnessError(PrimaryError):
    """Robustness-run failure; messages never contain paths or identifiers."""


def _num(raw: str, label: str) -> float:
    try:
        value = float(raw)
    except ValueError:
        raise RobustnessError(f"{label} is not numeric") from None
    if not math.isfinite(value):
        raise RobustnessError(f"{label} is not finite")
    return value


def _count(raw: str, label: str) -> int:
    if not raw.isdigit():
        raise RobustnessError(f"{label} is not a count")
    return int(raw)


def _read_table(path: Path, columns: tuple[str, ...], label: str) -> list[list[str]]:
    _regular_file(path, label)
    try:
        text = path.read_text(encoding="utf-8")
    except UnicodeDecodeError:
        raise RobustnessError(f"{label} is not UTF-8") from None
    if not text.endswith("\n") or "\r" in text:
        raise RobustnessError(f"{label} has invalid line endings")
    lines = text[:-1].split("\n")
    if lines[0] != "\t".join(columns):
        raise RobustnessError(f"{label} header mismatch")
    rows = [line.split("\t") for line in lines[1:]]
    if any(len(r) != len(columns) for r in rows):
        raise RobustnessError(f"{label} has rows with the wrong number of fields")
    return rows


def _expected_conclusion(ci_low: float, ci_high: float, sign: int) -> str:
    if sign > 0:
        return _conclusion(ci_low, ci_high)
    return _conclusion(-ci_high, -ci_low)


def _check_estimate(
    fields: dict[str, str], label: str, sign: int, df: int
) -> dict[str, Any]:
    out: dict[str, Any] = {
        k: _num(fields[k], f"{label} {k}") for k in RESULT_FIELDS[:-1]
    }
    if out["se"] <= 0 or out["df"] != df:
        raise RobustnessError(f"{label} has non-positive se or unexpected df")
    if not 0 <= out["p_value"] <= 1:
        raise RobustnessError(f"{label} p-value out of range")
    if not out["ci_low"] <= out["estimate"] <= out["ci_high"]:
        raise RobustnessError(f"{label} CI does not enclose the estimate")
    expected = _expected_conclusion(out["ci_low"], out["ci_high"], sign)
    if fields["conclusion"] != expected:
        raise RobustnessError(f"{label} conclusion disagrees with the CI")
    out["conclusion"] = fields["conclusion"]
    return out


def _check_counts(name: str, n_nd: int, n_t2d: int, ok: bool) -> None:
    if name == LOO:
        valid = sorted((n_nd, n_t2d)) == [GROUP_SIZE - 1, GROUP_SIZE]
    elif name == "common_centers":
        valid = max(n_nd, n_t2d) <= GROUP_SIZE and (not ok or min(n_nd, n_t2d) > 0)
    else:
        valid = (n_nd, n_t2d) == (GROUP_SIZE, GROUP_SIZE)
    if not valid:
        raise RobustnessError(f"sensitivity '{name}' donor counts mismatch")


def validate_sensitivities(path: Path, prior: dict[str, Any]) -> dict[str, str]:
    """Validate ``sensitivities.tsv``; return a status per analysis.

    Any analysis except ``primary_check`` may be ``unavailable`` when every
    field from ``estimate`` to ``conclusion`` is empty or ``NA``; donor counts
    are validated regardless. Conclusions follow the expected direction:
    ``down_only`` is supported by a strictly negative CI.

    Parameters
    ----------
    path : Path
        File written by the R runner.
    prior : dict[str, Any]
        Validated primary result, matched by ``primary_check``.

    Returns
    -------
    dict[str, str]
        Status of each single analysis; ``loo`` is ``ok``, ``partial`` or
        ``unavailable``.

    Raises
    ------
    RobustnessError
        On any format, cardinality or value violation.
    """
    rows = _read_table(path, SENSITIVITY_COLUMNS, "sensitivities")
    names = [r[0] for r in rows]
    if sorted(n for n in names if n != LOO) != sorted(SINGLE_ANALYSES):
        raise RobustnessError("sensitivity analyses are missing or duplicated")
    if names.count(LOO) != EXPECTED_DONORS:
        raise RobustnessError("leave-one-out row count mismatch")
    statuses: dict[str, str] = {}
    loo_removed = {"nd": 0, "t2d": 0}
    loo_ok = 0
    for row in rows:
        fields = dict(zip(SENSITIVITY_COLUMNS, row, strict=True))
        name, status = fields["analysis"], fields["status"]
        label = f"sensitivity '{name}'"
        if status not in ("ok", "unavailable"):
            raise RobustnessError(f"{label} has an unsupported status")
        ok = status == "ok"
        n_nd = _count(fields["n_nd"], f"{label} n_nd")
        n_t2d = _count(fields["n_t2d"], f"{label} n_t2d")
        _check_counts(name, n_nd, n_t2d, ok)
        if name == LOO:
            loo_removed["nd" if n_nd < GROUP_SIZE else "t2d"] += 1
            loo_ok += ok
        else:
            statuses[name] = status
        if not ok:
            if name == "primary_check":
                raise RobustnessError(f"{label} may not be unavailable")
            if any(fields[k] not in NA for k in RESULT_FIELDS):
                raise RobustnessError(f"{label} is unavailable but has values")
            continue
        df = n_nd + n_t2d - BASE_PARAMETERS - (name in BMI_ANALYSES)
        values = _check_estimate(fields, label, EXPECTED_SIGN.get(name, 1), df)
        if name == "primary_check" and (
            values["df"] != EXPECTED_DF
            or values["conclusion"] != prior["conclusion"]
            or any(abs(values[k] - prior[k]) > TOLERANCE for k in RESULT_FIELDS[:-1])
        ):
            raise RobustnessError("primary check disagrees with the primary")
    if loo_removed != {"nd": GROUP_SIZE, "t2d": GROUP_SIZE}:
        raise RobustnessError("leave-one-out does not remove each donor once")
    statuses[LOO] = (
        "ok" if loo_ok == EXPECTED_DONORS else "partial" if loo_ok else "unavailable"
    )
    return statuses


def _primary_genes(mapping: Path) -> dict[str, str]:
    with mapping.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        genes = {
            r["stable_ensg"]: r["direction"]
            for r in reader
            if r.get("include_primary") == "1"
        }
    if len(genes) != EXPECTED_MAPPING["primary_total"]:
        raise RobustnessError("mapping primary gene set mismatch")
    return genes


def validate_secondary(path: Path, genes: dict[str, str]) -> None:
    """Validate ``secondary.tsv`` against the frozen primary gene set.

    Raises
    ------
    RobustnessError
        On any format, cardinality or value violation.
    """
    rows = _read_table(path, SECONDARY_COLUMNS, "secondary")
    seen = {r[0]: r[1] for r in rows}
    if len(rows) != len(genes) or seen != genes:
        raise RobustnessError("secondary gene set or directions mismatch")
    for row in rows:
        fields = dict(zip(SECONDARY_COLUMNS, row, strict=True))
        if not _ENSG_RE.match(fields["stable_ensg"]):
            raise RobustnessError("secondary gene identifier malformed")
        p_value = _num(fields["p_value"], "secondary p_value")
        fdr = _num(fields["fdr"], "secondary fdr")
        if not (0 <= p_value <= 1 and 0 <= fdr <= 1 and fdr >= p_value - TOLERANCE):
            raise RobustnessError("secondary p-value or FDR out of range")
        if fields["testable"] in _TRUE:
            _num(fields["log2fc"], "secondary log2fc")
        elif fields["testable"] in _FALSE:
            if p_value != 1 or fields["log2fc"] not in NA:
                raise RobustnessError("untestable gene must have p = 1 and no LFC")
        else:
            raise RobustnessError("secondary testable flag invalid")


def _load_primary(
    primary: Path, prep_manifest_sha: str, tsv_hashes: dict[str, str]
) -> tuple[dict[str, Any], dict[str, Any], dict[str, str]]:
    manifest_path = _regular_file(primary / "manifest.json", "primary manifest")
    result_path = _regular_file(primary / "result.json", "primary result")
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        result = json.loads(result_path.read_text(encoding="utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError):
        raise RobustnessError("primary outputs are not valid JSON") from None
    if not isinstance(manifest, dict) or not isinstance(result, dict):
        raise RobustnessError("primary outputs are not objects")
    hashes = {
        "manifest.json": sha256_file(manifest_path),
        "result.json": sha256_file(result_path),
    }
    if manifest.get("result_sha256") != hashes["result.json"]:
        raise RobustnessError("primary result hash mismatch")
    if (
        manifest.get("protocol_version") != PROTOCOL_VERSION
        or manifest.get("input_sha256") != EXPECTED_SHA256
        or manifest.get("prepared_manifest_sha256") != prep_manifest_sha
        or manifest.get("prepared_sha256") != tsv_hashes
    ):
        raise RobustnessError("primary provenance does not match prepared data")
    try:
        row = "\t".join(
            repr(float(result[k])) if k != "conclusion" else str(result[k])
            for k in RESULT_FIELDS
        )
    except (KeyError, TypeError, ValueError):
        raise RobustnessError("primary result malformed") from None
    prior = parse_result("\t".join(RESULT_FIELDS) + "\n" + row + "\n")
    return manifest, prior, hashes


def _read_donor_ids(donors: Path) -> list[str]:
    with donors.open(encoding="utf-8", newline="") as handle:
        return [r["pseudonym"] for r in csv.DictReader(handle, delimiter="\t")]


def run_robustness(
    prepared: Path,
    primary: Path,
    mapping: Path,
    protocol: Path,
    ev1: Path,
    output: Path,
    rscript: str = "Rscript",
    *,
    runner: Runner = subprocess.run,
    stats_dir: Path = STATS_DIR,
) -> dict[str, Any]:
    """Verify inputs and the primary run, then run sensitivity analyses.

    Parameters
    ----------
    prepared : Path
        Directory written by ``replicell prepare``.
    primary : Path
        Directory written by ``replicell primary`` from the same prepared data.
    mapping, protocol, ev1 : Path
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
        The manifest written to ``manifest.json``.

    Raises
    ------
    PrimaryError
        On any failure. Nothing is left at ``output``.
    """
    from replicell import centers

    output = output.absolute()
    if output.exists() or output.is_symlink():
        raise RobustnessError("output directory already exists")
    if not output.parent.is_dir():
        raise RobustnessError("output parent directory does not exist")
    prepared, primary = prepared.absolute(), primary.absolute()
    if not primary.is_dir() or primary.is_symlink():
        raise RobustnessError("primary path is not a directory")
    prep_manifest = _load_prepared(prepared)
    tsv_hashes = _verify_tsvs(prepared, prep_manifest)
    prep_manifest_sha = sha256_file(prepared / "manifest.json")
    for role, path in (("mapping", mapping), ("protocol", protocol), ("ev1", ev1)):
        _verify_frozen(path, role)
    mapping, ev1 = mapping.absolute(), ev1.absolute()
    primary_manifest, prior, primary_hashes = _load_primary(
        primary, prep_manifest_sha, tsv_hashes
    )

    stats_dir = stats_dir.resolve()
    if not stats_dir.is_dir():
        raise RobustnessError("trusted stats directory not found (editable install)")
    stats_hashes = {
        f"stats/{n}": sha256_file(_regular_file(stats_dir / n, f"stats file '{n}'"))
        for n in sorted({*TRUSTED_FILES, *ROBUSTNESS_FILES})
    }
    primary_py = Path(primary_module.__file__).resolve()
    primary_code = {
        PRIMARY_CODE_KEY: sha256_file(primary_py),
        **{f"stats/{n}": stats_hashes[f"stats/{n}"] for n in TRUSTED_FILES},
    }
    if primary_manifest.get("code_sha256") != primary_code:
        raise RobustnessError("primary code differs from the current checkout")
    code_hashes = {
        **primary_code,
        **stats_hashes,
        "replicell/robustness.py": sha256_file(Path(__file__).resolve()),
        "replicell/centers.py": sha256_file(Path(str(centers.__file__)).resolve()),
    }
    genes = _primary_genes(mapping)
    rscript_path = _resolve_rscript(rscript)
    logger.info("robustness inputs verified")

    staging = Path(tempfile.mkdtemp(prefix=".replicell-", dir=output.parent))
    try:
        os.chmod(staging, DIR_MODE)
        versions = {
            **package_versions(),
            **runtime_versions(runner, rscript_path, staging),
        }
        if primary_manifest.get("runtime_versions") != versions:
            raise RobustnessError("runtime versions differ from the primary run")
        manifest: dict[str, Any] = {
            "protocol_version": PROTOCOL_VERSION,
            "started_utc": datetime.now(UTC).isoformat(timespec="seconds"),
            "prepared_manifest_sha256": prep_manifest_sha,
            "prepared_sha256": tsv_hashes,
            "input_sha256": dict(EXPECTED_SHA256),
            "primary_sha256": primary_hashes,
            "code_sha256": code_hashes,
            "runtime_versions": versions,
        }
        _write_json(staging / "manifest.json", manifest)

        work = staging / WORK_DIR
        work.mkdir(mode=DIR_MODE)
        donors = prepared / "donors.tsv"
        flags = centers.common_center_flags(ev1, donors)
        ids = _read_donor_ids(donors)
        if (
            not isinstance(flags, dict)
            or set(flags) != set(ids)
            or not all(isinstance(v, bool) for v in flags.values())
        ):
            raise RobustnessError("centre flags do not match the donor cohort")
        _write_tsv(
            work / CENTERS,
            ("pseudonym", "common_center"),
            ([p, "1" if flags[p] else "0"] for p in ids),
        )
        stdout = _call(
            runner,
            [
                rscript_path,
                "--vanilla",
                str(stats_dir / RUNNER),
                str(prepared / "counts.tsv"),
                str(donors),
                str(mapping),
                str(work / CENTERS),
                str(staging),
            ],
            staging,
            RUN_TIMEOUT_S,
            "robustness model",
        )
        if stdout:
            raise RobustnessError("robustness runner wrote to stdout")
        if sorted(os.listdir(work)) != [CENTERS]:
            raise RobustnessError("robustness runner wrote unexpected files")
        shutil.rmtree(work)
        if sorted(os.listdir(staging)) != sorted(["manifest.json", *OUTPUTS]):
            raise RobustnessError("robustness runner wrote unexpected files")
        if _verify_tsvs(prepared, prep_manifest) != tsv_hashes:
            raise RobustnessError("prepared files changed during the run")
        statuses = validate_sensitivities(staging / "sensitivities.tsv", prior)
        validate_secondary(staging / "secondary.tsv", genes)
        for name in OUTPUTS:
            os.chmod(staging / name, 0o600)
        manifest["sensitivity_status"] = statuses
        manifest["output_sha256"] = {n: sha256_file(staging / n) for n in OUTPUTS}
        os.unlink(staging / "manifest.json")
        _write_json(staging / "manifest.json", manifest)
        if output.exists() or output.is_symlink():
            raise RobustnessError("output directory already exists")
        os.rename(staging, output)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    logger.info("robustness analyses validated")
    return manifest
