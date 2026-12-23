"""Command-line entry point: validate frozen inputs and prepare donor pseudobulk.

The ``prepare`` command performs no expression inference. It checks the
SHA-256 of every input against the frozen values before opening any file, then
builds the donor cohort, validates the frozen feature mapping, aggregates raw
counts per donor and writes the results atomically to a new directory that only
the owner can read.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import os
import platform
import shutil
import sys
import tempfile
from collections.abc import Iterable, Sequence
from importlib import metadata
from pathlib import Path
from typing import Any

import numpy as np

from replicell import __version__

logger = logging.getLogger(__name__)

PROTOCOL_VERSION = "v1.0 (2026-12-21)"
EXPECTED_DONORS = 34
EXCLUDED_GROUP = -1
CHUNK_SIZE = 1 << 20
DIR_MODE = 0o700
FILE_MODE = 0o600

# Frozen input hashes. h5ad and ev1 come from DATA_AUDIT.md; protocol and
# mapping from replicell-feasibility/SHA256SUMS. There is deliberately no bypass.
EXPECTED_SHA256: dict[str, str] = {
    "h5ad": "c0d7e00dc1bf91fb7682413730f7b6cec43dfb5a5d977c7bc3b517197adda39a",
    "ev1": "65ebe4d1d99e28a006b22c77d4cf4a01ac5482b2eff91481dba23fdfef493657",
    "mapping": "e4736c91412e06f557da7e759b12cb303b120ceb5b7e5ac89cbd0f6288b35ef3",
    "protocol": "776e923a79bcb289015f5f2ee258d36c8a9f577115e2fb0de8617680bc1439f9",
}

DONOR_COLUMNS: tuple[str, ...] = (
    "pseudonym",
    "diagnosis",
    "age",
    "sex",
    "chemistry",
    "bmi_ev1",
    "bmi_h5ad",
    "n_cells",
)
REPORTED_PACKAGES: tuple[str, ...] = ("h5py", "numpy", "openpyxl")


class PrepareError(Exception):
    """Validation failure; messages never contain paths or identifiers."""


def sha256_file(path: Path) -> str:
    """Return the hex SHA-256 digest of a file.

    Parameters
    ----------
    path : Path
        File to hash, read in chunks.

    Returns
    -------
    str
        Lower-case hexadecimal digest.
    """
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(CHUNK_SIZE):
            digest.update(chunk)
    return digest.hexdigest()


def verify_inputs(inputs: dict[str, Path]) -> dict[str, str]:
    """Check every input against ``EXPECTED_SHA256`` before any processing.

    Parameters
    ----------
    inputs : dict[str, Path]
        Input role (key of ``EXPECTED_SHA256``) to file path.

    Returns
    -------
    dict[str, str]
        Verified digests by role.

    Raises
    ------
    PrepareError
        If a role is unknown, a file is missing or a digest differs.
    """
    if set(inputs) != set(EXPECTED_SHA256):
        raise PrepareError("input roles do not match the frozen hash table")
    verified: dict[str, str] = {}
    for role in sorted(inputs):
        path = inputs[role]
        if not path.is_file():
            raise PrepareError(f"input '{role}' is missing or not a regular file")
        actual = sha256_file(path)
        if actual != EXPECTED_SHA256[role]:
            raise PrepareError(f"SHA-256 mismatch for input '{role}'")
        verified[role] = actual
    return verified


def package_versions() -> dict[str, str]:
    """Return versions of Python, replicell and key dependencies."""
    versions = {"python": platform.python_version(), "replicell": __version__}
    for name in REPORTED_PACKAGES:
        try:
            versions[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            versions[name] = "unavailable"
    return versions


def _validate_cohort(rows: list[dict[str, str]], cell_groups: np.ndarray) -> None:
    if len(rows) != EXPECTED_DONORS:
        raise PrepareError("unexpected number of donors")
    for row in rows:
        if tuple(row) != DONOR_COLUMNS:
            raise PrepareError("donor rows do not have the expected columns")
        for value in row.values():
            if not isinstance(value, str) or any(c in value for c in "\t\r\n"):
                raise PrepareError("donor metadata contains invalid values")
    pseudonyms = [row["pseudonym"] for row in rows]
    if any(not p for p in pseudonyms) or len(set(pseudonyms)) != len(pseudonyms):
        raise PrepareError("donor pseudonyms are empty or not unique")
    if cell_groups.ndim != 1 or not np.issubdtype(cell_groups.dtype, np.integer):
        raise PrepareError("cell group vector must be one-dimensional integers")
    if cell_groups.size and (
        cell_groups.min() < EXCLUDED_GROUP or cell_groups.max() >= len(rows)
    ):
        raise PrepareError("cell group index out of range")
    included = cell_groups[cell_groups != EXCLUDED_GROUP]
    per_donor = np.bincount(included, minlength=len(rows))
    for row, n_cells in zip(rows, per_donor, strict=True):
        if n_cells == 0:
            raise PrepareError("a donor has no cells")
        if row["n_cells"] != str(int(n_cells)):
            raise PrepareError("donor cell counts disagree with cell assignment")


def _validate_counts(
    gene_ids: list[str], counts: np.ndarray, n_donors: int, n_cells: int
) -> None:
    if counts.dtype != np.int64 or counts.shape != (len(gene_ids), n_donors):
        raise PrepareError("count matrix has unexpected dtype or shape")
    if len(set(gene_ids)) != len(gene_ids) or any(
        not g.startswith("ENSG") or "." in g for g in gene_ids
    ):
        raise PrepareError("gene identifiers are not unique stable ENSG IDs")
    if (counts < 0).any():
        raise PrepareError("count matrix contains negative values")
    if counts.sum(axis=0).min(initial=1) <= 0:
        raise PrepareError("a donor library is empty")
    if n_cells <= 0:
        raise PrepareError("no included cells")


def _write_tsv(
    path: Path, header: Sequence[str], rows: Iterable[Sequence[str]]
) -> None:
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, FILE_MODE)
    with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join(row) + "\n")


def prepare(
    h5ad: Path, ev1: Path, mapping: Path, protocol: Path, output: Path
) -> dict[str, Any]:
    """Validate inputs and write counts, donor metadata and a manifest.

    Parameters
    ----------
    h5ad, ev1, mapping, protocol : Path
        Frozen inputs, verified by SHA-256 before use.
    output : Path
        New directory; must not exist. Its parent must exist.

    Returns
    -------
    dict[str, Any]
        The manifest written to ``manifest.json``.

    Raises
    ------
    PrepareError
        On any validation failure. Nothing is left at ``output``.
    """
    output = output.absolute()
    if output.exists() or output.is_symlink():
        raise PrepareError("output directory already exists")
    if not output.parent.is_dir():
        raise PrepareError("output parent directory does not exist")

    input_hashes = verify_inputs(
        {"h5ad": h5ad, "ev1": ev1, "mapping": mapping, "protocol": protocol}
    )
    logger.info("input hashes verified")

    import h5py

    from replicell.cohort import build_cohort
    from replicell.features import validate_mapping
    from replicell.pseudobulk import aggregate_counts

    with h5py.File(h5ad, "r") as h5:
        mapping_summary = dict(validate_mapping(h5, mapping))
        rows, cell_groups = build_cohort(h5, ev1)
        cell_groups = np.asarray(cell_groups)
        _validate_cohort(rows, cell_groups)
        gene_ids, counts = aggregate_counts(h5, cell_groups, len(rows))
    gene_ids = list(gene_ids)
    counts = np.asarray(counts)
    n_included = int((cell_groups != EXCLUDED_GROUP).sum())
    _validate_counts(gene_ids, counts, len(rows), n_included)

    staging = Path(tempfile.mkdtemp(prefix=".replicell-", dir=output.parent))
    try:
        os.chmod(staging, DIR_MODE)
        pseudonyms = [row["pseudonym"] for row in rows]
        _write_tsv(
            staging / "counts.tsv",
            ["stable_ensg", *pseudonyms],
            (
                [gene, *(str(int(v)) for v in line)]
                for gene, line in zip(gene_ids, counts, strict=True)
            ),
        )
        _write_tsv(
            staging / "donors.tsv",
            DONOR_COLUMNS,
            ([row[c] for c in DONOR_COLUMNS] for row in rows),
        )
        manifest: dict[str, Any] = {
            "protocol_version": PROTOCOL_VERSION,
            "input_sha256": input_hashes,
            "package_versions": package_versions(),
            "mapping_summary": mapping_summary,
            "n_genes": len(gene_ids),
            "n_donors": len(rows),
            "cells_included": n_included,
            "cells_excluded": int(cell_groups.size - n_included),
            "output_sha256": {
                name: sha256_file(staging / name)
                for name in ("counts.tsv", "donors.tsv")
            },
        }
        fd = os.open(
            staging / "manifest.json", os.O_WRONLY | os.O_CREAT | os.O_EXCL, FILE_MODE
        )
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(manifest, handle, indent=2, sort_keys=True)
            handle.write("\n")
        if output.exists() or output.is_symlink():
            raise PrepareError("output directory already exists")
        os.rename(staging, output)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    logger.info("prepared %d genes x %d donors", len(gene_ids), len(rows))
    return manifest


def build_parser() -> argparse.ArgumentParser:
    """Build the argument parser."""
    parser = argparse.ArgumentParser(prog="replicell")
    sub = parser.add_subparsers(dest="command", required=True)
    prep = sub.add_parser("prepare", help="validate inputs and build pseudobulk")
    for name in ("h5ad", "ev1", "mapping", "protocol", "output"):
        prep.add_argument(f"--{name}", type=Path, required=True)
    prim = sub.add_parser("primary", help="run the frozen primary endpoint model")
    for name in ("prepared", "mapping", "protocol", "output"):
        prim.add_argument(f"--{name}", type=Path, required=True)
    prim.add_argument("--rscript", default="Rscript")
    rob = sub.add_parser("robustness", help="run prespecified sensitivity analyses")
    for name in ("prepared", "primary", "mapping", "protocol", "ev1", "output"):
        rob.add_argument(f"--{name}", type=Path, required=True)
    rob.add_argument("--rscript", default="Rscript")
    from replicell.project_cli import add_commands

    add_commands(sub)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Run the CLI and return a process exit code."""
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    args = build_parser().parse_args(argv)
    from replicell.project_cli import COMMANDS, run_command

    if args.command in COMMANDS:
        try:
            return run_command(args)
        except (ValueError, RuntimeError) as exc:  # project/SDK errors are safe
            logger.error("%s failed: %s", args.command, exc)
            return 2
        except Exception as exc:
            logger.error("%s failed: unexpected %s", args.command, type(exc).__name__)
            return 1
    try:
        if args.command == "primary":
            from replicell.primary import run_primary

            run_primary(
                args.prepared, args.mapping, args.protocol, args.output, args.rscript
            )
        elif args.command == "robustness":
            from replicell.robustness import run_robustness

            run_robustness(
                args.prepared,
                args.primary,
                args.mapping,
                args.protocol,
                args.ev1,
                args.output,
                args.rscript,
            )
        else:
            prepare(args.h5ad, args.ev1, args.mapping, args.protocol, args.output)
    except PrepareError as exc:
        logger.error("%s failed: %s", args.command, exc)
        return 2
    except Exception as exc:  # messages from components may include paths
        logger.error("%s failed: unexpected %s", args.command, type(exc).__name__)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
