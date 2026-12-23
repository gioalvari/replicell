"""Synthetic five-cohort demonstration project (no real data).

``init_many`` writes a new private directory with five labelled synthetic
pseudobulk cohorts, each a valid single-study ``replicell.yaml`` project, plus a
top-level ``multicohort.yaml`` manifest. Data are deterministic, seeded and
obviously synthetic; the effects are fixed by design, not tuned to any p-value.
"""

from __future__ import annotations

import os
import shutil
import tempfile
from pathlib import Path

import numpy as np

from replicell.project import CONFIG_NAME, DIR_MODE, FILE_MODE, GITIGNORE

__all__ = ["MANIFEST_NAME", "init_many"]

MANIFEST_NAME = "multicohort.yaml"
N_UP = 6
N_DOWN = 6
N_BACKGROUND = 220
LABELS: tuple[str, ...] = tuple(f"cohort-{c}" for c in "abcde")
# Per cohort: (seed, cases, controls, signed effect log2 scale, noise sd, depth).
COHORTS: tuple[tuple[int, int, int, float, float, float], ...] = (
    (101, 12, 12, 0.8, 0.25, 1.0),
    (202, 10, 14, 0.5, 0.35, 1.6),
    (303, 16, 13, 0.15, 0.30, 0.7),
    (404, 11, 10, -0.3, 0.40, 1.2),
    (505, 14, 16, 1.0, 0.20, 2.0),
)
GITIGNORE_MANY = GITIGNORE + "*/.replicell/\n"


def _genes() -> tuple[list[str], list[str], list[str]]:
    up = [f"SYNUP{i:02d}" for i in range(1, N_UP + 1)]
    down = [f"SYNDN{i:02d}" for i in range(1, N_DOWN + 1)]
    bg = [f"SYNBG{i:03d}" for i in range(1, N_BACKGROUND + 1)]
    return up, down, bg


def _signature_text() -> str:
    up, down, _ = _genes()
    rows = [f"{g}\tup" for g in up] + [f"{g}\tdown" for g in down]
    return "gene\tdirection\n" + "\n".join(rows) + "\n"


def _cohort_texts(index: int, label: str) -> tuple[str, str]:
    seed, n_case, n_ctrl, effect, noise, depth = COHORTS[index]
    rng = np.random.default_rng(seed)
    up, down, bg = _genes()
    genes = up + down + bg
    n_genes, n = len(genes), n_case + n_ctrl
    base = rng.uniform(3.0, 9.0, size=n_genes)  # distinct log2 base profile
    gene_eff = np.zeros(n_genes)
    gene_eff[:N_UP] = effect * rng.uniform(0.3, 1.5, size=N_UP)
    gene_eff[N_UP : N_UP + N_DOWN] = -effect * rng.uniform(0.3, 1.5, size=N_DOWN)
    groups = ["case"] * n_case + ["control"] * n_ctrl
    is_case = np.array([g == "case" for g in groups], dtype=float)
    age = np.round(rng.uniform(30.0, 80.0, size=n), 1)
    lib = depth * rng.lognormal(0.0, 0.25, size=n)
    log_mu = (
        base[:, None]
        + gene_eff[:, None] * is_case[None, :]
        + rng.normal(0.0, noise, size=(n_genes, n))
        + 0.004 * (age[None, :] - 55.0)
    )
    counts = rng.poisson(np.exp2(log_mu) * lib[None, :])
    letter = label.rsplit("-", 1)[1].upper()
    donors = [f"SYN{letter}{i:03d}" for i in range(1, n + 1)]
    ctext = "\t".join(["gene", *donors]) + "\n"
    ctext += "".join(
        "\t".join([g, *map(str, counts[j].tolist())]) + "\n"
        for j, g in enumerate(genes)
    )
    dtext = "donor\tgroup\tage\n" + "".join(
        f"{d}\t{g}\t{a!r}\n"
        for d, g, a in zip(donors, groups, age.tolist(), strict=True)
    )
    return ctext, dtext


def _cohort_yaml(label: str) -> str:
    return (
        "version: 1\n"
        f"title: Synthetic demonstration {label}\n"
        "cell_type: Synthetic cell type\n"
        "expected: positive\n"
        "signature: signature.tsv\n"
        "data:\n"
        "  counts: counts.tsv\n"
        "  donors: donors.tsv\n"
    )


def _manifest() -> str:
    lines = [
        "version: 1",
        "title: Synthetic five-cohort demonstration",
        "contrast: case minus control",
        "independence: reviewed",
        "comparability: reviewed",
        "studies:",
    ]
    for label in LABELS:
        lines += [f"  - label: {label}", f"    config: {label}/{CONFIG_NAME}"]
    return "\n".join(lines) + "\n"


def _write(path: Path, text: str) -> None:
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, FILE_MODE)
    with os.fdopen(fd, "w", encoding="utf-8") as handle:
        handle.write(text)


def init_many(directory: str | Path) -> Path:
    """Create a new private project with five synthetic cohorts.

    Parameters
    ----------
    directory : str or Path
        New directory; must not exist, its parent must.

    Returns
    -------
    Path
        The ``multicohort.yaml`` manifest of the new project.
    """
    target = Path(directory).expanduser().absolute()
    if target.exists() or target.is_symlink():
        raise ValueError("project directory already exists")
    if not target.parent.is_dir():
        raise ValueError("project parent directory does not exist")
    staging = Path(tempfile.mkdtemp(prefix=".replicell-many-", dir=target.parent))
    try:
        os.chmod(staging, DIR_MODE)
        signature = _signature_text()
        for i, label in enumerate(LABELS):
            sub = staging / label
            sub.mkdir(mode=DIR_MODE)
            os.chmod(sub, DIR_MODE)
            counts, donors = _cohort_texts(i, label)
            _write(sub / "counts.tsv", counts)
            _write(sub / "donors.tsv", donors)
            _write(sub / "signature.tsv", signature)
            _write(sub / CONFIG_NAME, _cohort_yaml(label))
            _write(sub / ".gitignore", GITIGNORE)
        _write(staging / ".gitignore", GITIGNORE_MANY)
        _write(staging / MANIFEST_NAME, _manifest())
        if target.exists() or target.is_symlink():
            raise ValueError("project directory already exists")
        os.rename(staging, target)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    return target / MANIFEST_NAME
