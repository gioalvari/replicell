"""Prepare inputs for the Replicell AD v1 case (``protocols/ad.md``).

Reads the Mathys et al. (2019) microglia (Mic) first contrast from the
supplementary workbook and the SEA-AD DLPFC Microglia-PVM H5AD, applies the
frozen eligibility and mapping rules, and writes private donor-level pseudobulk
counts, donor covariates (pseudonyms only) and the mapped signature.

Nothing person-level is logged; only aggregate counts appear in messages and in
``manifest.json``. Every stop rule raises :class:`ProtocolError`.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import os
import platform
import re
import sys
from collections import Counter
from collections.abc import Sequence
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path

import h5py
import numpy as np
import openpyxl

from replicell.cohort import _read_obs_column
from replicell.pseudobulk import aggregate_counts

LOGGER = logging.getLogger(__name__)

PROTOCOL_SHA256 = "1da27477e864d322ea5de85e765cc7940a7dad36b6f696c101f56788235ce635"
SOURCE_SHA256 = "1c29bcbd09acabe4f7960379d75b1f94f39d8599f2ca0d700be954fc4c3e35b5"
H5AD_SHA256 = "3591220dc13aa39aa1d8d551fb8384bd32b205920cae79f399d11b1e72e07011"

SHEET = "Mic"
HEADER = (
    "IndModel.adj.pvals",
    "no.pathology.mean",
    "pathology.mean",
    "IndModel.FC",
    "MixedModel.z",
    "MixedModel.p",
    "DEGs.Ind.Model",
    "DEGs.Ind.Mix.models",
)
EXPECTED_IND = 49
EXPECTED_MIX = 35
EXPECTED_MIX_DIR = {"up": 22, "down": 13}
APPROVED = {"TMEM2": ("CEMIP2", "ENSG00000135048")}
ABSENT = {"GPX1"}
EXPECTED_MAPPED = {"up": 21, "down": 13}
EXPECTED_EXACT = {"up": 21, "down": 12}

ASSAY = "10x 3' v3"
HIGH = ("Intermediate", "High")
LOW = ("Not AD", "Low")
REFERENCE = "Reference"
EXPECTED_NUCLEI_TOTAL = 42486
EXPECTED_NUCLEI = 39326
EXPECTED_GROUPS = {"high": 59, "low": 21}
EXPECTED_DF = 73
OBS = {
    "donor": "donor_id",
    "assay": "assay",
    "adnc": "ADNC",
    "age": "Age at death",
    "sex": "sex",
    "pmi": "PMI",
    "joinid": "observation_joinid",
}
DONOR_HEADER = ("pseudonym", "adnc", "age", "sex", "pmi", "n_cells")
SIGNATURE_HEADER = ("stable_ensg", "direction", "exact")
ENSG_RE = re.compile(r"^ENSG\d{11}$")
LEV_TOL = 1e-8


class ProtocolError(ValueError):
    """Raised when an input violates a frozen protocol stop rule."""


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise ProtocolError(msg)


def sha256(path: Path) -> str:
    """Return the SHA-256 hex digest of a file.

    Parameters
    ----------
    path : Path
        File to hash.

    Returns
    -------
    str
        Lower-case hex digest.
    """
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


# --------------------------------------------------------------------- source
@dataclass(frozen=True)
class SourceGene:
    """A Mathys Mic combined-model DEG with its direction."""

    symbol: str
    direction: str


def read_source(path: Path) -> list[SourceGene]:
    """Read the Mic first contrast and return the 35 combined-model DEGs.

    Parameters
    ----------
    path : Path
        Mathys et al. supplementary workbook (MOESM4).

    Returns
    -------
    list[SourceGene]
        Genes with ``DEGs.Ind.Mix.models`` TRUE, in sheet order.
    """
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        _check(SHEET in wb.sheetnames, "source: Mic sheet missing")
        rows = wb[SHEET].iter_rows(min_row=2, max_col=9, values_only=True)
        header = next(rows, None)
        _check(
            header is not None and tuple(header[1:9]) == HEADER,
            "source: unexpected Mic header",
        )
        n_ind = 0
        out: list[SourceGene] = []
        seen: set[str] = set()
        for row in rows:
            gene = row[0]
            if gene is None:
                break
            _check(
                isinstance(gene, str) and gene == gene.strip() and gene != "",
                "source: invalid gene symbol",
            )
            fc, z, ind, mix = row[4], row[5], row[7], row[8]
            _check(
                isinstance(ind, bool) and isinstance(mix, bool),
                "source: DEG flags must be logical",
            )
            _check(not (mix and not ind), "source: mixed call without independent call")
            n_ind += int(ind)
            if not mix:
                continue
            _check(gene not in seen, "source: duplicate DEG symbol")
            seen.add(gene)
            for v in (fc, z):
                _check(
                    isinstance(v, (int, float))
                    and not isinstance(v, bool)
                    and np.isfinite(v)
                    and v != 0,
                    "source: invalid FC or z",
                )
            _check((fc > 0) == (z > 0), "source: FC and mixed-model z disagree")
            out.append(SourceGene(gene, "up" if fc > 0 else "down"))
    finally:
        wb.close()
    _check(n_ind == EXPECTED_IND, "source: unexpected number of independent calls")
    _check(len(out) == EXPECTED_MIX, "source: unexpected number of combined calls")
    dirs = Counter(g.direction for g in out)
    _check(dict(dirs) == EXPECTED_MIX_DIR, "source: unexpected up/down split")
    return out


# --------------------------------------------------------------------- mapping
def map_signature(
    genes: Sequence[SourceGene], gene_ids: Sequence[str], feature_names: Sequence[str]
) -> list[tuple[str, str, bool]]:
    """Map source symbols to stable ENSG IDs per the protocol.

    Parameters
    ----------
    genes : Sequence[SourceGene]
        Source DEGs.
    gene_ids : Sequence[str]
        ``raw/var`` index (stable ENSG), in matrix order.
    feature_names : Sequence[str]
        ``raw/var`` ``feature_name``, aligned with ``gene_ids``.

    Returns
    -------
    list[tuple[str, str, bool]]
        ``(stable_ensg, direction, exact)`` per mapped gene, in source order.
    """
    _check(len(gene_ids) == len(feature_names), "mapping: var columns misaligned")
    by_name: dict[str, list[str]] = {}
    for gid, name in zip(gene_ids, feature_names, strict=True):
        by_name.setdefault(name, []).append(gid)
    out: list[tuple[str, str, bool]] = []
    for g in genes:
        if g.symbol in ABSENT:
            _check(
                g.symbol not in by_name, "mapping: excluded gene unexpectedly present"
            )
            continue
        if g.symbol in APPROVED:
            sym, ensg = APPROVED[g.symbol]
            _check(g.symbol not in by_name, "mapping: previous symbol present")
            _check(by_name.get(sym) == [ensg], "mapping: approved symbol mismatch")
            out.append((ensg, g.direction, False))
            continue
        hits = by_name.get(g.symbol, [])
        _check(len(hits) == 1, "mapping: symbol missing or ambiguous")
        out.append((hits[0], g.direction, True))
    ids = [o[0] for o in out]
    _check(len(set(ids)) == len(ids), "mapping: duplicate ENSG")
    _check(all(ENSG_RE.match(i) for i in ids), "mapping: invalid ENSG")
    dirs = Counter(o[1] for o in out)
    exact = Counter(o[1] for o in out if o[2])
    _check(dict(dirs) == EXPECTED_MAPPED, "mapping: unexpected mapped split")
    _check(dict(exact) == EXPECTED_EXACT, "mapping: unexpected exact split")
    return out


# --------------------------------------------------------------------- cohort
@dataclass(frozen=True)
class Cohort:
    """Eligible donors (sorted) and per-cell donor index (-1 = excluded)."""

    groups: np.ndarray
    donors: list[dict[str, str]]


def _single(values: np.ndarray, what: str) -> str:
    uniq = set(values.tolist())
    _check(len(uniq) == 1, f"cohort: {what} inconsistent within a donor")
    v = uniq.pop()
    _check(isinstance(v, str) and v != "", f"cohort: {what} missing")
    return v


def build_cohort(obs: h5py.Group) -> Cohort:
    """Apply eligibility and build donor covariates under pseudonyms.

    Parameters
    ----------
    obs : h5py.Group
        H5AD ``obs`` group.

    Returns
    -------
    Cohort
        Per-cell donor index and donor records ordered by pseudonym.
    """
    col = {k: _read_obs_column(obs, v) for k, v in OBS.items()}
    n = col["donor"].shape[0]
    _check(n == EXPECTED_NUCLEI_TOTAL, "cohort: unexpected total nuclei")
    _check(all(c.shape[0] == n for c in col.values()), "cohort: obs length mismatch")
    index_key = obs.attrs.get("_index", "_index")
    index_key = index_key.decode() if isinstance(index_key, bytes) else index_key
    keys = _read_obs_column(obs, index_key)
    _check(len(set(keys.tolist())) == n, "cohort: duplicate nucleus keys")
    _check(len(set(col["joinid"].tolist())) == n, "cohort: duplicate join IDs")
    adnc_ok = set(HIGH) | set(LOW) | {REFERENCE}
    _check(set(col["adnc"].tolist()) <= adnc_ok, "cohort: unknown ADNC value")

    eligible = (col["assay"] == ASSAY) & (col["adnc"] != REFERENCE)
    _check(int(eligible.sum()) == EXPECTED_NUCLEI, "cohort: unexpected eligible nuclei")
    donor_ids = sorted(set(col["donor"][eligible].tolist()))
    pos = {d: i for i, d in enumerate(donor_ids)}
    groups = np.full(n, -1, dtype=np.int64)
    groups[eligible] = [pos[d] for d in col["donor"][eligible]]

    donors: list[dict[str, str]] = []
    for i, d in enumerate(donor_ids):
        m = col["donor"] == d  # all nuclei of the donor, for consistency checks
        rec = {"pseudonym": f"D{i + 1:03d}"}
        for k in ("adnc", "age", "sex", "pmi"):
            rec[k] = _single(col[k][m], k)
        _check(rec["adnc"] != REFERENCE, "cohort: reference donor eligible")
        rec["n_cells"] = str(int((groups == i).sum()))
        donors.append(rec)
    hi = sum(r["adnc"] in HIGH for r in donors)
    _check(
        {"high": hi, "low": len(donors) - hi} == EXPECTED_GROUPS,
        "cohort: unexpected group sizes",
    )
    return Cohort(groups, donors)


def design_check(donors: Sequence[dict[str, str]]) -> dict[str, float]:
    """Check rank, residual df and leverage of the primary donor design.

    Parameters
    ----------
    donors : Sequence[dict[str, str]]
        Donor records.

    Returns
    -------
    dict[str, float]
        ``n_params``, ``df_resid`` and ``max_leverage``.
    """
    cols = [np.ones(len(donors)), np.array([d["adnc"] in HIGH for d in donors], float)]
    for k in ("age", "sex", "pmi"):
        levels = sorted({d[k] for d in donors})
        cols += [np.array([d[k] == lv for d in donors], float) for lv in levels[1:]]
    x = np.column_stack(cols)
    rank = int(np.linalg.matrix_rank(x))
    _check(rank == x.shape[1], "design: not full rank")
    df = x.shape[0] - x.shape[1]
    _check(df == EXPECTED_DF, "design: unexpected residual df")
    q, _ = np.linalg.qr(x)
    lev = float((q**2).sum(axis=1).max())
    _check(lev < 1 - LEV_TOL, "design: leverage of one")
    return {"n_params": x.shape[1], "df_resid": df, "max_leverage": round(lev, 6)}


# --------------------------------------------------------------------- output
def _write_new(path: Path, text: str) -> None:
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def _tsv(header: Sequence[str], rows: Sequence[Sequence[str]]) -> str:
    return "".join("\t".join(r) + "\n" for r in [list(header), *rows])


def _feature_names(h5: h5py.File) -> list[str]:
    var = h5["raw/var"]
    _check("feature_name" in var, "h5ad: raw/var feature_name missing")
    return [str(x) for x in _read_obs_column(var, "feature_name").tolist()]


def run(h5ad: Path, source: Path, protocol: Path, output: Path) -> dict[str, object]:
    """Validate inputs and write the prepared files.

    Parameters
    ----------
    h5ad, source, protocol : Path
        Pinned inputs.
    output : Path
        New directory (must not exist).

    Returns
    -------
    dict[str, object]
        The manifest written to ``manifest.json``.
    """
    _check(not output.exists(), "output exists; refusing to overwrite")
    hashes = {
        "h5ad": sha256(h5ad),
        "source": sha256(source),
        "protocol": sha256(protocol),
    }
    _check(
        hashes
        == {"h5ad": H5AD_SHA256, "source": SOURCE_SHA256, "protocol": PROTOCOL_SHA256},
        "input SHA256 mismatch",
    )
    genes = read_source(source)
    with h5py.File(h5ad, "r") as h5:
        cohort = build_cohort(h5["obs"])
        gene_ids, counts = aggregate_counts(h5, cohort.groups, len(cohort.donors))
        names = _feature_names(h5)
    _check(all(ENSG_RE.match(g) for g in gene_ids), "h5ad: non-stable gene IDs")
    signature = map_signature(genes, gene_ids, names)
    design = design_check(cohort.donors)
    _check(int(counts.sum(axis=0).min()) > 0, "counts: empty library")
    n_cells = [int(d["n_cells"]) for d in cohort.donors]
    _check(sum(n_cells) == EXPECTED_NUCLEI, "counts: nuclei total mismatch")

    pseud = [d["pseudonym"] for d in cohort.donors]
    texts = {
        "counts.tsv": _tsv(
            ["stable_ensg", *pseud],
            [
                [g, *map(str, row.tolist())]
                for g, row in zip(gene_ids, counts, strict=True)
            ],
        ),
        "donors.tsv": _tsv(
            DONOR_HEADER, [[d[k] for k in DONOR_HEADER] for d in cohort.donors]
        ),
        "signature.tsv": _tsv(
            SIGNATURE_HEADER,
            [[e, d, "TRUE" if x else "FALSE"] for e, d, x in signature],
        ),
    }
    manifest: dict[str, object] = {
        "purpose": "Replicell AD v1 prepared inputs (protocols/ad.md)",
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "input_sha256": hashes,
        "output_sha256": {
            k: hashlib.sha256(v.encode()).hexdigest() for k, v in texts.items()
        },
        "aggregate": {
            "n_nuclei_total": EXPECTED_NUCLEI_TOTAL,
            "n_nuclei_included": EXPECTED_NUCLEI,
            "n_donors": len(pseud),
            "n_high_adnc": EXPECTED_GROUPS["high"],
            "n_low_adnc": EXPECTED_GROUPS["low"],
            "adnc_counts": dict(
                sorted(Counter(d["adnc"] for d in cohort.donors).items())
            ),
            "n_genes": len(gene_ids),
            "source_independent_calls": EXPECTED_IND,
            "source_combined_calls": EXPECTED_MIX,
            "signature_mapped": dict(Counter(s[1] for s in signature)),
            "signature_exact": dict(Counter(s[1] for s in signature if s[2])),
            "design": design,
            "nuclei_per_donor_min_median_max": [
                min(n_cells),
                int(np.median(n_cells)),
                max(n_cells),
            ],
        },
        "provenance": {
            "code_sha256": {"replicell/ad_inputs.py": sha256(Path(__file__))},
            "python": platform.python_version(),
            "h5py": h5py.__version__,
            "numpy": np.__version__,
            "openpyxl": openpyxl.__version__,
        },
    }
    os.mkdir(output, 0o700)
    for name, text in texts.items():
        _write_new(output / name, text)
    _write_new(
        output / "manifest.json", json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    )
    return manifest


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entry point.

    Parameters
    ----------
    argv : Sequence[str] | None
        Arguments (defaults to ``sys.argv[1:]``).

    Returns
    -------
    int
        Exit status.
    """
    p = argparse.ArgumentParser(prog="python -m replicell.ad_inputs")
    for a in ("--h5ad", "--source", "--protocol", "--output"):
        p.add_argument(a, type=Path, required=True)
    args = p.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    try:
        m = run(args.h5ad, args.source, args.protocol, args.output)
    except (ProtocolError, ValueError, OSError) as exc:
        LOGGER.error("ad_inputs failed: %s", exc)
        return 1
    agg = m["aggregate"]
    if not isinstance(agg, dict):
        return 1
    LOGGER.info(
        "ok: %d donors, %d nuclei, %d genes, %d signature genes",
        agg["n_donors"],
        agg["n_nuclei_included"],
        agg["n_genes"],
        sum(agg["signature_mapped"].values()),
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
