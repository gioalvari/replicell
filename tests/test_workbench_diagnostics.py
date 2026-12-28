"""Tests of the diagnostics: parser, contract and the real R engine."""

from __future__ import annotations

import copy
import os
import subprocess
from pathlib import Path

import numpy as np
import pytest
from diag_fixture import DIAG, sidecar

from replicell.runtime import stats_dir
from replicell.sdk import Study
from replicell.workbench.diagnostics import (
    flat_fields,
    parse_diagnostics,
    valid_diagnostics,
)
from replicell.workbench.history import valid_record

R = os.environ.get("REPLICELL_TEST_RSCRIPT")
needs_r = pytest.mark.skipif(not R, reason="REPLICELL_TEST_RSCRIPT not set")


def test_parse_round_trip_and_tails() -> None:
    assert parse_diagnostics(sidecar(), "positive", cells=False) == DIAG
    neg = parse_diagnostics(sidecar(), "negative", cells=False)["specificity"]
    assert neg["call"] == "not_specific" and neg["p_value"] == 1
    assert neg["null_supported_rate"] == 0.03


@pytest.mark.parametrize(
    "changes",
    [
        {"specificity__ge": "NA"},
        {"specificity__mean": "nan"},
        {"specificity__status": "bad"},
        {"depth__case": "0"},
        {"depth__estimate": "0.9"},
        {"extra__x": "1"},
        {"specificity__pos": "2001"},
    ],
)
def test_parse_rejects(changes: dict[str, str]) -> None:
    with pytest.raises(ValueError, match="invalid diagnostics"):
        parse_diagnostics(sidecar(**changes), "positive", cells=False)


def test_parse_rejects_missing_cells_and_duplicates() -> None:
    with pytest.raises(ValueError, match="invalid diagnostics"):
        parse_diagnostics(sidecar(), "positive", cells=True)
    with pytest.raises(ValueError, match="invalid diagnostics"):
        parse_diagnostics(sidecar() + "depth.low\t0\n", "positive", cells=False)


def test_saved_runs_of_the_first_version_stay_readable() -> None:
    assert valid_diagnostics(DIAG | {"version": 1})
    assert not valid_diagnostics(DIAG | {"version": 3})


def test_contract_consistency() -> None:
    for path, value in (
        (("specificity", "call"), "not_specific"),
        (("balance", "depth", "ratio"), 2.0),
        (("balance", "depth", "flag"), True),
        (("balance", "depth", "low_donors"), 0),
        (("version",), True),
    ):
        bad = copy.deepcopy(DIAG)
        node = bad
        for key in path[:-1]:
            node = node[key]  # type: ignore[assignment]
        node[path[-1]] = value
        assert not valid_diagnostics(bad)
    assert set(flat_fields(None).values()) == {None}


def _study(
    *, effect: float = 0.0, background: float = 0.0, cells: list[int] | None = None
) -> Study:
    """Six v six donors, 600 genes, 10 up and 10 down signature genes."""
    rng = np.random.default_rng(3)
    base = rng.uniform(3, 8, 600)
    shift = np.r_[np.full(10, effect), np.full(10, -effect), np.zeros(580)]
    if background:
        shift[20:] = background * rng.choice([-1, 1], 580)
    case = np.r_[np.ones(6), np.zeros(6)]
    noise = rng.normal(0, 0.15, (600, 12))
    counts = rng.poisson(np.exp(base[:, None] + shift[:, None] * case + noise))
    ids = [f"d{i}" for i in range(12)]
    ct = ["\t".join(["gene", *ids])]
    ct += ["\t".join([f"g{i}", *map(str, r)]) for i, r in enumerate(counts.tolist())]
    dn = ["donor\tgroup\tage"] + [
        f"{d}\t{'case' if c else 'control'}\t{40 + 3 * (i % 5)}"
        for i, (d, c) in enumerate(zip(ids, case, strict=True))
    ]
    sg = ["gene\tdirection"] + [
        f"g{i}\t{'up' if i < 10 else 'down'}" for i in range(20)
    ]
    cl = None
    if cells is not None:
        rows = [f"{d}\t{n}" for d, n in zip(ids, cells, strict=True)]
        cl = "\n".join(["donor\tcells", *reversed(rows)]) + "\n"
    return Study(
        title="t",
        cell_type="c",
        expected="positive",
        _counts="\n".join(ct) + "\n",
        _donors="\n".join(dn) + "\n",
        _signature="\n".join(sg) + "\n",
        _cells=cl,
    )


def _run(study: Study) -> dict:
    lock = study.audit()["protocol_sha256"]
    return study.run(protocol_sha256=lock, confirmed=True, rscript=R).to_dict()


def test_cells_bind_the_lock_and_are_validated() -> None:
    a, b = _study(cells=[60] * 12), _study(cells=[61] * 12)
    assert len({s.audit()["protocol_sha256"] for s in (_study(), a, b)}) == 3
    with pytest.raises(ValueError, match="positive integers"):
        _study(cells=[0] + [60] * 11).audit()


@needs_r
def test_specific_signal_and_repeatability() -> None:
    study = _study(effect=0.8)
    rec = _run(study)
    assert rec["verdict"] == "supported"
    assert rec["diagnostics"]["specificity"]["call"] == "specific"
    assert _run(study)["diagnostics"] == rec["diagnostics"]
    legacy = {k: v for k, v in rec.items() if k != "diagnostics"}
    assert valid_record(rec) and valid_record(legacy)


@needs_r
def test_supported_but_not_beyond_a_shifted_background() -> None:
    rec = _run(_study(effect=0.2, background=0.8))
    assert rec["verdict"] == "supported"
    assert rec["diagnostics"]["specificity"]["call"] == "not_specific"
    assert rec["diagnostics"]["specificity"]["null_supported_rate"] > 0.2


@needs_r
def test_balance_flags_cells_without_changing_the_fit() -> None:
    cells = [40, 90, 100, 110, 120, 95, 300, 310, 280, 330, 290, 305]
    rec, plain = _run(_study(effect=0.8, cells=cells)), _run(_study(effect=0.8))
    assert rec["estimate"] == plain["estimate"] and rec["se"] == plain["se"]
    b = rec["diagnostics"]["balance"]["cells"]
    assert b["case_median"] == 97.5 and b["control_median"] == 302.5
    assert b["low_donors"] == 1 and b["flag"] and b["adjusted"]["status"] == "ok"
    assert plain["diagnostics"]["balance"]["cells"] is None


_R_CHECK = r"""
Sys.setenv(WORKBENCH_NO_MAIN = "1")
stats <- commandArgs(TRUE)[1]
source(file.path(stats, "workbench.R"))
source(file.path(stats, "R", "workbench_diagnostics.R"))
set.seed(1)
X <- cbind("(Intercept)" = 1, case = rep(0:1, c(9, 7)), a = rnorm(16), b = rnorm(16))
Y <- matrix(rnorm(16 * 40), 16)
f <- wb_fit_many(Y, X)
for (j in 1:40) {
  m <- stats::lm(Y[, j] ~ X[, -1])
  v <- sandwich::vcovHC(m, type = "HC2")
  stopifnot(abs(coef(m)[2] - f$estimate[j]) < 1e-10,
            abs(sqrt(v[2, 2]) - f$se[j]) < 1e-10)
}
level <- runif(1000); up <- 1:30; down <- 31:45
s <- wb_null_sets(level, up, down, 50L)
bin <- ceiling(rank(level) * 20 / 1000)
for (j in 1:50) stopifnot(
  !anyDuplicated(c(s$up[, j], s$down[, j])), all(c(s$up[, j], s$down[, j]) > 45),
  identical(sort(bin[s$up[, j]]), sort(bin[up])),
  identical(sort(bin[s$down[, j]]), sort(bin[down])))
stopifnot(is.null(wb_null_sets(runif(60), 1:15, 16:30, 5L)))
# A shift shared by the signature and every random set must not change the tails.
m <- matrix(rpois(600 * 12, 100), 600)
dimnames(m) <- list(paste0("g", 1:600), letters[1:12])
d <- list(counts = m, up = paste0("g", 1:10), down = paste0("g", 11:20))
X <- cbind("(Intercept)" = 1, case = rep(0:1, each = 6))
sc <- signature_score(m, d$up, d$down)
tails <- function(by) {
  fit <- function(Y) { f <- wb_fit_many(Y, X); f$estimate <- f$estimate + by; f }
  unlist(wb_specificity(d, fit, 10, fit(cbind(sc)))[c("ge", "le", "mean")])
}
a <- tails(0); b <- tails(0.5)
stopifnot(a[1:2] == b[1:2], abs(b[3] - a[3] - 0.5) < 1e-12)
"""


@needs_r
def test_fast_fit_matches_lm_and_sets_are_matched(tmp_path: Path) -> None:
    script = tmp_path / "check.R"
    script.write_text(_R_CHECK)
    proc = subprocess.run(  # noqa: S603 - fixed argv
        [str(R), "--vanilla", str(script), str(stats_dir())],
        cwd=stats_dir().parent,
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
