"""Tests for the paired within-donor engine (synthetic data only)."""

from __future__ import annotations

import os
import random
import subprocess
from pathlib import Path

import pytest

from replicell import paired_score as ps
from replicell.sdk import Study
from replicell.workbench.diagnostics import valid_diagnostics

N_GENES = 160
UP = [f"g{i:03d}" for i in range(5)]
DOWN = [f"g{i:03d}" for i in range(5, 10)]
SIG = (
    "gene,direction\n"
    + "".join(f"{g},up\n" for g in UP)
    + "".join(f"{g},down\n" for g in DOWN)
)
RSCRIPT = os.environ.get("REPLICELL_TEST_RSCRIPT", "")
needs_r = pytest.mark.skipif(
    not RSCRIPT or not Path(RSCRIPT).is_file(), reason="REPLICELL_TEST_RSCRIPT unset"
)


def _samples(n: int, effect: float, seed: int = 1) -> dict[str, list[int]]:
    rng = random.Random(seed)  # noqa: S311 - synthetic data
    base = [rng.randint(50, 400) for _ in range(N_GENES)]
    out: dict[str, list[int]] = {}
    for p in range(1, n + 1):
        donor = [b * rng.uniform(0.6, 1.6) for b in base]
        for arm in ("control", "case"):
            fold = 1.0
            col = []
            for gi, mu in enumerate(donor):
                if arm == "case":
                    shift = effect * rng.uniform(0.5, 1.5)
                    fold = 2**shift if gi < 5 else 2**-shift if gi < 10 else 1.0
                col.append(max(1, round(mu * fold * rng.uniform(0.85, 1.15))))
            out[f"p{p:04d}_{arm}"] = col
    return out


def _study(
    samples: dict[str, list[int]],
    *,
    order: list[str] | None = None,
    donors_order: list[str] | None = None,
    expected: str = "positive",
    groups: dict[str, str] | None = None,
    cov: bool = False,
) -> Study:
    ids = order or list(samples)
    counts = (
        "gene,"
        + ",".join(ids)
        + "\n"
        + "".join(
            f"g{g:03d}," + ",".join(str(samples[s][g]) for s in ids) + "\n"
            for g in range(N_GENES)
        )
    )
    dids = donors_order or list(samples)
    grp = groups or {s: s.split("_")[1] for s in dids}
    head = "donor,group" + (",age" if cov else "") + "\n"
    donors = head + "".join(
        f"{s},{grp[s]}" + (f",{40 + i}" if cov else "") + "\n"
        for i, s in enumerate(dids)
    )
    return Study(
        title="t",
        cell_type="c",
        expected=expected,
        _counts=counts,
        _donors=donors,
        _signature=SIG,
    )


# ------------------------------------------------------------------ audit
def test_pair_audit_fields_and_warnings() -> None:
    s = _study(_samples(8, 1.0))
    a = ps.pair_audit(s)
    base = s.audit()
    assert a["n_pairs"] == 8
    assert a["df"] == 7
    assert a["method_version"] == ps.PAIRED_METHOD_VERSION
    assert a["protocol_sha256"] != base["protocol_sha256"]
    assert len(a["protocol_sha256"]) == 64
    assert ps.WARN_PAIRED in a["warnings"]
    assert ps.WARN_PAIRED_SMALL in a["warnings"]
    joined = " ".join(a["warnings"])
    assert "Donor independence" not in joined
    assert "Small sample" not in joined
    assert "residual degrees" not in joined
    assert "p0001" not in repr(a)


def test_audit_digest_independent_of_column_order_label_only() -> None:
    smp = _samples(6, 1.0)
    ids = list(smp)
    shuf = ids[:]
    random.Random(3).shuffle(shuf)  # noqa: S311
    a1 = ps.pair_audit(_study(smp))
    a2 = ps.pair_audit(_study(smp, order=shuf, donors_order=ids[::-1]))
    assert a1["n_pairs"] == a2["n_pairs"] == 6
    # digest binds raw text, so a reordered file is a different protocol
    assert a1["protocol_sha256"] != a2["protocol_sha256"]


@pytest.mark.parametrize(
    "mutate, msg",
    [
        ("incomplete", "same samples|exactly one|complete pairs|each group"),
        ("gap", "1..n"),
        ("few", "complete pairs|each group"),
        ("badid", "pNNNN"),
        ("group", "group does not match"),
        ("cov", "covariates"),
    ],
)
def test_invalid_designs(mutate: str, msg: str) -> None:
    smp = _samples(7, 1.0)
    kw: dict[str, object] = {}
    if mutate == "incomplete":
        del smp["p0003_control"]
    elif mutate == "gap":
        smp = {k.replace("p0007", "p0009"): v for k, v in smp.items()}
    elif mutate == "few":
        smp = {k: v for k, v in smp.items() if int(k[1:5]) <= 5}
    elif mutate == "badid":
        smp = {k.replace("p0002_case", "P0002_case"): v for k, v in smp.items()}
    elif mutate == "group":
        g = {s: s.split("_")[1] for s in smp}
        g["p0001_case"], g["p0001_control"] = "control", "case"
        kw["groups"] = g
    elif mutate == "cov":
        kw["cov"] = True
    with pytest.raises(ValueError, match=msg):
        ps.pair_audit(_study(smp, **kw))  # type: ignore[arg-type]


def test_too_many_pairs() -> None:
    smp = {f"p{p:04d}_{a}": [1] for p in range(1, 102) for a in ("case", "control")}
    s = Study(
        title="t",
        cell_type="c",
        expected="positive",
        _counts="gene," + ",".join(smp) + "\ng1," + ",".join("1" for _ in smp) + "\n",
        _donors="donor,group\n" + "".join(f"{k},{k[6:]}\n" for k in smp),
        _signature=SIG,
    )
    with pytest.raises(ValueError):
        ps.pair_audit(s)


# ------------------------------------------------------------------ parser
_HDR = "\t".join(ps.COLUMNS)


def _row(**kw: str) -> str:
    vals = {
        "estimate": "0.5",
        "se": "0.1",
        "df": "7",
        "ci_low": "0.26",
        "ci_high": "0.74",
        "p_value": "0.002",
        "sign_p_value": "0.0078",
        "loo_min": "0.4",
        "loo_max": "0.6",
        "loo_flips": "0",
        "r_version": "4.4.1",
        "edger_version": "4.2.0",
    }
    vals.update(kw)
    return _HDR + "\n" + "\t".join(vals[c] for c in ps.COLUMNS) + "\n"


def test_parse_ok_and_keys() -> None:
    out = ps._parse(_row(), 8, "positive")
    assert tuple(out) == ps.RESULT_KEYS
    assert out["verdict"] == "supported" and out["df"] == 7
    assert ps._parse(_row(), 8, "negative")["verdict"] == "opposite"


@pytest.mark.parametrize(
    "kw",
    [
        {"df": "6"},
        {"se": "0"},
        {"estimate": "NaN"},
        {"p_value": "1.5"},
        {"loo_min": "0.7"},
        {"loo_flips": "9"},
        {"r_version": "x"},
        {"df": "7.5"},
    ],
)
def test_parse_rejects(kw: dict[str, str]) -> None:
    with pytest.raises(RuntimeError):
        ps._parse(_row(**kw), 8, "positive")


def test_fit_unavailable(tmp_path: Path) -> None:
    with pytest.raises(RuntimeError, match="unavailable"):
        ps.fit_pairs(_study(_samples(6, 1.0)), rscript=tmp_path / "nope")


# ------------------------------------------------------------------ R engine
@needs_r
def test_fit_positive_and_shuffle_invariant() -> None:
    smp = _samples(10, 1.0)
    r1 = ps.fit_pairs(_study(smp), rscript=Path(RSCRIPT))
    ids = list(smp)
    shuf = ids[:]
    random.Random(7).shuffle(shuf)  # noqa: S311
    r2 = ps.fit_pairs(
        _study(smp, order=shuf, donors_order=ids[::-1]), rscript=Path(RSCRIPT)
    )
    assert tuple(r1) == (*ps.RESULT_KEYS, "diagnostics")
    assert valid_diagnostics(r1["diagnostics"])
    assert r1["diagnostics"]["balance"]["depth"]["adjusted"]["status"] == (
        "not_applicable"
    )
    assert r1["n_pairs"] == 10 and r1["df"] == 9
    assert r1["estimate"] > 0 and r1["verdict"] == "supported"
    assert r1["sign_p_value"] == pytest.approx(2 / 2**10)
    assert r1["loo_flips"] == 0
    assert r1["loo_min"] <= r1["estimate"] <= r1["loo_max"]
    for k in ps.RESULT_KEYS:
        if isinstance(r1[k], float):
            assert r1[k] == pytest.approx(r2[k], rel=1e-12, abs=1e-12)
        else:
            assert r1[k] == r2[k]
    assert "p0001" not in repr(r1) and "D001" not in repr(r1)


@needs_r
def test_fit_negative_direction() -> None:
    r = ps.fit_pairs(
        _study(_samples(8, -1.0), expected="positive"), rscript=Path(RSCRIPT)
    )
    assert r["estimate"] < 0 and r["ci_high"] < 0 and r["verdict"] == "opposite"


@needs_r
def test_fit_zero_variance_aborts() -> None:
    smp = _samples(6, 0.0)
    for p in range(1, 7):  # case identical to control -> all differences zero
        smp[f"p{p:04d}_case"] = list(smp[f"p{p:04d}_control"])
    with pytest.raises(RuntimeError):
        ps.fit_pairs(_study(smp), rscript=Path(RSCRIPT))


R_CHECK = r"""
source(file.path(Sys.getenv("STATS"), "R", "score.R"))
ct <- read.csv(Sys.getenv("COUNTS"), check.names = FALSE, row.names = 1)
m <- as.matrix(ct); storage.mode(m) <- "double"
up <- sprintf("g%03d", 0:4); dn <- sprintf("g%03d", 5:9)
s <- signature_score(m, up, dn)
ids <- sprintf("p%04d", 1:8)
d <- s[paste0(ids, "_case")] - s[paste0(ids, "_control")]
tt <- t.test(d)
loo <- sapply(seq_along(ids), function(i) {
  keep <- c(paste0(ids[-i], "_case"), paste0(ids[-i], "_control"))
  ss <- signature_score(m[, keep], up, dn)
  mean(ss[paste0(ids[-i], "_case")] - ss[paste0(ids[-i], "_control")])
})
cat(sprintf("%.15g", c(unname(tt$estimate), tt$stderr, tt$conf.int, tt$p.value,
  binom.test(sum(d > 0), sum(d != 0))$p.value, min(loo), max(loo))), sep = "\n")
"""


@needs_r
def test_matches_independent_r_reference(tmp_path: Path) -> None:
    smp = _samples(8, 0.15, seed=5)
    ids = list(smp)
    for p in {i[:5] for i in ids}:  # equal depth in each pair: nothing is thinned
        a, b = sorted((smp[f"{p}_case"], smp[f"{p}_control"]), key=sum)
        a[-1] += sum(b) - sum(a)
    csv = tmp_path / "c.csv"
    csv.write_text(
        "gene,"
        + ",".join(ids)
        + "\n"
        + "".join(
            f"g{g:03d}," + ",".join(str(smp[s][g]) for s in ids) + "\n"
            for g in range(N_GENES)
        )
    )
    env = {"PATH": "/usr/bin:/bin", "STATS": str(ps.stats_dir()), "COUNTS": str(csv)}
    proc = subprocess.run(  # noqa: S603
        [RSCRIPT, "--vanilla", "-e", R_CHECK],
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
        check=True,
    )
    ref = [float(x) for x in proc.stdout.split()]
    r = ps.fit_pairs(_study(smp), rscript=Path(RSCRIPT))
    got = [
        r["estimate"],
        r["se"],
        r["ci_low"],
        r["ci_high"],
        r["p_value"],
        r["sign_p_value"],
        r["loo_min"],
        r["loo_max"],
    ]
    assert got == pytest.approx(ref, rel=1e-10, abs=1e-12)


EQUALISE_CHECK = r"""
invisible(lapply(parse(file.path(Sys.getenv("STATS"), "paired_score.R")), function(e)
  if (length(e) == 3L && as.character(e[[2]])[1] %in% c("PR_THIN_SEED", "pr_equalise"))
    eval(e, globalenv())))
set.seed(1)
m <- matrix(rpois(4000 * 6, rep(c(20, 20, 20, 80, 5, 20), each = 4000)), 4000,
            dimnames = list(paste0("g", 1:4000), NULL))
e <- pr_equalise(m, 1:3, 4:6)
same <- which(colSums(m) == colSums(e))
low <- vapply(1:3, function(i) c(i, i + 3)[which.min(colSums(m)[c(i, i + 3)])], 1)
stopifnot(all(e <= m), identical(m[, low], e[, low]), all(low %in% same),
          abs(log(colSums(e)[1:3] / colSums(e)[4:6])) < 0.03)
o <- sample(4000)
stopifnot(identical(pr_equalise(m[o, ], 1:3, 4:6), e[o, ]))
stopifnot(identical(pr_equalise(m, c(3L, 1L, 2L), c(6L, 4L, 5L)), e))
"""


@needs_r
def test_reads_are_equalised_within_pairs() -> None:
    env = {"PATH": "/usr/bin:/bin", "STATS": str(ps.stats_dir())}
    proc = subprocess.run(  # noqa: S603
        [RSCRIPT, "--vanilla", "-e", EQUALISE_CHECK],
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr


@needs_r
def test_uneven_pairs_have_no_random_set_check() -> None:
    smp = _samples(8, 1.0)
    for name, col in smp.items():
        if name.endswith("control"):
            col[:] = [4 * v for v in col]
    r = ps.fit_pairs(_study(smp), rscript=Path(RSCRIPT))
    assert r["verdict"] == "supported"
    assert r["diagnostics"]["balance"]["depth"]["flag"]
    assert r["diagnostics"]["balance"]["depth"]["ratio"] < 0.3
    assert r["diagnostics"]["specificity"]["call"] == "unavailable"
