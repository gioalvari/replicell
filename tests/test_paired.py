"""Tests for replicell.paired against R 4.5.3 stats::t.test / binom.test."""

from __future__ import annotations

import math

import pytest

from replicell import paired as pr

D1 = [0.5, 1.2, -0.3, 0.8, 1.1, 0.4, 0.9]
D2 = [-2.1, 0.3, -1.4, -0.2, 0, -0.9]

# R: t.test(D1); t.test(D2); binom.test(...)$p.value (options(digits = 17)).
R_T = {
    "D1": dict(
        estimate=0.65714285714285714,
        se=0.19378085666072192,
        df=6,
        p_value=0.014654574082031977,
        ci_low=0.18297818245471220,
        ci_high=1.1313075318310022,
    ),
    "D2": dict(
        estimate=-0.71666666666666667,
        se=0.37542568431640960,
        df=5,
        p_value=0.11454129576849427,
        ci_low=-1.6817291114017623,
        ci_high=0.24839577806842889,
    ),
}


@pytest.mark.parametrize(("name", "data"), [("D1", D1), ("D2", D2)])
def test_t_matches_r(name: str, data: list[float]) -> None:
    got = pr.paired_summary(data)
    assert got["n"] == len(data)
    for k, v in R_T[name].items():
        assert math.isclose(got[k], v, rel_tol=1e-8, abs_tol=1e-12), k


@pytest.mark.parametrize(
    ("data", "p"),
    [
        (D1, 0.12500000000000003),  # binom.test(6, 7)
        (D2, 0.37499999999999994),  # binom.test(1, 5); zero excluded
        ([1.0] * 10 + [-1.0] * 2, 0.038574218750000014),  # binom.test(10, 12)
        ([1.0, -1.0], 1.0),
        ([0.0, 0.0, 0.0], 1.0),
    ],
)
def test_sign_matches_r(data: list[float], p: float) -> None:
    assert math.isclose(pr.sign_test(data), p, rel_tol=1e-12)


def test_leave_one_pair_out() -> None:
    got = pr.leave_one_pair_out([1.0, 2.0, 6.0])
    assert got == {"n": 3, "min": 1.5, "max": 4.0}


def test_permutation_invariance() -> None:
    rev = list(reversed(D1))
    a, b = pr.paired_summary(D1), pr.paired_summary(rev)
    for k in a:
        assert math.isclose(a[k], b[k], rel_tol=1e-12)
    assert pr.sign_test(D1) == pr.sign_test(rev)
    assert pr.leave_one_pair_out(D1) == pr.leave_one_pair_out(tuple(rev))


@pytest.mark.parametrize(
    ("data", "exc"),
    [
        ([1.0], ValueError),
        ([], ValueError),
        ([1.0, float("nan")], ValueError),
        ([1.0, float("inf")], ValueError),
        ([1.0, True], TypeError),
        ([1.0, "2"], TypeError),
        ("12", TypeError),
        ({1.0, 2.0}, TypeError),
    ],
)
def test_invalid(data: object, exc: type[Exception]) -> None:
    for fn in (pr.paired_summary, pr.sign_test, pr.leave_one_pair_out):
        with pytest.raises(exc):
            fn(data)  # type: ignore[arg-type]


def test_degenerate_variance() -> None:
    with pytest.raises(ValueError, match="degenerate"):
        pr.paired_summary([0.3, 0.3, 0.3])
