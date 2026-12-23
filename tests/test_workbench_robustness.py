"""Tests for the robustness sidecar parser and validator (synthetic)."""

from __future__ import annotations

import copy
from typing import Any

import pytest

from replicell.workbench.robustness import parse_robustness, valid_robustness

HEAD = "kind\tindex\tstatus\ta\tb\tc\td\te"
LOO = "loo\t0\tpartial\t10\t9\t1\t-0.1\t0.8"
PLAN = "planning\t0\tok\t0.6\t0.2\t0.7\t0.95\tNA"
VARS = [
    "unadjusted\t0\tok\t0.5\t0.2\t0.8\tNA\tNA",
    "omit\t1\tunavailable\tNA\tNA\tNA\tNA\tNA",
    "omit\t2\tok\t0.40000000000000002\t0.1\t0.7\tNA\tNA",
]


def audit(k: int = 2, n: tuple[int, int] = (5, 5), genes: int = 100) -> dict:
    return {
        "covariates": [f"c{i}" for i in range(k)],
        "n_case": n[0],
        "n_control": n[1],
        "n_genes": genes,
        "expected": "positive",
    }


def text(variants: list[str] = VARS, loo: str = LOO, plan: str = PLAN) -> str:
    return "\n".join([HEAD, *variants, loo, plan]) + "\n"


def good() -> dict[str, Any]:
    return parse_robustness(text(), audit(), 0.5)


def test_parse_exact_object() -> None:
    value = good()
    assert value == {
        "version": 1,
        "variants": [
            {
                "kind": "unadjusted",
                "index": 0,
                "status": "ok",
                "estimate": 0.5,
                "ci_low": 0.2,
                "ci_high": 0.8,
            },
            {
                "kind": "omit",
                "index": 1,
                "status": "unavailable",
                "estimate": None,
                "ci_low": None,
                "ci_high": None,
            },
            {
                "kind": "omit",
                "index": 2,
                "status": "ok",
                "estimate": 0.4,
                "ci_low": 0.1,
                "ci_high": 0.7,
            },
        ],
        "loo": {
            "status": "partial",
            "total": 10,
            "valid": 9,
            "flips": 1,
            "min": -0.1,
            "max": 0.8,
        },
        "planning": {
            "mde80": 0.6,
            "power_small": 0.2,
            "power_medium": 0.7,
            "power_large": 0.95,
        },
    }
    assert valid_robustness(value, audit(), 0.5)


def test_no_covariates_and_single_covariate() -> None:
    assert parse_robustness(text([]), audit(0), 0.5)["variants"] == []
    one = parse_robustness(text(VARS[:1]), audit(1), 0.5)
    assert [v["kind"] for v in one["variants"]] == ["unadjusted"]


def test_budget_and_unavailable_loo() -> None:
    big = audit(genes=700_000)  # 700k * 100 > 60M
    value = parse_robustness(text(loo="loo\t0\tbudget\t10\t0\t0\tNA\tNA"), big, 0.5)
    assert value["loo"]["status"] == "budget"
    with pytest.raises(ValueError):
        parse_robustness(text(loo="loo\t0\tbudget\t10\t0\t0\tNA\tNA"), audit(), 0.5)
    with pytest.raises(ValueError):
        parse_robustness(text(), big, 0.5)
    none = parse_robustness(
        text(loo="loo\t0\tunavailable\t10\t0\t0\tNA\tNA"), audit(), 0.5
    )
    assert none["loo"]["min"] is None


@pytest.mark.parametrize(
    "bad",
    [
        "",
        text().replace("kind\t", "Kind\t"),
        text().replace("\tNA\tNA\n", "\tNA\n", 1),
        text().replace("ok\t0.5", "ok\tnan"),
        text().replace("ok\t0.5", "ok\tInf"),
        text().replace("ok\t0.5", "ok\t0x1"),
        text().replace("ok\t0.5\t0.2", "ok\t0.1\t0.2"),  # estimate outside CI
        text().replace("unavailable\tNA", "unavailable\t0.1"),
        text().replace("omit\t2", "omit\t3"),
        text().replace("unadjusted", "omit"),
        text().replace("omit\t1", "full\t1"),
        text(VARS[:2]),  # missing variant for k=2
        text(VARS + ["omit\t3\tok\t0.4\t0.1\t0.7\tNA\tNA"]),
        text(loo="loo\t0\tpartial\t9\t9\t1\t-0.1\t0.8"),  # total != n
        text(loo="loo\t0\tpartial\t10\t9\t10\t-0.1\t0.8"),  # flips > valid
        text(loo="loo\t0\tcomplete\t10\t9\t1\t-0.1\t0.8"),
        text(loo="loo\t0\tpartial\t10\t9\t1\t0.8\t-0.1"),  # min > max
        text(loo="loo\t0\tpartial\t10\t9\t0\t-0.1\t0.8"),  # sign/flip mismatch
        text(loo="loo\t0\tpartial\t10\t9\t1\t0.1\t0.8"),
        text(loo="loo\t0\tpartial\t10\t9\t1\tNA\t0.8"),
        text(loo="loo\t0\tunavailable\t10\t0\t0\t0.1\tNA"),
        text(loo="loo\t0\tpartial\t10\t9.0\t1\t-0.1\t0.8"),
        text(loo="loo\t1\tpartial\t10\t9\t1\t-0.1\t0.8"),
        text(plan="planning\t0\tok\t0.6\t0.7\t0.2\t0.95\tNA"),  # non-monotonic
        text(plan="planning\t0\tok\t0.6\t0.2\t0.7\t1.5\tNA"),
        text(plan="planning\t0\tok\t0.6\t0.01\t0.7\t0.95\tNA"),  # < alpha
        text(plan="planning\t0\tok\t0.4\t0.2\t0.7\t0.95\tNA"),  # mde vs power
        text(plan="planning\t0\tok\t-0.6\t0.2\t0.7\t0.95\tNA"),
        text(plan="planning\t0\tok\t0.6\t0.2\t0.7\t0.95\t1"),
        text(plan="planning\t0\tna\t0.6\t0.2\t0.7\t0.95\tNA"),
        text() + "extra\n",
        "x" * 20_000,
    ],
)
def test_parse_rejects(bad: str) -> None:
    with pytest.raises(ValueError) as err:
        parse_robustness(bad, audit(), 0.5)
    assert "c0" not in str(err.value)


@pytest.mark.parametrize(
    "bad_audit",
    [
        None,
        {},
        {**audit(), "n_case": True},
        {**audit(), "covariates": "c0"},
        {**audit(), "n_genes": 0},
    ],
)
def test_bad_audit_or_estimate(bad_audit: object) -> None:
    assert not valid_robustness(good(), bad_audit, 0.5)
    assert not valid_robustness(good(), audit(), True)
    assert not valid_robustness(good(), audit(), float("nan"))


def _mutate(path: tuple, value: object) -> dict[str, Any]:
    obj: Any = copy.deepcopy(good())
    target = obj
    for key in path[:-1]:
        target = target[key]
    target[path[-1]] = value
    return obj


@pytest.mark.parametrize(
    ("path", "value"),
    [
        (("version",), True),
        (("version",), 2),
        (("variants", 0, "index"), False),
        (("loo", "total"), 10.0),
        (("loo", "valid"), True),
        (("planning", "mde80"), True),
        (("planning", "power_small"), "0.2"),
        (("variants", 0, "estimate"), None),
        (("loo", "user"), "x"),
        (("donors",), []),
        (("variants",), {}),
        (("loo",), []),
        (("planning",), None),
    ],
)
def test_validator_strict(path: tuple, value: object) -> None:
    assert not valid_robustness(_mutate(path, value), audit(), 0.5)


def test_zero_estimate_and_negative_primary() -> None:
    zero = _mutate(("loo", "flips"), 0)
    assert valid_robustness(zero, audit(), 0.0)
    assert not valid_robustness(good(), audit(), 0.0)
    neg = _mutate(("loo", "min"), -0.8)
    neg["loo"]["max"] = 0.1
    assert valid_robustness(neg, audit(), -0.5)
    neg["loo"]["flips"] = 9
    assert not valid_robustness(neg, audit(), -0.5)
    neg["loo"]["min"] = -0.0 + 0.05
    assert valid_robustness(neg, audit(), -0.5)
