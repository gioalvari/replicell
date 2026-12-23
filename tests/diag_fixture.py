"""Shared contract-valid diagnostics object and its engine sidecar text."""

DIAG = {
    "version": 1,
    "specificity": {
        "status": "ok",
        "call": "specific",
        "n_sets": 2000,
        "p_value": 1 / 2001,
        "null_mean": 0.0,
        "null_low": -0.1,
        "null_high": 0.1,
        "null_supported_rate": 0.05,
    },
    "balance": {
        "depth": {
            "case_median": 100.0,
            "control_median": 100.0,
            "ratio": 1.0,
            "low_donors": None,
            "flag": False,
            "adjusted": {
                "status": "ok",
                "estimate": 0.4,
                "ci_low": 0.1,
                "ci_high": 0.7,
            },
        },
        "cells": None,
    },
}
SIDECAR = {
    "specificity.status": "ok",
    "specificity.n_sets": "2000",
    "specificity.ge": "0",
    "specificity.le": "2000",
    "specificity.mean": "0",
    "specificity.low": "-0.1",
    "specificity.high": "0.1",
    "specificity.pos": "100",
    "specificity.neg": "60",
    "depth.case": "100",
    "depth.control": "100",
    "depth.low": "0",
    "depth.status": "ok",
    "depth.estimate": "0.4",
    "depth.ci_low": "0.1",
    "depth.ci_high": "0.7",
}


def sidecar(**changes: str) -> str:
    """Render the sidecar, with ``section__key`` overrides."""
    rows = SIDECAR | {k.replace("__", "."): v for k, v in changes.items()}
    return "".join(f"{k}\t{v}\n" for k, v in rows.items())
