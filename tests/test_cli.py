"""Tests for the replicell CLI with mocked pipeline components."""

from __future__ import annotations

import json
import stat
import sys
import types
from pathlib import Path

import h5py
import numpy as np
import pytest

from replicell import cli

N_DONORS = cli.EXPECTED_DONORS
CELLS_PER_DONOR = 2


def _rows(n: int = N_DONORS) -> list[dict[str, str]]:
    return [
        {
            "pseudonym": f"D{i:02d}",
            "diagnosis": "T2D" if i % 2 else "ND",
            "age": "50",
            "sex": "F",
            "chemistry": "v3",
            "bmi_ev1": "25.0",
            "bmi_h5ad": "25.0",
            "n_cells": str(CELLS_PER_DONOR),
        }
        for i in range(n)
    ]


def _groups() -> np.ndarray:
    return np.array(
        [*np.repeat(np.arange(N_DONORS), CELLS_PER_DONOR), -1, -1], dtype=np.int64
    )


@pytest.fixture
def inputs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> dict[str, Path]:
    paths = {
        "h5ad": tmp_path / "in.h5ad",
        "ev1": tmp_path / "ev1.xlsx",
        "mapping": tmp_path / "map.tsv",
        "protocol": tmp_path / "protocol.md",
    }
    with h5py.File(paths["h5ad"], "w") as h5:
        h5.create_dataset("x", data=np.zeros(1))
    for key in ("ev1", "mapping", "protocol"):
        paths[key].write_text(f"synthetic {key}\n")
    monkeypatch.setattr(
        cli, "EXPECTED_SHA256", {k: cli.sha256_file(p) for k, p in paths.items()}
    )
    return paths


@pytest.fixture
def components(monkeypatch: pytest.MonkeyPatch) -> dict[str, object]:
    state: dict[str, object] = {"rows": _rows(), "groups": _groups()}

    def build_cohort(h5, ev1):
        return state["rows"], state["groups"]

    def validate_mapping(h5, mapping):
        return {"mapped": 2, "absent": 0}

    def aggregate_counts(h5, cell_groups, n_donors):
        return ["ENSG00000000001", "ENSG00000000002"], np.ones(
            (2, n_donors), dtype=np.int64
        )

    for name, attr, fn in (
        ("cohort", "build_cohort", build_cohort),
        ("features", "validate_mapping", validate_mapping),
        ("pseudobulk", "aggregate_counts", aggregate_counts),
    ):
        module = types.ModuleType(f"replicell.{name}")
        setattr(module, attr, fn)
        monkeypatch.setitem(sys.modules, f"replicell.{name}", module)
    return state


def _argv(paths: dict[str, Path], output: Path) -> list[str]:
    argv = ["prepare"]
    for key, path in paths.items():
        argv += [f"--{key}", str(path)]
    return [*argv, "--output", str(output)]


def test_prepare_success(inputs, components, tmp_path):
    out = tmp_path / "out"
    assert cli.main(_argv(inputs, out)) == 0
    assert stat.S_IMODE(out.stat().st_mode) == 0o700
    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["n_donors"] == N_DONORS
    assert manifest["n_genes"] == 2
    assert manifest["cells_included"] == N_DONORS * CELLS_PER_DONOR
    assert manifest["cells_excluded"] == 2
    assert manifest["input_sha256"] == cli.EXPECTED_SHA256
    for name, digest in manifest["output_sha256"].items():
        assert cli.sha256_file(out / name) == digest
        assert stat.S_IMODE((out / name).stat().st_mode) == 0o600
    header = (out / "counts.tsv").read_text().splitlines()[0].split("\t")
    assert header[0] == "stable_ensg" and len(header) == N_DONORS + 1
    text = (out / "manifest.json").read_text()
    assert str(tmp_path) not in text and "D00" not in text
    assert not list(tmp_path.glob(".replicell-*"))


def test_hash_mismatch_stops_before_processing(inputs, components, tmp_path, caplog):
    inputs["ev1"].write_text("tampered\n")
    components["rows"] = None  # would crash if processing started
    out = tmp_path / "out"
    assert cli.main(_argv(inputs, out)) == 2
    assert not out.exists()
    assert "mismatch for input 'ev1'" in caplog.text
    assert str(tmp_path) not in caplog.text


def test_existing_output_refused(inputs, components, tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    (out / "keep.txt").write_text("x")
    assert cli.main(_argv(inputs, out)) == 2
    assert (out / "keep.txt").read_text() == "x"


def test_missing_input(inputs, components, tmp_path):
    inputs["protocol"].unlink()
    assert cli.main(_argv(inputs, tmp_path / "out")) == 2


def test_unexpected_donor_count(inputs, components, tmp_path):
    components["rows"] = _rows(N_DONORS - 1)
    out = tmp_path / "out"
    assert cli.main(_argv(inputs, out)) == 2
    assert not out.exists()


def test_cell_count_disagreement(inputs, components, tmp_path):
    rows = _rows()
    rows[0]["n_cells"] = "99"
    components["rows"] = rows
    assert cli.main(_argv(inputs, tmp_path / "out")) == 2


def test_component_exception_is_redacted(inputs, components, tmp_path, caplog):
    def boom(h5, ev1):
        raise ValueError(f"secret path {tmp_path}")

    sys.modules["replicell.cohort"].build_cohort = boom
    assert cli.main(_argv(inputs, tmp_path / "out")) == 1
    assert str(tmp_path) not in caplog.text


def test_no_bypass_option():
    with pytest.raises(SystemExit):
        cli.build_parser().parse_args(["prepare", "--skip-hash"])
