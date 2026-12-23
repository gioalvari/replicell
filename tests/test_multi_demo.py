"""Tests for the synthetic five-cohort demo project."""

from __future__ import annotations

import stat
from pathlib import Path

import pytest
import yaml

from replicell.multi_demo import LABELS, init_many
from replicell.sdk import Study


def _files(root: Path) -> dict[str, bytes]:
    return {
        str(p.relative_to(root)): p.read_bytes()
        for p in sorted(root.rglob("*"))
        if p.is_file()
    }


def test_manifest_and_modes(tmp_path: Path) -> None:
    manifest = init_many(tmp_path / "proj")
    data = yaml.safe_load(manifest.read_text())
    assert set(data) == {
        "version",
        "title",
        "contrast",
        "independence",
        "comparability",
        "studies",
    }
    assert data["version"] == 1 and "ynthetic" in data["title"]
    assert data["independence"] == data["comparability"] == "reviewed"
    assert [s["label"] for s in data["studies"]] == list(LABELS)
    assert all(set(s) == {"label", "config"} for s in data["studies"])
    root = manifest.parent
    for p in [root, *root.rglob("*")]:
        mode = stat.S_IMODE(p.stat().st_mode)
        assert mode == (0o700 if p.is_dir() else 0o600)
    assert ".replicell/" in (root / ".gitignore").read_text()


def test_deterministic(tmp_path: Path) -> None:
    a = init_many(tmp_path / "a").parent
    b = init_many(tmp_path / "b").parent
    assert _files(a) == _files(b)


def test_no_overwrite(tmp_path: Path) -> None:
    init_many(tmp_path / "p")
    with pytest.raises(ValueError):
        init_many(tmp_path / "p")


def test_cohorts_valid_and_disjoint(tmp_path: Path) -> None:
    manifest = init_many(tmp_path / "p")
    seen: set[str] = set()
    sigs = set()
    for s in yaml.safe_load(manifest.read_text())["studies"]:
        cfg = manifest.parent / s["config"]
        audit = Study.from_yaml(cfg).audit()
        assert audit
        rows = (cfg.parent / "donors.tsv").read_text().splitlines()
        assert rows[0] == "donor\tgroup\tage"
        ids = {r.split("\t")[0] for r in rows[1:]}
        groups = [r.split("\t")[1] for r in rows[1:]]
        assert 10 <= groups.count("case") <= 16
        assert 10 <= groups.count("control") <= 16
        assert not ids & seen
        seen |= ids
        sigs.add((cfg.parent / "signature.tsv").read_text())
    assert len(sigs) == 1
