"""Opt-in end-to-end test of v0.5 multi-cohort synthesis (synthetic data only).

Runs only when ``REPLICELL_TEST_RSCRIPT`` points to an Rscript with edgeR and
sandwich. Real study fits, no fakes: ``init-many`` five synthetic cohorts, audit
through the public SDK, refusals, then ``run-many`` through the CLI.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
from pathlib import Path

import pytest

RSCRIPT_ENV = os.environ.get("REPLICELL_TEST_RSCRIPT")
pytestmark = pytest.mark.skipif(
    not RSCRIPT_ENV, reason="REPLICELL_TEST_RSCRIPT not set"
)

LABELS = [f"cohort-{c}" for c in "abcde"]
DONOR_ID = re.compile(rb"SYN[A-E]\d{3}")
OUTPUTS = {
    "summary.json",
    "estimates.csv",
    "leave-one-out.csv",
    "report.html",
    "forest.svg",
    "SHA256SUMS",
}


def _main(args: list[str], capsys: pytest.CaptureFixture[str]) -> tuple[int, str]:
    from replicell.cli import main

    try:
        code = main(args)
    except SystemExit as exc:
        code = exc.code if isinstance(exc.code, int) else 2
    return code, capsys.readouterr().out


def _files(root: Path) -> set[Path]:
    return {p for p in root.rglob("*") if p.is_file()}


def test_many_end_to_end(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    from replicell import audit_many

    monkeypatch.chdir(tmp_path)
    proj = tmp_path / "demo"
    code, _ = _main(["init-many", str(proj)], capsys)
    assert code == 0
    manifest = proj / "multicohort.yaml"
    assert manifest.is_file()

    audit = audit_many(manifest)
    assert audit["blockers"] == []
    lock = audit["protocol_sha256"]
    assert re.fullmatch(r"[0-9a-f]{64}", lock)
    assert [r["label"] for r in audit["studies"]] == LABELS
    assert not DONOR_ID.search(json.dumps(audit, default=str).encode())

    rs = str(Path(str(RSCRIPT_ENV)))
    base = ["--confirm", "--rscript", rs]
    original = manifest.read_text(encoding="utf-8")

    # Stale lock: refused, nothing written.
    code, _ = _main(
        ["run-many", str(manifest), "--lock", "0" * 64, *base, "--output", "stale"],
        capsys,
    )
    assert code != 0
    assert not (tmp_path / "stale").exists()

    # Declaration unknown: audit blocks and run refuses with no output.
    manifest.write_text(
        original.replace("independence: reviewed", "independence: unknown"),
        encoding="utf-8",
    )
    blocked = audit_many(manifest)
    assert blocked["blockers"]
    code, _ = _main(
        [
            "run-many",
            str(manifest),
            "--lock",
            blocked["protocol_sha256"],
            *base,
            "--output",
            "blocked",
        ],
        capsys,
    )
    assert code != 0
    assert not (tmp_path / "blocked").exists()
    manifest.write_text(original, encoding="utf-8")
    assert audit_many(manifest)["protocol_sha256"] == lock

    before = _files(proj)
    out = tmp_path / "results-1"
    code, stdout = _main(
        ["run-many", str(manifest), "--lock", lock, *base, "--output", str(out)],
        capsys,
    )
    assert code == 0, stdout
    assert _files(proj) == before  # no histories / workspaces written
    assert not any(p.name == ".replicell" for p in proj.rglob("*"))

    # Outputs and checksums.
    assert {p.name for p in out.iterdir()} == OUTPUTS
    sums = (out / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    assert len(sums) == len(OUTPUTS) - 1
    for line in sums:
        digest, name = line.split("  ", 1)
        assert hashlib.sha256((out / name).read_bytes()).hexdigest() == digest
    for item in out.iterdir():
        data = item.read_bytes()
        assert not DONOR_ID.search(data), item.name
        assert str(tmp_path).encode() not in data, item.name
        assert str(proj).encode() not in data, item.name
    assert not DONOR_ID.search(stdout.encode())
    assert str(tmp_path) not in stdout

    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["protocol_sha256"] == lock
    studies = summary["studies"]
    assert [s["label"] for s in studies] == LABELS
    for s in studies:
        assert s["ci_low"] <= s["estimate"] <= s["ci_high"]
        assert s["se"] > 0
    pooled = summary["pooled"]
    assert pooled is not None
    mu = pooled["estimate"]
    assert pooled["ci_low"] <= mu <= pooled["ci_high"]
    assert pooled["pred_low"] is not None and pooled["pred_high"] is not None
    assert pooled["pred_low"] <= mu <= pooled["pred_high"]
    assert pooled["pred_low"] <= pooled["ci_low"]
    assert pooled["pred_high"] >= pooled["ci_high"]

    # Leave-one-out: one valid record per omitted cohort.
    loo = summary["leave_one_out"]
    assert sorted(r["omitted"] for r in loo) == sorted(LABELS)
    for r in loo:
        assert math.isfinite(r["estimate"])
        assert r["ci_low"] <= r["estimate"] <= r["ci_high"]
    with (out / "leave-one-out.csv").open(encoding="utf-8", newline="") as fh:
        loo_rows = list(csv.DictReader(fh))
    assert sorted(r["omitted"] for r in loo_rows) == sorted(LABELS)
    for r in loo_rows:
        float(r["estimate"])

    # estimates.csv: negative numbers stay numeric (no formula-guard quote).
    with (out / "estimates.csv").open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert [r["label"] for r in rows] == LABELS
    negatives = 0
    for r, s in zip(rows, studies, strict=True):
        for key in ("estimate", "se", "ci_low", "ci_high", "p_value"):
            assert not r[key].startswith("'"), key
            assert float(r[key]) == pytest.approx(s[key])
            negatives += float(r[key]) < 0
    assert negatives > 0

    # Existing output is never overwritten.
    code, _ = _main(
        ["run-many", str(manifest), "--lock", lock, *base, "--output", str(out)],
        capsys,
    )
    assert code != 0
