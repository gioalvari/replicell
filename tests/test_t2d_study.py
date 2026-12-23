"""Synthetic tests for replicell.t2d_study."""

from __future__ import annotations

import json
import stat
from pathlib import Path

import pytest

from replicell import t2d_study as ts

KEYS = {
    "id", "title", "short_title", "tissue", "cell_type", "endpoint", "question",
    "source", "source_url", "target", "target_url", "design", "contrast", "unit",
    "expected", "n_case", "n_control", "paired", "estimate", "ci_low", "ci_high",
    "p_value", "method", "interpretation", "limitations", "sensitivities", "loo",
    "protocol_sha256", "input_sha256", "detail_file",
}  # fmt: skip


def _payload() -> dict:
    sens = [
        {"analysis": a, "status": "ok", "n_nd": 17, "n_t2d": 17, "estimate": 1.0 + i,
         "ci_low": 0.5 + i, "ci_high": 1.5 + i}
        for i, a in enumerate(
            ["primary_check", "exact66", "bmi_ev1", "bmi_h5ad", "up_only", "down_only"]
        )
    ]  # fmt: skip
    sens.append(
        {"analysis": "common_centers", "status": "ok", "n_nd": 15, "n_t2d": 14,
         "estimate": 2.0, "ci_low": 1.0, "ci_high": 3.0}
    )  # fmt: skip
    return {
        "primary": {"estimate": 1.0, "ci_low": 0.5, "ci_high": 1.5, "p_value": 0.01},
        "cohort": {"nd": 17, "t2d": 17},
        "loo": {"n": 34, "min": 0.9, "max": 1.1, "positive": 34},
        "sensitivities": sens,
    }


def _hashes() -> dict[str, str]:
    return {"primary_result": "a" * 64}


def test_to_study_contract() -> None:
    rec = ts.to_study(_payload(), _hashes(), "b" * 64)
    assert set(rec) == KEYS
    assert rec["expected"] == "positive" and rec["paired"] is False
    assert (rec["n_case"], rec["n_control"]) == (17, 17)
    assert rec["input_sha256"] == "a" * 64 and rec["protocol_sha256"] == "b" * 64
    assert rec["loo"] == {"n": 34, "min": 0.9, "max": 1.1}
    labels = [s["label"] for s in rec["sensitivities"]]
    assert labels == list(ts.SENS_LABELS.values())
    cc = rec["sensitivities"][-1]
    assert (cc["n_case"], cc["n_control"], cc["estimate"]) == (14, 15, 2.0)
    assert set(cc) == {"label", "estimate", "ci_low", "ci_high", "n_case", "n_control"}
    for k, v in rec.items():
        if k not in ("expected", "paired") and not isinstance(v, (list, dict)):
            assert isinstance(v, (str, int, float))


@pytest.mark.parametrize(
    "mutate",
    [
        lambda p: p["loo"].update(n=33),
        lambda p: p["primary"].update(estimate=float("nan")),
        lambda p: p["primary"].update(estimate=9.0),
        lambda p: p["sensitivities"].pop(1),
        lambda p: p["sensitivities"][2].update(status="failed"),
    ],
)
def test_to_study_rejects(mutate: object) -> None:
    p = _payload()
    mutate(p)  # type: ignore[operator]
    with pytest.raises(ts.StudyError):
        ts.to_study(p, _hashes(), "b" * 64)


def test_validate_rejects_bad_text(monkeypatch: pytest.MonkeyPatch) -> None:
    rec = ts.to_study(_payload(), _hashes(), "b" * 64)
    for k, v in (("title", "x" * 300), ("source_url", "http://doi.org/x")):
        with pytest.raises(ts.StudyError):
            ts.validate({**rec, k: v})
    with pytest.raises(ts.StudyError):
        ts.validate({**rec, "limitations": ["a", "b"]})


def _fake_data(tmp: Path, protocol_digest: str) -> Path:
    data = tmp / "data"
    (data / "primary-v1").mkdir(parents=True)
    (data / "prepare-v1").mkdir()
    (data / "primary-v1/manifest.json").write_text(
        json.dumps({"input_sha256": {"protocol": protocol_digest}})
    )
    (data / "prepare-v1/donors.tsv").write_text("pseudonym\tage\nSYN-001\t50\n")
    return data


def test_verify_protocol(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    proto = tmp_path / "p.md"
    proto.write_text("synthetic protocol\n")
    digest = ts.report.sha256(proto)
    data = _fake_data(tmp_path, digest)
    monkeypatch.setitem(ts.EXPECTED_SHA256, "protocol", digest)
    assert ts.verify_protocol(proto, data) == digest
    monkeypatch.setitem(ts.EXPECTED_SHA256, "protocol", "0" * 64)
    with pytest.raises(ts.StudyError, match="cli.py"):
        ts.verify_protocol(proto, data)
    monkeypatch.setitem(ts.EXPECTED_SHA256, "protocol", digest)
    (data / "primary-v1/manifest.json").write_text('{"input_sha256": {}}')
    with pytest.raises(ts.StudyError, match="manifest"):
        ts.verify_protocol(proto, data)


def test_main_writes_private_once(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    proto = tmp_path / "p.md"
    proto.write_text("synthetic protocol\n")
    digest = ts.report.sha256(proto)
    data = _fake_data(tmp_path, digest)
    monkeypatch.setitem(ts.EXPECTED_SHA256, "protocol", digest)
    monkeypatch.setattr(ts.report, "build", lambda d, m: (_payload(), _hashes()))
    out = tmp_path / "t2d.json"
    argv = ["--data", str(data), "--mapping", str(proto), "--protocol", str(proto),
            "--output", str(out)]  # fmt: skip
    assert ts.main(argv) == 0
    assert stat.S_IMODE(out.stat().st_mode) == 0o600
    rec = json.loads(out.read_text())
    assert set(rec) == KEYS and rec["protocol_sha256"] == digest
    with pytest.raises(SystemExit) as exc:
        ts.main(argv)
    assert exc.value.code == 2


def test_build_blocks_identifier(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    proto = tmp_path / "p.md"
    proto.write_text("synthetic protocol\n")
    digest = ts.report.sha256(proto)
    data = _fake_data(tmp_path, digest)
    monkeypatch.setitem(ts.EXPECTED_SHA256, "protocol", digest)
    monkeypatch.setitem(ts.TEXT, "tissue", "Islets SYN-001")
    monkeypatch.setattr(ts.report, "build", lambda d, m: (_payload(), _hashes()))
    with pytest.raises(ts.StudyError, match="identifier"):
        ts.build(data, proto, proto)
