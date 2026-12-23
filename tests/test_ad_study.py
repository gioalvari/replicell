"""Synthetic tests for replicell.ad_study (no R, no real data)."""

from __future__ import annotations

import json
import stat
import sys
from pathlib import Path

import pytest

from replicell import ad_study as ad
from replicell.report import sha256

ROWS = [
    "primary\t59\t21\t0.4\t0.1\t73\t0.001\t0.2\t0.6\t80\t0.3\t0.5",
    "exact33\t59\t21\t0.38\t0.1\t73\t0.002\t0.18\t0.58\tNA\tNA\tNA",
    "no_pmi\t59\t21\t0.41\t0.1\t76\t0.001\t0.21\t0.61\tNA\tNA\tNA",
    "unadjusted\t59\t21\t0.5\t0.12\t78\t0.0001\t0.26\t0.74\tNA\tNA\tNA",
    "high_only\t30\t21\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA",
]


def _fit_text(rows: list[str] | None = None) -> str:
    return "\n".join(["\t".join(ad.COLUMNS), *(rows or ROWS)]) + "\n"


def _setup(tmp: Path, monkeypatch: pytest.MonkeyPatch, fit: str, code: int = 0):
    protocol = tmp / "ad.md"
    protocol.write_text("frozen protocol")
    prepared = tmp / "prepared"
    prepared.mkdir()
    for n in ad.PREPARED:
        (prepared / n).write_text(f"synthetic {n}\n")
    monkeypatch.setattr(ad, "PROTOCOL_SHA256", sha256(protocol))
    monkeypatch.setattr(ad, "H5AD_SHA256", "c" * 64)
    monkeypatch.setattr(ad, "SOURCE_SHA256", "d" * 64)
    (prepared / "manifest.json").write_text(
        json.dumps(
            {
                "input_sha256": {
                    "h5ad": "c" * 64,
                    "source": "d" * 64,
                    "protocol": sha256(protocol),
                },
                "output_sha256": {n: sha256(prepared / n) for n in ad.PREPARED},
            }
        )
    )
    payload = tmp / "fit_payload.tsv"
    payload.write_text(fit)
    rscript = tmp / "Rscript"
    rscript.write_text(
        f"#!{sys.executable}\n"
        "import shutil, sys\n"
        "assert sys.argv[1:3] == ['--vanilla', 'stats/ad_fit.R'], sys.argv\n"
        f"shutil.copy({str(payload)!r}, sys.argv[4])\n"
        f"sys.exit({code})\n"
    )
    rscript.chmod(0o700)
    return prepared, protocol, rscript


def test_run(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    prepared, protocol, rscript = _setup(tmp_path, monkeypatch, _fit_text())
    out = tmp_path / "case"
    manifest = ad.run(prepared, protocol, rscript, out)
    assert stat.S_IMODE(out.stat().st_mode) == 0o700
    for n in ("fit.tsv", "study.json", "manifest.json"):
        assert stat.S_IMODE((out / n).stat().st_mode) == 0o600
    study = json.loads((out / "study.json").read_text())
    assert study["id"] == "ad" and study["paired"] is False
    assert study["input_sha256"] == "c" * 64 and study["detail_file"] is None
    assert study["loo"] == {"n": 80, "min": 0.3, "max": 0.5}
    assert [s["label"] for s in study["sensitivities"]] == [
        ad.LABELS[n] for n in ("exact33", "no_pmi", "unadjusted")
    ]
    assert "supports" in study["interpretation"]
    assert any("Unestimable" in x for x in study["limitations"])
    assert manifest["outputs"]["study.json"] == sha256(out / "study.json")
    assert str(tmp_path) not in (out / "manifest.json").read_text()
    with pytest.raises(ad.AdStudyError, match="exists"):
        ad.run(prepared, protocol, rscript, out)


def _bad(row: int, col: int, value: str) -> str:
    rows = [r.split("\t") for r in ROWS]
    rows[row][col] = value
    return _fit_text(["\t".join(r) for r in rows])


@pytest.mark.parametrize(
    ("fit", "msg"),
    [
        (_fit_text(ROWS[:4]), "analyses"),
        ("x\n", "columns"),
        (_bad(0, 9, "NA"), "loo fields required"),
        (_bad(0, 9, "79"), "loo_n"),
        (_bad(0, 10, "0.9"), "loo range"),
        (_bad(1, 9, "80"), "must be NA"),
        (_bad(0, 1, "58"), "primary sample"),
        (_bad(0, 5, "70"), "primary df"),
        (_bad(0, 3, "NA"), "partially"),
        (_bad(0, 3, "0.9"), "CI"),
        (_bad(0, 6, "1.2"), "p_value"),
        (_bad(0, 4, "0"), "se/df"),
        (_bad(0, 4, "inf"), "non-finite"),
        (_bad(0, 4, "x"), "non-numeric"),
        (_bad(1, 1, "1"), "n_case"),
        (_bad(2, 2, "20"), "no_pmi"),
        (_bad(4, 1, "59"), "high_only"),
        (
            _bad(0, 3, "NA").replace("\t0.1\t73\t0.001\t0.2\t0.6", "\tNA" * 5, 1),
            "primary fit",
        ),
        (_fit_text([ROWS[0] + "\textra", *ROWS[1:]]), "column count"),
    ],
)
def test_bad_fit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fit: str, msg: str
) -> None:
    prepared, protocol, rscript = _setup(tmp_path, monkeypatch, fit)
    out = tmp_path / "case"
    with pytest.raises(ad.AdStudyError, match=msg):
        ad.run(prepared, protocol, rscript, out)
    assert not out.exists()


def test_r_failure_cleans_up(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    prepared, protocol, rscript = _setup(tmp_path, monkeypatch, _fit_text(), code=3)
    with pytest.raises(ad.AdStudyError, match="exit code 3"):
        ad.run(prepared, protocol, rscript, tmp_path / "case")
    assert not (tmp_path / "case").exists()


@pytest.mark.parametrize("target", ["protocol", "manifest", "counts"])
def test_hash_mismatch(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, target: str
) -> None:
    prepared, protocol, rscript = _setup(tmp_path, monkeypatch, _fit_text())
    if target == "protocol":
        protocol.write_text("edited")
    elif target == "manifest":
        monkeypatch.setattr(ad, "H5AD_SHA256", "e" * 64)
    else:
        (prepared / "counts.tsv").write_text("edited\n")
    with pytest.raises(ad.AdStudyError, match="hash|differs"):
        ad.run(prepared, protocol, rscript, tmp_path / "case")
    assert not (tmp_path / "case").exists()


@pytest.mark.parametrize(
    ("low", "high", "word"),
    [("-0.6", "-0.2", "opposes"), ("-0.1", "0.6", "inconclusive")],
)
def test_interpretation(low: str, high: str, word: str, tmp_path: Path) -> None:
    rows = [r.split("\t") for r in ROWS]
    rows[0][3] = str((float(low) + float(high)) / 2)
    rows[0][7], rows[0][8] = low, high
    path = tmp_path / "fit.tsv"
    path.write_text(_fit_text(["\t".join(r) for r in rows]))
    assert word in ad.build_study(ad.read_fit(path))["interpretation"]


def test_main(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    prepared, protocol, rscript = _setup(tmp_path, monkeypatch, _fit_text())
    args = [
        "--prepared",
        str(prepared),
        "--protocol",
        str(protocol),
        "--rscript",
        str(rscript),
        "--output",
        str(tmp_path / "o"),
    ]
    assert ad.main(args) == 0
