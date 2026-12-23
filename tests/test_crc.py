"""Synthetic tests for replicell.crc (no real data)."""

from __future__ import annotations

import gzip
import itertools
import json
import stat
from pathlib import Path

import pytest

from replicell import crc

BASES = ("".join(p) for p in itertools.product("ACGT", repeat=16))


def _rows(patient: str, sfx: str, b: int, other: int, unknown: int = 0) -> list[str]:
    cls = crc.SUFFIX[sfx]
    out = []
    spec = (
        [("B cells", "CD19+CD20+ B")] * b
        + [("T cells", "CD8+ T cells")] * other
        + [("T cells", "Unknown")] * unknown
        + [("Epithelial cells", "CMS2")] * 3
    )
    for ctype, sub in spec:
        idx = f"{patient}-{sfx}_{next(BASES)}"
        out.append("\t".join([idx, patient, cls, f"{patient}-{sfx}", ctype, sub]))
    return out


def _write(path: Path, rows: list[str]) -> Path:
    with gzip.open(path, "wt", encoding="utf-8") as h:
        h.write("\t".join(crc.HEADER) + "\n" + "\n".join(rows) + "\n")
    return path


def _smc(tmp: Path) -> Path:
    rows = []
    for i, (bt, bn) in enumerate([(1, 5), (2, 6), (0, 4)], start=1):
        rows += _rows(f"SMC0{i}", "T", bt, 10, 1) + _rows(f"SMC0{i}", "N", bn, 10, 1)
    rows += _rows("SMC09", "T", 3, 10)  # unpaired tumour
    return _write(tmp / "smc.txt.gz", rows)


def _kul(tmp: Path) -> Path:
    rows = []
    for i, (bt, bb, bn) in enumerate([(1, 2, 6), (2, 1, 3)], start=1):
        p = f"KUL0{i}"
        rows += _rows(p, "T", bt, 9) + _rows(p, "B", bb, 9) + _rows(p, "N", bn, 9)
    return _write(tmp / "kul.txt.gz", rows)


def test_load_counts(tmp_path: Path) -> None:
    site = crc.load_site(_smc(tmp_path), "smc")
    t = site.counts[("SMC01", "Tumor")]
    assert (t.immune, t.immune_known, t.target) == (12, 11, 1)
    assert site.rows == 118  # noqa: PLR2004
    crc.check_shape(site, (site.rows, 4, 3))
    with pytest.raises(crc.CrcError):
        crc.check_shape(site, (site.rows, 4, 4))


@pytest.mark.parametrize(
    "bad",
    [
        "X_ACGT\tSMC01\tTumor\tSMC01-T\tT cells\tCD4+ T cells",
        "SMC01-T_AAAAAAAAAAAAAAAA\tSMC01\tNormal\tSMC01-T\tT cells\tx",
        "SMC01-T_AAAAAAAAAAAAAAAA\tSMC01\tTumor\tSMC01-T\tAliens\tx",
        "SMC01-B_AAAAAAAAAAAAAAAA\tSMC01\tBorder\tSMC01-B\tT cells\tx",
        "SMC01-T_AAAAAAAAAAAAAAAA\tSMC02\tTumor\tSMC01-T\tT cells\tx",
        "SMC01-T_AAAAAAAAAAAAAAAA\tSMC01\tTumor\tSMC01-T\tT cells",
    ],
)
def test_load_rejects(tmp_path: Path, bad: str) -> None:
    with pytest.raises(crc.CrcError):
        crc.load_site(_write(tmp_path / "x.gz", [bad]), "smc")


def test_duplicate_and_header(tmp_path: Path) -> None:
    row = "SMC01-T_AAAAAAAAAAAAAAAA\tSMC01\tTumor\tSMC01-T\tT cells\tx"
    with pytest.raises(crc.CrcError, match="duplicate"):
        crc.load_site(_write(tmp_path / "d.gz", [row, row]), "smc")
    p = tmp_path / "h.gz"
    with gzip.open(p, "wt") as h:
        h.write("a\tb\n")
    with pytest.raises(crc.CrcError, match="header"):
        crc.load_site(p, "smc")


def test_pairs_and_variants(tmp_path: Path) -> None:
    smc = crc.load_site(_smc(tmp_path), "smc")
    kul = crc.load_site(_kul(tmp_path), "kul")
    pr = crc.pairs([smc, kul])
    assert len(pr) == 5  # noqa: PLR2004
    assert pr[0] == pytest.approx((100 / 12, 500 / 16))
    cb = crc.pairs([kul], core_border=True)
    assert cb[0][0] == pytest.approx(100 * 3 / 21)
    nu = crc.pairs([smc], pick=lambda t: (t.target, t.immune_known))
    assert nu[0][0] == pytest.approx(100 / 11)
    assert crc.pairs([smc], min_immune=13) == [pr[1]]
    s = crc.summarise(pr)
    assert s["n_negative"] == 5 and s["sign_test_p"] == pytest.approx(0.0625)  # noqa: PLR2004
    assert s["mean_tumor"] - s["mean_normal"] == pytest.approx(s["estimate"])


def test_interpretation() -> None:
    assert "supports" in crc.interpretation({"ci_low": -2, "ci_high": -1})
    assert "opposes" in crc.interpretation({"ci_low": 1, "ci_high": 2})
    assert "inconclusive" in crc.interpretation({"ci_low": -1, "ci_high": 2})


def test_combined_sha() -> None:
    import hashlib

    a, b = "a" * 64, "b" * 64
    assert (
        crc.combined_input_sha(a, b)
        == hashlib.sha256((a + "\n" + b).encode()).hexdigest()
    )


def test_run_end_to_end(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    smc, kul = _smc(tmp_path), _kul(tmp_path)
    proto = tmp_path / "protocol.md"
    proto.write_text("p")
    monkeypatch.setattr(
        crc,
        "EXPECTED_SHA256",
        {
            "protocol": crc.sha256_file(proto),
            "smc": crc.sha256_file(smc),
            "kul": crc.sha256_file(kul),
        },
    )
    monkeypatch.setattr(
        crc,
        "EXPECTED_SHAPE",
        {
            "smc": (crc.load_site(smc, "smc").rows, 4, 3),
            "kul": (crc.load_site(kul, "kul").rows, 2, 2),
        },
    )
    monkeypatch.setattr(crc, "EXPECTED_PAIRS", 5)
    monkeypatch.setattr(crc, "MIN_IMMUNE_SENS", 1)
    out = tmp_path / "results"
    assert (
        crc.main(
            [
                "--smc",
                str(smc),
                "--kul",
                str(kul),
                "--protocol",
                str(proto),
                "--output",
                str(out),
            ]
        )
        == 0
    )
    assert stat.S_IMODE(out.stat().st_mode) == 0o700
    names = sorted(p.name for p in out.iterdir())
    assert names == ["aggregate.tsv", "manifest.json", "study.json"]
    for p in out.iterdir():
        assert stat.S_IMODE(p.stat().st_mode) == 0o600
        assert "SMC0" not in p.read_text() and "KUL0" not in p.read_text()
    study = json.loads((out / "study.json").read_text())
    assert study["paired"] and study["n_case"] == 5 and len(study["sensitivities"]) == 5  # noqa: PLR2004
    man = json.loads((out / "manifest.json").read_text())
    assert man["combined_input_sha256"] == study["input_sha256"]
    with pytest.raises(SystemExit):
        crc.main(
            [
                "--smc",
                str(smc),
                "--kul",
                str(kul),
                "--protocol",
                str(proto),
                "--output",
                str(out),
            ]
        )


def test_run_rejects_sha_and_repo(tmp_path: Path) -> None:
    smc, kul = _smc(tmp_path), _kul(tmp_path)
    proto = tmp_path / "p.md"
    proto.write_text("x")
    with pytest.raises(crc.CrcError, match="SHA-256"):
        crc.run(smc, kul, proto, tmp_path / "o")
    repo_out = Path(crc.__file__).resolve().parents[2] / "should-not-exist-crc"
    with pytest.raises(crc.CrcError, match="outside"):
        crc.run(smc, kul, proto, repo_out)
