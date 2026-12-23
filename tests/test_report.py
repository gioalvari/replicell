"""Synthetic tests for replicell.report."""

from __future__ import annotations

import json
import stat
from pathlib import Path

import pytest

from replicell import report as rp

N_TESTED = 30


def _tsv(path: Path, header: list[str], rows: list[list[object]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(header)] + ["\t".join(str(v) for v in r) for r in rows]
    path.write_text("\n".join(lines) + "\n")
    return path


def _make(tmp: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[Path, Path, Path]:
    monkeypatch.setattr(rp, "N_TESTED", N_TESTED)
    data = tmp / "data"
    ensg = [f"ENSG{i:011d}" for i in range(1, 80)]
    five_ensg = dict(zip(rp.FIVE, ensg[:5], strict=True))
    syms = list(rp.FIVE) + [f"G{i}" for i in range(5, 79)]
    mapping = _tsv(
        tmp / "mapping.tsv",
        ["source_symbol", "direction", "stable_ensg", "include_primary"],
        [
            [s, "up" if i < 58 else "down", e, 0 if i == 78 else 1]
            for i, (s, e) in enumerate(zip(syms, ensg, strict=True))
        ],
    )
    sec_rows = []
    for i in range(78):
        lfc = (-0.3 if i < 5 else 0.5) * (1 if i < 58 else -1)
        sec_rows.append([ensg[i], "up" if i < 58 else "down", "TRUE", lfc, 0.01, 0.02])
    sec = _tsv(
        data / "robustness-v1/secondary.tsv",
        ["stable_ensg", "direction", "testable", "log2fc", "p_value", "fdr"],
        sec_rows,
    )
    result = {
        "estimate": 1.0,
        "se": 0.2,
        "ci_low": 0.6,
        "ci_high": 1.4,
        "p_value": 1e-6,
        "df": 29.0,
        "n_genes_mapped": 78,
        "n_genes_source": 79,
        "partial_proxy": True,
        "conclusion": "supported",
    }
    res = data / "primary-v1/result.json"
    res.parent.mkdir(parents=True)
    res.write_text(json.dumps(result))
    sens_h = [
        "analysis",
        "status",
        "n_nd",
        "n_t2d",
        "estimate",
        "se",
        "df",
        "p_value",
        "ci_low",
        "ci_high",
        "conclusion",
    ]
    sens_rows = [
        [a, "ok", 17, 17, 1.0, 0.2, 29, 1e-6, 0.6, 1.4, "supported"] for a in rp.SENS
    ]
    sens_rows += [
        [
            "loo",
            "ok",
            16 + (i % 2),
            17 - (i % 2),
            0.9 + i / 100,
            0.2,
            28,
            1e-5,
            0.5,
            1.3,
            "",
        ]
        for i in range(34)
    ]
    sens = _tsv(data / "robustness-v1/sensitivities.tsv", sens_h, sens_rows)
    _tsv(data / "prepare-v1/donors.tsv", ["pseudonym"], [["donor-xyz"]])
    _tsv(
        data / "bandesh-ev7-v1/ev7.tsv",
        ["stable_ensg", "gene", "log2fc", "p_value", "fdr", "selected"],
        [
            [
                "E",
                f"R{i}",
                1.0 if i < 3 else 0.1,
                0.001,
                0.01,
                "TRUE" if i < 3 else "FALSE",
            ]
            for i in range(N_TESTED)
        ],
    )
    fig = data / "bandesh-fig2a-v1"
    for v in rp.VERSIONS:
        _tsv(
            fig / f"fit-{v}/refit.tsv",
            ["gene", "log2fc", "p_value", "fdr", "selected"],
            [
                [
                    f"R{i}",
                    (-1.0 if i == 0 else 1.0) if i < 4 else 0.1,
                    0.001,
                    0.01,
                    "TRUE" if i < 4 else "FALSE",
                ]
                for i in range(N_TESTED)
            ],
        )
    five_h = [
        "gene",
        "stable_ensg",
        "source_log2fc",
        "replicell_log2fc",
        "replicell_fdr",
        "refit_log2fc",
        "refit_fdr",
    ]
    _tsv(
        fig / "check-3.34.1/five_genes.tsv",
        five_h,
        [[g, five_ensg[g], 0.8, -0.3, 0.02, -0.3, "NA"] for g in rp.FIVE],
    )
    (fig / "final").mkdir()
    (fig / "final/Figure-2A.png").write_bytes(rp.PNG_SIG + b"x")
    rels = ["final/Figure-2A.png", "check-3.34.1/five_genes.tsv"] + [
        f"fit-{v}/refit.tsv" for v in rp.VERSIONS
    ]
    (fig / "final/SHA256SUMS").write_text(
        "".join(f"{rp.sha256(fig / r)}  ../x/bandesh-fig2a-v1/{r}\n" for r in rels)
    )
    _tsv(
        data / "decomposition-v1/bridge.tsv",
        [
            "stage",
            "gene",
            "log2fc",
            "p_value",
            "fdr_full",
            "fdr_78",
            "n_tested",
            "change",
        ],
        [
            [s, g, -0.3, 0.01, 0.07, "NA" if s == "a" else 0.02, 100, "FDR<0.05 & x"]
            for s in ("a", "b")
            for g in rp.FIVE
        ],
    )
    ev7 = data / "bandesh-ev7-v1/ev7.tsv"
    (ev7.parent / "manifest.json").write_text(
        json.dumps({"outputs": {"ev7.tsv": rp.sha256(ev7)}})
    )
    mh = rp.sha256(mapping)
    (data / "prepare-v1/manifest.json").write_text(
        json.dumps(
            {
                "input_sha256": {"mapping": mh},
                "cells_included": 63350,
                "cells_excluded": 35679,
                "n_donors": 34,
            }
        )
    )
    pman = data / "primary-v1/manifest.json"
    pman.write_text(
        json.dumps({"input_sha256": {"mapping": mh}, "result_sha256": rp.sha256(res)})
    )
    (data / "robustness-v1/manifest.json").write_text(
        json.dumps(
            {
                "input_sha256": {"mapping": mh},
                "primary_sha256": {
                    "manifest.json": rp.sha256(pman),
                    "result.json": rp.sha256(res),
                },
                "output_sha256": {
                    "secondary.tsv": rp.sha256(sec),
                    "sensitivities.tsv": rp.sha256(sens),
                },
            }
        )
    )
    _seal(data)
    web = tmp / "web"
    web.mkdir()
    (web / "index.html").write_text(
        "<style>{{STYLES}}</style><script>{{APP}}</script>"
        "<script type='application/json' id='d'>{{DATA}}</script>"
    )
    (web / "styles.css").write_text("body{content:'{{DATA}}'}")
    (web / "app.js").write_text("const a = 1 < 2 && 3 > 1;")
    return data, mapping, web


def _seal(data: Path) -> None:
    """Record bridge.tsv and donors.tsv hashes as the real pipeline does."""
    dec = data / "decomposition-v1"
    (dec / "SHA256SUMS").write_text(
        f"{rp.sha256(dec / 'bridge.tsv')}  bridge.tsv\n0000  other.tsv\n"
    )
    man = data / "prepare-v1/manifest.json"
    m = json.loads(man.read_text())
    m["output_sha256"] = {"donors.tsv": rp.sha256(data / "prepare-v1/donors.tsv")}
    man.write_text(json.dumps(m))


def test_run(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    data, mapping, web = _make(tmp_path, monkeypatch)
    out = tmp_path / "report"
    manifest = rp.run(data, mapping, web, out)
    assert stat.S_IMODE(out.stat().st_mode) == 0o700
    for name in ("Replicell.html", "manifest.json"):
        assert stat.S_IMODE((out / name).stat().st_mode) == 0o600
    html = (out / "Replicell.html").read_text()
    assert "body{content:'{{DATA}}'}" in html  # single pass, no re-substitution
    blob = html.split("id='d'>")[1].split("</script>")[0]
    assert not set("<>&") & set(blob)
    payload = json.loads(blob)
    assert set(payload) == {
        "primary",
        "sensitivities",
        "loo",
        "genes",
        "five",
        "bridge",
        "versions",
        "figure",
        "cohort",
        "provenance",
    }
    assert payload["loo"] == {"n": 34, "min": 0.9, "max": 1.23, "positive": 34}
    assert len(payload["sensitivities"]) == 7
    assert payload["genes"][0]["gene"] == "FTSJ3"
    assert payload["genes"][0]["concordant"] is False
    assert payload["genes"][10]["concordant"] is True
    assert payload["five"][0]["refit_fdr"] is None
    assert payload["bridge"][0]["fdr_78"] is None and len(payload["bridge"]) == 10
    assert payload["versions"][0] == {
        "version": "3.34.1",
        "tested": N_TESTED,
        "fdr_pass": N_TESTED,
        "selected": 4,
        "up": 3,
        "down": 1,
        "overlap": 2,
    }
    assert payload["figure"].startswith("data:image/png;base64,")
    assert manifest["outputs"]["Replicell.html"] == rp.sha256(out / "Replicell.html")
    with pytest.raises(rp.ReportError):
        rp.run(data, mapping, web, out)


def _corrupt(data: Path, rel: str, old: str, new: str) -> None:
    p = data / rel
    p.write_text(p.read_text().replace(old, new, 1))
    if rel.endswith(("bridge.tsv", "donors.tsv")):
        _seal(data)


@pytest.mark.parametrize(
    ("rel", "old", "new", "msg"),
    [
        ("robustness-v1/secondary.tsv", "TRUE", "FALSE", "hash"),
        ("bandesh-fig2a-v1/final/SHA256SUMS", "0", "1", "SHA256SUMS"),
        ("decomposition-v1/bridge.tsv", "\tNA\t", "\tnan\t", "non-finite"),
        ("decomposition-v1/bridge.tsv", "b\tFTSJ3", "a\tFTSJ3", "stage"),
        ("decomposition-v1/bridge.tsv", "100", "1.5", "non-integer"),
        ("bandesh-fig2a-v1/check-3.34.1/five_genes.tsv", "FTSJ3", "X", "five"),
        ("prepare-v1/donors.tsv", "pseudonym", "id", "missing columns"),
    ],
)
def test_validation_errors(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    rel: str,
    old: str,
    new: str,
    msg: str,
) -> None:
    data, mapping, web = _make(tmp_path, monkeypatch)
    _corrupt(data, rel, old, new)
    with pytest.raises(rp.ReportError, match=msg):
        rp.build(data, mapping)


def test_donor_identifier_blocked(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    data, mapping, _ = _make(tmp_path, monkeypatch)
    (data / "prepare-v1/donors.tsv").write_text("pseudonym\nsupported\n")
    _seal(data)
    with pytest.raises(rp.ReportError, match="donor identifier"):
        rp.build(data, mapping)


def test_hash_mismatches(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    data, mapping, _ = _make(tmp_path, monkeypatch)
    _corrupt(data, "decomposition-v1/SHA256SUMS", "bridge.tsv", "bridge.tsvx")
    with pytest.raises(rp.ReportError, match="bridge.tsv hash"):
        rp.build(data, mapping)
    _seal(data)
    (data / "prepare-v1/donors.tsv").write_text("pseudonym\nother\n")
    with pytest.raises(rp.ReportError, match="donors.tsv hash"):
        rp.build(data, mapping)
    (data / "prepare-v1/donors.tsv").unlink()
    with pytest.raises(FileNotFoundError):
        rp.build(data, mapping)


def test_figure_base64_not_false_positive(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    data, mapping, _ = _make(tmp_path, monkeypatch)
    png = data / "bandesh-fig2a-v1/final/Figure-2A.png"
    png.write_bytes(rp.PNG_SIG + b"x" * 30)
    sums = data / "bandesh-fig2a-v1/final/SHA256SUMS"
    lines = sums.read_text().splitlines()
    lines[0] = f"{rp.sha256(png)}  ../x/bandesh-fig2a-v1/final/Figure-2A.png"
    sums.write_text("\n".join(lines) + "\n")
    (data / "prepare-v1/donors.tsv").write_text("pseudonym\neHh4eHh4\n")
    _seal(data)
    payload, _ = rp.build(data, mapping)
    assert "eHh4eHh4" in payload["figure"]


def test_render_and_json_safety() -> None:
    data = rp.safe_json({"x": "</script><!--&\u2028"})
    assert not set("<>&\u2028") & set(data)
    assert json.loads(data) == {"x": "</script><!--&\u2028"}
    with pytest.raises(rp.ReportError):
        rp.render("{{STYLES}}{{APP}}", "", "", "")
    with pytest.raises(rp.ReportError):
        rp.render("{{STYLES}}{{APP}}{{DATA}}", "", "</SCRIPT>", "")
    with pytest.raises(rp.ReportError):
        rp.render("{{STYLES}}{{APP}}{{DATA}}", "</style>", "", "")


def test_scalar_validators() -> None:
    with pytest.raises(rp.ReportError):
        rp._num("abc", "x")
    with pytest.raises(rp.ReportError):
        rp._num(True, "x")
    with pytest.raises(rp.ReportError):
        rp._str("a\nb", "x")
    with pytest.raises(rp.ReportError):
        rp._bool("yes", "x")
    assert rp._num("NA", "x", null=True) is None


def test_main(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    data, mapping, web = _make(tmp_path, monkeypatch)
    args = [
        "--data",
        str(data),
        "--mapping",
        str(mapping),
        "--web",
        str(web),
        "--output",
        str(tmp_path / "o"),
    ]
    assert rp.main(args) == 0
