"""Synthetic tests for replicell.studies."""

from __future__ import annotations

import copy
import csv
import json
import stat
from pathlib import Path

import pytest

from replicell import studies as st


def _study(sid: str = "t2d-beta", paired: bool = False) -> dict:
    n = (12, 12) if paired else (17, 17)
    return {
        "id": sid,
        "title": '=HYPERLINK("x") </script><b>&',
        "short_title": "-short",
        "tissue": "Pancreatic islet",
        "cell_type": "Beta cell",
        "endpoint": "Signature score",
        "question": "Does it replicate?",
        "source": "Source et al.",
        "source_url": "https://doi.org/10.1/x",
        "target": "Target et al.",
        "target_url": "https://example.org/data?id=1",
        "design": "paired" if paired else "case-control",
        "contrast": "case - control",
        "unit": "log2",
        "expected": "positive",
        "n_case": n[0],
        "n_control": n[1],
        "paired": paired,
        "estimate": 1.2,
        "ci_low": 0.8,
        "ci_high": 1.6,
        "p_value": 1e-6,
        "method": "edgeR",
        "interpretation": "Supported",
        "limitations": ["Partial proxy"],
        "sensitivities": [
            {
                "label": "BMI",
                "estimate": 1.0,
                "ci_low": 0.5,
                "ci_high": 1.5,
                "n_case": n[0],
                "n_control": n[1],
            }
        ],
        "loo": {"n": n[0] if paired else n[0] + n[1], "min": 1.0, "max": 1.4},
        "protocol_sha256": "a" * 64,
        "input_sha256": "b" * 64,
        "detail_file": "t2d-detail.html" if not paired else None,
    }


def _write(tmp: Path, studies: list[dict]) -> list[Path]:
    paths = []
    for i, s in enumerate(studies):
        p = tmp / f"study{i}.json"
        p.write_text(json.dumps(s))
        paths.append(p)
    return paths


def _web(tmp: Path) -> Path:
    web = tmp / "web"
    web.mkdir()
    (web / "index.html").write_text(
        "<style>{{STYLES}}</style><script>{{APP}}</script>"
        "<script type='application/json' id='d'>{{DATA}}</script>"
    )
    (web / "styles.css").write_text("body{}")
    (web / "app.js").write_text("const x = 1;")
    return web


def test_run(tmp_path: Path) -> None:
    paths = _write(tmp_path, [_study(), _study("paired-one", paired=True)])
    out = tmp_path / "out"
    m = st.run(paths, _web(tmp_path), out, date="2026-12-22")
    assert stat.S_IMODE(out.stat().st_mode) == 0o700
    for name in ("Replicell.html", "estimates.csv", "manifest.json"):
        assert stat.S_IMODE((out / name).stat().st_mode) == 0o600
    assert set(m["studies"]) == {"t2d-beta", "paired-one"}
    html = (out / "Replicell.html").read_text()
    blob = html.split("id='d'>")[1].split("</script>")[0]
    assert not set("<>&") & set(blob)
    payload = json.loads(blob)
    assert payload["date"] == "2026-12-22" and len(payload["studies"]) == 2
    everything = html + (out / "manifest.json").read_text()
    assert str(tmp_path) not in everything and "study0.json" not in everything
    rows = list(csv.DictReader((out / "estimates.csv").open()))
    assert rows[0]["short_title"] == "'-short"
    assert rows[1]["paired"] == "TRUE" and rows[1]["estimate"] == "1.2"
    with pytest.raises(st.StudyError):
        st.run(paths, tmp_path / "web", out)


def test_cell_formula_injection() -> None:
    assert st._cell("=1+1") == "'=1+1"
    assert st._cell("@x") == "'@x"
    assert st._cell("ok") == "ok"
    assert st._cell(-1.5) == "-1.5"
    assert st._cell(False) == "FALSE"


def _set(path: str, value: object) -> dict:
    s = _study()
    target = s
    parts = path.split(".")
    for k in parts[:-1]:
        target = target[int(k)] if isinstance(target, list) else target[k]
    if value is KeyError:
        del target[parts[-1]]
    else:
        target[parts[-1]] = value
    return s


@pytest.mark.parametrize(
    ("path", "value"),
    [
        ("id", "Bad_ID"),
        ("title", ""),
        ("title", "a\x00b"),
        ("unit", 3),
        ("source_url", "http://x.org"),
        ("target_url", "javascript:alert(1)"),
        ("expected", "up"),
        ("n_case", 1),
        ("n_case", 17.0),
        ("paired", "yes"),
        ("estimate", float("nan")),
        ("estimate", True),
        ("ci_low", 1.3),
        ("p_value", 1.5),
        ("limitations", []),
        ("limitations", [""]),
        ("sensitivities.0.ci_high", 0.9),
        ("sensitivities.0.extra", 1),
        ("loo.n", 17),
        ("loo.min", 2.0),
        ("protocol_sha256", "A" * 64),
        ("detail_file", "../x.html"),
        ("detail_file", "x.html?q=1"),
        ("detail_file", "x.htm"),
        ("detail_file", ".hidden.html"),
        ("extra", "x"),
        ("method", KeyError),
    ],
)
def test_bad_study(path: str, value: object) -> None:
    with pytest.raises(st.StudyError):
        st.validate_study(_set(path, value))


def test_paired_requires_equal_n() -> None:
    s = _study("p", paired=True)
    s["n_control"] = 13
    with pytest.raises(st.StudyError, match="equal"):
        st.validate_study(s)


def test_not_object() -> None:
    with pytest.raises(st.StudyError):
        st.validate_study([_study()])


def test_load_errors(tmp_path: Path) -> None:
    with pytest.raises(st.StudyError, match="duplicate"):
        st.load_studies(_write(tmp_path, [_study(), copy.deepcopy(_study())]))
    with pytest.raises(st.StudyError, match="two"):
        st.load_studies(_write(tmp_path, [_study()]))
    bad = tmp_path / "bad.json"
    bad.write_text("{")
    with pytest.raises(st.StudyError, match="invalid JSON"):
        st.load_studies([bad, bad])
    nan = tmp_path / "nan.json"
    nan.write_text(json.dumps(_study()).replace("1.2,", "NaN,", 1))
    with pytest.raises(st.StudyError, match="non-finite"):
        st.load_studies([nan, nan])


def test_output_inside_repo_refused(tmp_path: Path) -> None:
    paths = _write(tmp_path, [_study(), _study("b")])
    repo_out = Path(st.__file__).resolve().parents[2] / "never-created-studies-out"
    with pytest.raises(st.StudyError, match="outside"):
        st.run(paths, _web(tmp_path), repo_out)
    assert not repo_out.exists()


def test_main(tmp_path: Path) -> None:
    paths = _write(tmp_path, [_study(), _study("b", paired=True)])
    args = [a for p in paths for a in ("--study", str(p))]
    args += ["--web", str(_web(tmp_path)), "--output", str(tmp_path / "o")]
    assert st.main(args) == 0
