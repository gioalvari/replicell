"""Synthetic tests for replicell.ad_inputs (no real data)."""

from __future__ import annotations

import json
from pathlib import Path

import h5py
import numpy as np
import openpyxl
import pytest

from replicell import ad_inputs as ai


# --------------------------------------------------------------------- helpers
def _xlsx(path: Path, rows: list[tuple]) -> Path:
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Mic"
    ws.append(["no-pathology vs pathology differential expression"])
    ws.append([None, *ai.HEADER])
    for r in rows:
        ws.append(list(r))
    ws.append([None])
    ws.append(["AFTER", 0.1, 1, 1, 9.0, 9.0, 0.1, True, True])  # second block ignored
    wb.save(path)
    return path


def _row(sym: str, fc: float, z: float, ind: bool = True, mix: bool = True) -> tuple:
    return (sym, 0.01, 1.0, 2.0, fc, z, 0.01, ind, mix)


def _source_rows() -> list[tuple]:
    rows = [_row(f"U{i}", 1.0, 2.0) for i in range(3)]
    rows += [_row(f"D{i}", -1.0, -2.0) for i in range(2)]
    rows += [_row("TMEM2", -0.5, -1.5), _row("GPX1", 0.7, 2.1)]
    rows += [_row("X1", 0.4, 0.1, True, False)]  # independent only
    rows += [_row("X2", 0.4, 0.1, False, False)]
    return rows


@pytest.fixture
def small(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(ai, "EXPECTED_IND", 8)
    monkeypatch.setattr(ai, "EXPECTED_MIX", 7)
    monkeypatch.setattr(ai, "EXPECTED_MIX_DIR", {"up": 4, "down": 3})
    monkeypatch.setattr(ai, "EXPECTED_MAPPED", {"up": 3, "down": 3})
    monkeypatch.setattr(ai, "EXPECTED_EXACT", {"up": 3, "down": 2})
    monkeypatch.setattr(ai, "EXPECTED_NUCLEI_TOTAL", 40)
    monkeypatch.setattr(ai, "EXPECTED_NUCLEI", 30)
    monkeypatch.setattr(ai, "EXPECTED_GROUPS", {"high": 4, "low": 3})
    monkeypatch.setattr(ai, "EXPECTED_DF", 1)


VAR_NAMES = ["U0", "U1", "U2", "D0", "D1", "CEMIP2", "OTHER", "DUP", "DUP"]
VAR_IDS = [f"ENSG{i:011d}" for i in range(len(VAR_NAMES))]
VAR_IDS[5] = "ENSG00000135048"


def _cat(g: h5py.Group, name: str, values: list[str]) -> None:
    cats = sorted(set(values))
    sub = g.create_group(name)
    sub.attrs["encoding-type"] = "categorical"
    sub.create_dataset("categories", data=np.array(cats, dtype="S"))
    sub.create_dataset(
        "codes", data=np.array([cats.index(v) for v in values], dtype=np.int8)
    )


def _cells() -> list[dict[str, str]]:
    # 7 eligible donors (4 high, 3 low) x 4 v3 nuclei = 28 ... plus extras.
    donors = [
        ("H1", "High"),
        ("H2", "Intermediate"),
        ("H3", "High"),
        ("H4", "High"),
        ("L1", "Low"),
        ("L2", "Not AD"),
        ("L3", "Low"),
    ]
    ages = ["65 to 77 years old", "78 to 89 years old", "90+ years old"]
    pmis = ["3.2 to 5.9 hours", "5.9 to 8.7 hours"]
    cells = []
    for i, (d, a) in enumerate(donors):
        n_v3 = 5 if i < 2 else 4  # 2*5 + 5*4 = 30 eligible
        for k in range(n_v3 + 1):
            cells.append(
                {
                    "donor_id": d,
                    "ADNC": a,
                    "Age at death": ages[i % 3],
                    "sex": "female" if i in (0, 3, 4) else "male",
                    "PMI": pmis[i % 2],
                    "assay": "10x 3' v3" if k < n_v3 else "10x multiome",
                }
            )
    while len(cells) < 40:
        cells.append(
            {
                "donor_id": "R1",
                "ADNC": "Reference",
                "Age at death": ages[0],
                "sex": "male",
                "PMI": "Reference",
                "assay": "10x 3' v3",
            }
        )
    return cells


def _h5ad(
    path: Path,
    cells: list[dict[str, str]] | None = None,
    values: np.ndarray | None = None,
) -> Path:
    cells = cells if cells is not None else _cells()
    n, g = len(cells), len(VAR_IDS)
    rng = np.random.default_rng(0)
    dense = (
        values if values is not None else rng.integers(1, 5, size=(n, g)).astype("f4")
    )
    with h5py.File(path, "w") as f:
        obs = f.create_group("obs")
        obs.attrs["_index"] = "cell"
        obs.create_dataset(
            "cell", data=np.array([f"c{i}" for i in range(n)], dtype="S")
        )
        obs.create_dataset(
            "observation_joinid", data=np.array([f"j{i}" for i in range(n)], dtype="S")
        )
        for k in ("donor_id", "ADNC", "Age at death", "sex", "PMI", "assay"):
            _cat(obs, k, [c[k] for c in cells])
        raw = f.create_group("raw")
        x = raw.create_group("X")
        x.attrs["encoding-type"] = "csr_matrix"
        x.attrs["shape"] = np.array([n, g])
        r, c = np.nonzero(dense)
        x.create_dataset("data", data=dense[r, c])
        x.create_dataset("indices", data=c.astype(np.int64))
        x.create_dataset(
            "indptr", data=np.concatenate([[0], np.cumsum(np.bincount(r, minlength=n))])
        )
        var = raw.create_group("var")
        var.attrs["_index"] = "_index"
        var.create_dataset("_index", data=np.array(VAR_IDS, dtype="S"))
        _cat(var, "feature_name", VAR_NAMES)
    return path


def _patch_hashes(
    monkeypatch: pytest.MonkeyPatch, h5: Path, src: Path, prot: Path
) -> None:
    monkeypatch.setattr(ai, "H5AD_SHA256", ai.sha256(h5))
    monkeypatch.setattr(ai, "SOURCE_SHA256", ai.sha256(src))
    monkeypatch.setattr(ai, "PROTOCOL_SHA256", ai.sha256(prot))


@pytest.fixture
def inputs(
    tmp_path: Path, small: None, monkeypatch: pytest.MonkeyPatch
) -> tuple[Path, ...]:
    h5 = _h5ad(tmp_path / "x.h5ad")
    src = _xlsx(tmp_path / "s.xlsx", _source_rows())
    prot = tmp_path / "p.md"
    prot.write_text("protocol\n")
    _patch_hashes(monkeypatch, h5, src, prot)
    return h5, src, prot


# --------------------------------------------------------------------- source
def test_source_reads_combined_calls(tmp_path: Path, small: None) -> None:
    genes = ai.read_source(_xlsx(tmp_path / "s.xlsx", _source_rows()))
    assert [g.symbol for g in genes] == ["U0", "U1", "U2", "D0", "D1", "TMEM2", "GPX1"]
    assert [g.direction for g in genes] == ["up"] * 3 + ["down"] * 3 + ["up"]


@pytest.mark.parametrize(
    "mutate,msg",
    [
        (lambda r: r.__setitem__(0, _row("U0", 1.0, -2.0)), "disagree"),
        (lambda r: r.__setitem__(0, _row("U0", 1.0, 2.0, False, True)), "without"),
        (lambda r: r.__setitem__(1, _row("U0", 1.0, 2.0)), "duplicate"),
        (lambda r: r.__setitem__(0, _row("U0", 0.0, 2.0)), "invalid FC"),
        (lambda r: r.pop(-2), "independent"),
    ],
)
def test_source_invalid(tmp_path: Path, small: None, mutate, msg: str) -> None:
    rows = _source_rows()
    mutate(rows)
    with pytest.raises(ai.ProtocolError, match=msg):
        ai.read_source(_xlsx(tmp_path / "s.xlsx", rows))


def test_source_bad_header(tmp_path: Path, small: None) -> None:
    wb = openpyxl.Workbook()
    wb.active.title = "Mic"
    wb.active.append(["x"])
    wb.active.append([None, "wrong"])
    wb.save(tmp_path / "b.xlsx")
    with pytest.raises(ai.ProtocolError, match="header"):
        ai.read_source(tmp_path / "b.xlsx")


# --------------------------------------------------------------------- mapping
def test_mapping_exact_approved_absent(tmp_path: Path, small: None) -> None:
    genes = ai.read_source(_xlsx(tmp_path / "s.xlsx", _source_rows()))
    out = ai.map_signature(genes, VAR_IDS, VAR_NAMES)
    assert len(out) == 6
    assert out[5] == ("ENSG00000135048", "down", False)
    assert all(x for _, _, x in out[:5])


def test_mapping_ambiguous_and_absent(small: None) -> None:
    with pytest.raises(ai.ProtocolError, match="ambiguous"):
        ai.map_signature([ai.SourceGene("DUP", "up")], VAR_IDS, VAR_NAMES)
    with pytest.raises(ai.ProtocolError, match="unexpectedly present"):
        ai.map_signature([ai.SourceGene("GPX1", "up")], ["ENSG00000000001"], ["GPX1"])
    with pytest.raises(ai.ProtocolError, match="previous symbol"):
        ai.map_signature(
            [ai.SourceGene("TMEM2", "up")],
            VAR_IDS + ["ENSG00000000099"],
            VAR_NAMES + ["TMEM2"],
        )


# --------------------------------------------------------------------- end to end
def test_run_writes_contract(tmp_path: Path, inputs: tuple[Path, ...]) -> None:
    out = tmp_path / "out"
    m = ai.run(*inputs, out)
    assert oct(out.stat().st_mode & 0o777) == "0o700"
    files = sorted(p.name for p in out.iterdir())
    assert files == ["counts.tsv", "donors.tsv", "manifest.json", "signature.tsv"]
    assert all((out / f).stat().st_mode & 0o777 == 0o600 for f in files)
    counts = (out / "counts.tsv").read_text().splitlines()
    assert counts[0].split("\t") == ["stable_ensg"] + [f"D{i:03d}" for i in range(1, 8)]
    assert len(counts) == 1 + len(VAR_IDS)
    donors = [r.split("\t") for r in (out / "donors.tsv").read_text().splitlines()]
    assert donors[0] == list(ai.DONOR_HEADER)
    assert sum(int(r[5]) for r in donors[1:]) == 30
    assert {r[1] for r in donors[1:]} == {"High", "Intermediate", "Low", "Not AD"}
    sig = [r.split("\t") for r in (out / "signature.tsv").read_text().splitlines()]
    assert sig[0] == list(ai.SIGNATURE_HEADER) and len(sig) == 7
    assert {r[2] for r in sig[1:]} == {"TRUE", "FALSE"}
    # Aggregation: totals per donor equal sum over eligible nuclei.
    mat = np.array([[int(v) for v in r.split("\t")[1:]] for r in counts[1:]])
    with h5py.File(inputs[0]) as f:
        x = f["raw/X/data"][()]
    assert mat.sum() < x.sum()  # excluded multiome/reference nuclei
    man = json.loads((out / "manifest.json").read_text())
    assert set(man["input_sha256"]) == {"h5ad", "source", "protocol"}
    for f in ("counts.tsv", "donors.tsv", "signature.tsv"):
        assert man["output_sha256"][f] == ai.sha256(out / f)
    assert man["aggregate"]["design"]["df_resid"] == 1
    text = (out / "manifest.json").read_text() + "".join(
        (out / f).read_text() for f in files
    )
    assert not any(d in text.split() for d in ("H1", "L1", "R1"))
    assert m["aggregate"]["n_donors"] == 7


def test_counts_exact_sum(tmp_path: Path, inputs: tuple[Path, ...]) -> None:
    ai.run(*inputs, tmp_path / "o")
    rows = (tmp_path / "o" / "counts.tsv").read_text().splitlines()[1:]
    got = np.array([[int(v) for v in r.split("\t")[1:]] for r in rows])
    cells = _cells()
    rng = np.random.default_rng(0)
    dense = rng.integers(1, 5, size=(len(cells), len(VAR_IDS)))
    order = sorted({c["donor_id"] for c in cells if c["ADNC"] != "Reference"})
    for j, d in enumerate(order):
        m = [c["donor_id"] == d and c["assay"] == "10x 3' v3" for c in cells]
        assert np.array_equal(got[:, j], dense[m].sum(axis=0))


def test_no_overwrite(tmp_path: Path, inputs: tuple[Path, ...]) -> None:
    (tmp_path / "o").mkdir()
    with pytest.raises(ai.ProtocolError, match="exists"):
        ai.run(*inputs, tmp_path / "o")


def test_hash_mismatch(
    tmp_path: Path, inputs: tuple[Path, ...], monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(ai, "PROTOCOL_SHA256", "0" * 64)
    with pytest.raises(ai.ProtocolError, match="SHA256"):
        ai.run(*inputs, tmp_path / "o")
    assert not (tmp_path / "o").exists()


def _run_with(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, cells=None, values=None
) -> None:
    h5 = _h5ad(tmp_path / "y.h5ad", cells, values)
    src = _xlsx(tmp_path / "s2.xlsx", _source_rows())
    prot = tmp_path / "p2.md"
    prot.write_text("p\n")
    _patch_hashes(monkeypatch, h5, src, prot)
    ai.run(h5, src, prot, tmp_path / "o")


def test_inconsistent_sex(
    tmp_path: Path, small: None, monkeypatch: pytest.MonkeyPatch
) -> None:
    cells = _cells()
    cells[0]["sex"] = "male" if cells[0]["sex"] == "female" else "female"
    with pytest.raises(ai.ProtocolError, match="sex inconsistent"):
        _run_with(tmp_path, monkeypatch, cells)


def test_wrong_nuclei(
    tmp_path: Path, small: None, monkeypatch: pytest.MonkeyPatch
) -> None:
    cells = _cells()
    cells[0]["assay"] = "10x multiome"
    with pytest.raises(ai.ProtocolError, match="eligible nuclei"):
        _run_with(tmp_path, monkeypatch, cells)


def test_unknown_adnc(
    tmp_path: Path, small: None, monkeypatch: pytest.MonkeyPatch
) -> None:
    cells = _cells()
    cells[0]["ADNC"] = "Unknown"
    with pytest.raises(ai.ProtocolError, match="ADNC"):
        _run_with(tmp_path, monkeypatch, cells)


def test_non_integer_counts(
    tmp_path: Path, small: None, monkeypatch: pytest.MonkeyPatch
) -> None:
    v = np.random.default_rng(0).integers(1, 5, size=(40, len(VAR_IDS))).astype("f4")
    v[3, 2] = 1.5
    with pytest.raises(ValueError, match="non-integer"):
        _run_with(tmp_path, monkeypatch, values=v)


def test_empty_row(
    tmp_path: Path, small: None, monkeypatch: pytest.MonkeyPatch
) -> None:
    v = np.random.default_rng(0).integers(1, 5, size=(40, len(VAR_IDS))).astype("f4")
    v[39, :] = 0
    with pytest.raises(ValueError, match="no positive"):
        _run_with(tmp_path, monkeypatch, values=v)


def test_design_rank_and_df(small: None) -> None:
    d = [{"adnc": "High", "age": "a", "sex": "m", "pmi": "p"}] * 3 + [
        {"adnc": "Low", "age": "a", "sex": "m", "pmi": "p"}
    ] * 2
    with pytest.raises(ai.ProtocolError, match="residual df"):
        ai.design_check(d)
    bad = [
        {"adnc": "High", "age": "a", "sex": "m", "pmi": "p"},
        {"adnc": "Low", "age": "b", "sex": "m", "pmi": "p"},
    ] * 3
    with pytest.raises(ai.ProtocolError, match="rank"):
        ai.design_check(bad)


def test_cli_error_exit(
    tmp_path: Path, inputs: tuple[Path, ...], caplog: pytest.LogCaptureFixture
) -> None:
    (tmp_path / "o").mkdir()
    args = [
        "--h5ad",
        str(inputs[0]),
        "--source",
        str(inputs[1]),
        "--protocol",
        str(inputs[2]),
        "--output",
        str(tmp_path / "o"),
    ]
    assert ai.main(args) == 1
    assert "refusing" in caplog.text


def test_cli_ok(
    tmp_path: Path, inputs: tuple[Path, ...], caplog: pytest.LogCaptureFixture
) -> None:
    caplog.set_level("INFO")
    args = [
        "--h5ad",
        str(inputs[0]),
        "--source",
        str(inputs[1]),
        "--protocol",
        str(inputs[2]),
        "--output",
        str(tmp_path / "o"),
    ]
    assert ai.main(args) == 0
    assert "7 donors" in caplog.text and "H1" not in caplog.text
