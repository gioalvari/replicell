import gzip
import hashlib
import json
import math
import stat

import pytest

from replicell import ipf

HEADER = (
    ",orig.ident,nCount_RNA,Diagnosis,Sample_Name,Sample_Source,Status,population,"
    "celltype\n"
)


def _donor_rows(name, lib, diag, src, cells):
    status = "Control" if diag == "Control" else "Disease"
    return [
        f"{lib}_{i},{lib},1,{diag},{name},{src},{status},{pop},{ct}\n"
        for i, (pop, ct) in enumerate(cells)
    ]


def _cells(at2, trans, other, immune=1):
    return (
        [("Epithelial", "AT2")] * at2
        + [("Epithelial", "Transitional AT2")] * trans
        + [("Epithelial", "Ciliated")] * other
        + [("Immune", "Macrophages")] * immune
    )


def synthetic():
    rows = []
    for i in range(3):
        rows += _donor_rows(
            f"I{i}",
            f"LI{i}",
            "IPF",
            ["Vanderbilt", "NTI"][i % 2],
            _cells(i, 1, 9 - i + 100 * (i == 0)),
        )
    for i in range(3):
        rows += _donor_rows(
            f"C{i}",
            f"LC{i}",
            "Control",
            ["Vanderbilt", "DNA"][i % 2],
            _cells(5 + i, 0, 5),
        )
    rows += _donor_rows("X0", "LX0", "NSIP", "Vanderbilt", _cells(9, 0, 1))
    return gzip.compress((HEADER + "".join(rows)).encode())


@pytest.fixture
def patched(monkeypatch, tmp_path):
    raw = synthetic()
    meta = tmp_path / "m.csv.gz"
    meta.write_bytes(raw)
    prot = tmp_path / "p.md"
    prot.write_text("protocol")
    n = len(gzip.decompress(raw).decode().splitlines()) - 1
    monkeypatch.setattr(ipf, "EXPECTED_CELLS", n)
    monkeypatch.setattr(ipf, "EXPECTED_DONORS", 7)
    monkeypatch.setattr(ipf, "EXPECTED_N", {"IPF": 3, "Control": 3})
    monkeypatch.setattr(ipf, "INPUT_SHA256", hashlib.sha256(raw).hexdigest())
    monkeypatch.setattr(ipf, "PROTOCOL_SHA256", ipf.sha256(prot))
    return meta, prot, tmp_path / "out"


def test_t_distribution_against_known_values():
    assert ipf.t_ppf(0.975, 10) == pytest.approx(2.228139, abs=1e-5)
    assert ipf.t_sf2(2.228139, 10) == pytest.approx(0.05, abs=1e-6)
    assert ipf.t_ppf(0.975, 1e6) == pytest.approx(1.959966, abs=1e-4)
    assert ipf.t_sf2(0.0, 5) == 1.0
    with pytest.raises(ipf.ProtocolError):
        ipf.t_ppf(0.4, 3)


def test_welch_matches_r_reference():
    # R 4.x stats::t.test(c(1,2,3,4), c(2,4,6,8,10)):
    # df=5.520788, p=0.069134, CI [-7.385368, 0.385368]
    r = ipf.welch([1, 2, 3, 4], [2, 4, 6, 8, 10])
    assert r.estimate == pytest.approx(-3.5)
    assert r.df == pytest.approx(5.520788, abs=1e-6)
    assert r.p_value == pytest.approx(0.069134, abs=1e-6)
    assert (r.ci_low, r.ci_high) == pytest.approx((-7.385368, 0.385368), abs=1e-6)
    assert r.ci_low < r.estimate < r.ci_high
    assert ipf.welch([1], [1, 2]) is None
    assert ipf.welch([1, 1], [2, 2]) is None


def test_holm():
    assert ipf.holm([0.01, 0.04]) == pytest.approx([0.02, 0.04])
    assert ipf.holm([0.04, 0.01]) == pytest.approx([0.04, 0.02])


def test_verdict():
    mk = lambda lo, hi: ipf.Welch(0, lo, hi, 1, 1, 0, 0, 0, 0, 2, 2)  # noqa: E731
    assert ipf.verdict(mk(-2, -1)) == "supports expected direction"
    assert ipf.verdict(mk(1, 2)) == "contradicts expected direction"
    assert ipf.verdict(mk(-1, 1)) == "inconclusive"


def test_run_synthetic(patched):
    meta, prot, out = patched
    rec = ipf.run(meta, prot, out)
    assert set(rec) == ipf.KEYS
    assert rec["n_case"] == 3 and rec["n_control"] == 3
    ipf_pct = [0.0, 100 / 10, 200 / 10]
    ipf_pct[0] = 0.0
    ctl = [50.0, 600 / 11, 700 / 12]
    exp = sum(ipf_pct) / 3 - sum(ctl) / 3
    assert rec["estimate"] == pytest.approx(exp, abs=1e-5)
    assert rec["loo"]["n"] == 6
    labels = [s["label"] for s in rec["sensitivities"]]
    assert "Donors with >=100 epithelial cells" not in labels  # non-estimable
    assert stat.S_IMODE(out.stat().st_mode) == 0o700
    for f in ("study.json", "aggregate.tsv", "manifest.json"):
        assert stat.S_IMODE((out / f).stat().st_mode) == 0o600
    text = "".join(
        (out / f).read_text() for f in ("study.json", "aggregate.tsv", "manifest.json")
    )
    for donor in ("I0", "I1", "C0", "C1", "X0", "LI0"):
        assert donor not in text
    man = json.loads((out / "manifest.json").read_text())
    assert man["non_estimable_sensitivities"] == ["Donors with >=100 epithelial cells"]
    assert all(
        math.isfinite(rec[k]) for k in ("estimate", "ci_low", "ci_high", "p_value")
    )
    with pytest.raises(ipf.ProtocolError, match="overwrite"):
        ipf.run(meta, prot, out)


def test_cli(patched):
    meta, prot, out = patched
    args = ["--metadata", str(meta), "--protocol", str(prot), "--output", str(out)]
    assert ipf.main(args) == 0
    assert ipf.main(args) == 2


def test_hash_mismatch(patched, monkeypatch):
    meta, prot, out = patched
    monkeypatch.setattr(ipf, "INPUT_SHA256", "0" * 64)
    with pytest.raises(ipf.ProtocolError, match="metadata SHA256"):
        ipf.run(meta, prot, out)
    monkeypatch.setattr(ipf, "PROTOCOL_SHA256", "0" * 64)
    with pytest.raises(ipf.ProtocolError, match="protocol SHA256"):
        ipf.run(meta, prot, out)
    assert not out.exists()


def _load(text, monkeypatch, cells=None, donors=None):
    if cells is not None:
        monkeypatch.setattr(ipf, "EXPECTED_CELLS", cells)
    if donors is not None:
        monkeypatch.setattr(ipf, "EXPECTED_DONORS", donors)
    return ipf.load(gzip.compress(text.encode()))


@pytest.mark.parametrize(
    ("body", "msg"),
    [
        (
            "a,L1,1,IPF,D1,V,Disease,Epithelial,AT2\na,L1,1,IPF,D1,V,Disease,Epithelial,AT2\n",
            "duplicated cell key",
        ),
        (
            "a,L1,1,IPF,D1,V,Disease,Epithelial,AT2\nb,L1,1,IPF,D2,V,Disease,Epithelial,AT2\n",
            "library maps",
        ),
        (
            "a,L1,1,IPF,D1,V,Disease,Epithelial,AT2\nb,L2,1,IPF,D1,N,Disease,Epithelial,AT2\n",
            "inconsistent",
        ),
        ("a,L1,1,IPF,D1,V,Disease,Epithelial\n", "malformed"),
        ("a,,1,IPF,D1,V,Disease,Epithelial,AT2\n", "empty donor"),
    ],
)
def test_load_stop_rules(body, msg, monkeypatch):
    with pytest.raises(ipf.ProtocolError, match=msg):
        _load(HEADER + body, monkeypatch, cells=2, donors=1)


def test_load_totals_and_columns(monkeypatch):
    with pytest.raises(ipf.ProtocolError, match="expected 5 cells"):
        _load(HEADER + "a,L1,1,IPF,D1,V,Disease,Epithelial,AT2\n", monkeypatch, cells=5)
    with pytest.raises(ipf.ProtocolError, match="donors"):
        _load(HEADER + "a,L1,1,IPF,D1,V,Disease,Epithelial,AT2\n", monkeypatch, 1, 2)
    with pytest.raises(ipf.ProtocolError, match="column"):
        _load("x,orig.ident\n", monkeypatch)
    with pytest.raises(ipf.ProtocolError, match="empty"):
        ipf.load(gzip.compress(b""))


def test_select_rules(monkeypatch):
    monkeypatch.setattr(ipf, "EXPECTED_N", {"IPF": 1, "Control": 1})
    ok = {
        "a": ipf.Donor("IPF", "Disease", "V", epi=2),
        "b": ipf.Donor("Control", "Control", "V", epi=1),
        "c": ipf.Donor("Control", "Control", "V", epi=0),
    }
    groups = ipf.select(ok)
    assert len(groups["Control"]) == 1
    with pytest.raises(ipf.ProtocolError, match="Status"):
        ipf.select({"a": ipf.Donor("IPF", "Control", "V", epi=1)})
    with pytest.raises(ipf.ProtocolError, match="expected 1 IPF"):
        ipf.select({"b": ipf.Donor("Control", "Control", "V", epi=1)})


def test_primary_not_estimable(monkeypatch):
    g = {"IPF": [ipf.Donor("IPF", "Disease", "V", epi=1)],
         "Control": [ipf.Donor("Control", "Control", "V", epi=1)] * 2}  # fmt: skip
    with pytest.raises(ipf.ProtocolError, match="not estimable"):
        ipf.analyse(g)


def test_validate_rejects():
    base = {k: "x" for k in ipf.KEYS}
    with pytest.raises(ipf.ProtocolError, match="keys"):
        ipf.validate({"id": "ipf"})
    bad = dict(base, title="x" * 300)
    with pytest.raises(ipf.ProtocolError, match="length"):
        ipf.validate(bad)
    with pytest.raises(ipf.ProtocolError, match="non-finite"):
        ipf.validate(dict(base, estimate=float("nan")))
    with pytest.raises(ipf.ProtocolError, match="DOI"):
        ipf.validate(base)
    good = dict(base, source_url="https://doi.org/a", target_url="https://doi.org/b")
    with pytest.raises(ipf.ProtocolError, match="limitations"):
        ipf.validate(dict(good, limitations=["a"]))
