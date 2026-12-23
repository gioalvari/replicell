from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pytest

from replicell import multi_audit
from replicell.sdk import Study
from replicell.workbench.inputs import METHOD_VERSION

N_GENES = 150
SIG = "gene,direction\ng0,up\ng1,up\ng2,up\ng3,down\ng4,down\nabsent,down\n"


def _study(
    root: Path,
    name: str,
    *,
    prefix: str = "d",
    seed: int = 0,
    sig: str = SIG,
    cell_type: str = "Synthetic cells",
    expected: str = "positive",
    covariates: tuple[str, ...] = (),
) -> str:
    d = root / name
    d.mkdir()
    donors = [f"{prefix}{i}" for i in range(10)]
    mat = np.random.default_rng(seed).integers(1, 50, size=(N_GENES, 10))
    rows = ["\t".join(["gene", *donors])]
    rows += ["\t".join([f"g{g}", *map(str, mat[g])]) for g in range(N_GENES)]
    (d / "counts.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")
    rng = np.random.default_rng(seed + 100)
    lines = ["\t".join(["donor", "group", *covariates])]
    for i, dn in enumerate(donors):
        vals = [f"{rng.normal():.3f}" for _ in covariates]
        lines.append("\t".join([dn, "case" if i < 5 else "control", *vals]))
    (d / "donors.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (d / "signature.tsv").write_text(sig, encoding="utf-8")
    (d / "replicell.yaml").write_text(
        f"version: 1\ntitle: Synthetic {name}\ncell_type: {cell_type}\n"
        f"expected: {expected}\nsignature: signature.tsv\n"
        "data:\n  counts: counts.tsv\n  donors: donors.tsv\n",
        encoding="utf-8",
    )
    return f"{name}/replicell.yaml"


def _manifest(
    root: Path,
    studies: list[tuple[str, str]],
    independence: str = "reviewed",
    comparability: str = "reviewed",
    extra: str = "",
) -> Path:
    body = (
        "version: 1\ntitle: Synthetic multi\ncontrast: case minus control\n"
        f"independence: {independence}\ncomparability: {comparability}\n{extra}"
        "studies:\n"
    )
    body += "".join(f"  - label: {lab}\n    config: {cfg}\n" for lab, cfg in studies)
    p = root / "multi.yaml"
    p.write_text(body, encoding="utf-8")
    return p


@pytest.fixture
def pair(tmp_path: Path) -> list[tuple[str, str]]:
    return [
        ("alpha", _study(tmp_path, "a", prefix="a", seed=1)),
        ("beta", _study(tmp_path, "b", prefix="b", seed=2)),
    ]


def test_clean_snapshot(tmp_path: Path, pair: list) -> None:
    agg, studies = multi_audit.snapshot(_manifest(tmp_path, pair))
    assert set(agg) == {
        "version",
        "method_version",
        "title",
        "contrast",
        "independence",
        "comparability",
        "studies",
        "blockers",
        "protocol_sha256",
    }
    assert agg["version"] == 1 and agg["method_version"] == METHOD_VERSION
    assert agg["blockers"] == []
    assert [s["label"] for s in agg["studies"]] == ["alpha", "beta"]
    assert all(isinstance(s, Study) for s in studies) and len(studies) == 2
    row = agg["studies"][0]
    assert set(row) == {
        "label",
        "protocol_sha256",
        "n_case",
        "n_control",
        "cell_type",
        "expected",
        "covariates",
        "n_up",
        "n_down",
        "signature_total",
        "warnings",
    }
    assert row["signature_total"] == 6 and row["warnings"]  # partial set warns
    text = re.sub(r"[0-9a-f]{64}", "", json.dumps(agg))  # hashes may contain "a0"
    assert "a0" not in text and "absent" not in text and str(tmp_path) not in text
    assert len(agg["protocol_sha256"]) == 64


def test_deterministic_and_path_independent(tmp_path: Path, pair: list) -> None:
    a1, _ = multi_audit.snapshot(_manifest(tmp_path, pair))
    a2, _ = multi_audit.snapshot(tmp_path / "multi.yaml")
    assert a1 == a2
    other = tmp_path / "moved.yaml"
    other.write_text((tmp_path / "multi.yaml").read_text())
    assert multi_audit.snapshot(other)[0]["protocol_sha256"] == a1["protocol_sha256"]
    swapped, _ = multi_audit.snapshot(_manifest(tmp_path, pair[::-1]))
    assert swapped["protocol_sha256"] != a1["protocol_sha256"]
    relabel = [("gamma", pair[0][1]), pair[1]]
    assert (
        multi_audit.snapshot(_manifest(tmp_path, relabel))[0]["protocol_sha256"]
        != a1["protocol_sha256"]
    )
    unk = multi_audit.snapshot(_manifest(tmp_path, pair, "unknown"))[0]
    assert unk["protocol_sha256"] != a1["protocol_sha256"]


def test_declaration_blockers(tmp_path: Path, pair: list) -> None:
    agg, _ = multi_audit.snapshot(_manifest(tmp_path, pair, "unknown", "unknown"))
    assert agg["blockers"] == ["independence_unverified", "comparability_unverified"]
    agg, _ = multi_audit.snapshot(_manifest(tmp_path, pair, "overlap"))
    assert agg["blockers"] == ["declared_overlap"]


def test_donor_collision_normalized(tmp_path: Path) -> None:
    studies = [
        ("alpha", _study(tmp_path, "a", prefix="x", seed=1)),
        ("beta", _study(tmp_path, "b", prefix="X", seed=2)),
    ]
    agg, _ = multi_audit.snapshot(_manifest(tmp_path, studies))
    assert agg["blockers"] == ["donor_id_collision"]
    assert "x0" not in json.dumps(agg).lower()


def test_duplicate_study(tmp_path: Path) -> None:
    cfg = _study(tmp_path, "a", seed=1)
    agg, _ = multi_audit.snapshot(_manifest(tmp_path, [("one", cfg), ("two", cfg)]))
    assert agg["blockers"] == ["donor_id_collision", "duplicate_study"]


def test_label_mismatches(tmp_path: Path) -> None:
    studies = [
        ("alpha", _study(tmp_path, "a", prefix="a", seed=1)),
        (
            "beta",
            _study(
                tmp_path,
                "b",
                prefix="b",
                seed=2,
                cell_type="Other cells",
                expected="negative",
                covariates=("age",),
            ),
        ),
    ]
    agg, _ = multi_audit.snapshot(_manifest(tmp_path, studies))
    assert agg["blockers"] == [
        "cell_type_mismatch",
        "expected_mismatch",
        "covariates_mismatch",
    ]


def test_covariate_order_matters(tmp_path: Path) -> None:
    studies = [
        ("alpha", _study(tmp_path, "a", prefix="a", seed=1, covariates=("age", "sex"))),
        ("beta", _study(tmp_path, "b", prefix="b", seed=2, covariates=("sex", "age"))),
    ]
    agg, _ = multi_audit.snapshot(_manifest(tmp_path, studies))
    assert agg["blockers"] == ["covariates_mismatch"]


def test_signature_same_counts_different_genes(tmp_path: Path) -> None:
    sig2 = "gene,direction\ng5,up\ng1,up\ng2,up\ng3,down\ng4,down\nabsent,down\n"
    studies = [
        ("alpha", _study(tmp_path, "a", prefix="a", seed=1)),
        ("beta", _study(tmp_path, "b", prefix="b", seed=2, sig=sig2)),
    ]
    agg, _ = multi_audit.snapshot(_manifest(tmp_path, studies))
    assert agg["blockers"] == ["signature_mismatch", "mapped_signature_mismatch"]


def test_only_unmapped_difference(tmp_path: Path) -> None:
    sig2 = "gene,direction\ng0,up\ng1,up\ng2,up\ng3,down\ng4,down\nother,down\n"
    studies = [
        ("alpha", _study(tmp_path, "a", prefix="a", seed=1)),
        ("beta", _study(tmp_path, "b", prefix="b", seed=2, sig=sig2)),
    ]
    agg, _ = multi_audit.snapshot(_manifest(tmp_path, studies))
    assert agg["blockers"] == ["signature_mismatch"]


@pytest.mark.parametrize(
    ("text", "msg"),
    [
        ("version: '1'", "version"),
        ("version: 2", "version"),
        ("version: -1", "version"),
        ("title: ''", "title"),
        ("independence: maybe", "independence"),
        ("comparability: overlap", "comparability"),
    ],
)
def test_invalid_fields(tmp_path: Path, pair: list, text: str, msg: str) -> None:
    p = _manifest(tmp_path, pair)
    key = text.split(":")[0]
    lines = [
        text if ln.startswith(key + ":") else ln for ln in p.read_text().split("\n")
    ]
    p.write_text("\n".join(lines))
    with pytest.raises(ValueError, match=msg):
        multi_audit.snapshot(p)


def test_invalid_structure(tmp_path: Path, pair: list) -> None:
    with pytest.raises(ValueError, match="keys"):
        multi_audit.snapshot(_manifest(tmp_path, pair, extra="extra: 1\n"))
    with pytest.raises(ValueError, match="2..30"):
        multi_audit.snapshot(_manifest(tmp_path, pair[:1]))
    with pytest.raises(ValueError, match="duplicated"):
        multi_audit.snapshot(_manifest(tmp_path, [pair[0], ("alpha", pair[1][1])]))
    for bad in ("Alpha", "1a", "a_b", "a" * 41):
        with pytest.raises(ValueError, match="label"):
            multi_audit.snapshot(_manifest(tmp_path, [(bad, pair[0][1]), pair[1]]))
    for cfg in ("/etc/x.yaml", "https://h/x.yaml", "~/x.yaml", "a\\x.yaml"):
        with pytest.raises(ValueError, match="relative") as exc:
            multi_audit.snapshot(_manifest(tmp_path, [("alpha", cfg), pair[1]]))
        assert cfg not in str(exc.value)
    p = tmp_path / "multi.yaml"
    p.write_text(p.read_text().replace("    config", "    extra: 1\n    config", 1))
    with pytest.raises(ValueError, match="exactly"):
        multi_audit.snapshot(p)


def test_missing_and_bad_yaml(tmp_path: Path, pair: list) -> None:
    with pytest.raises(ValueError, match="readable") as exc:
        multi_audit.snapshot(tmp_path / "nope.yaml")
    assert str(tmp_path) not in str(exc.value)
    bad = tmp_path / "bad.yaml"
    bad.write_text("a: [1\n")
    with pytest.raises(ValueError, match="YAML"):
        multi_audit.snapshot(bad)
    big = tmp_path / "big.yaml"
    big.write_text("#" * (70 * 1024))
    with pytest.raises(ValueError, match="too large"):
        multi_audit.snapshot(big)
    with pytest.raises(ValueError, match=r"studies\[0\]") as exc:
        multi_audit.snapshot(_manifest(tmp_path, [("alpha", "nope.yaml"), pair[1]]))
    assert "nope" not in str(exc.value)
    with pytest.raises(ValueError):
        multi_audit.snapshot(123)  # type: ignore[arg-type]


def test_snapshot_independent_of_later_edits(tmp_path: Path, pair: list) -> None:
    agg, studies = multi_audit.snapshot(_manifest(tmp_path, pair))
    (tmp_path / "a" / "signature.tsv").write_text("gene,direction\ng9,up\n")
    assert studies[0].audit()["protocol_sha256"] == agg["studies"][0]["protocol_sha256"]
