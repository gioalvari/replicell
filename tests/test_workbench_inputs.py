"""Synthetic tests for replicell.workbench.inputs (no real data)."""

from __future__ import annotations

import copy
from pathlib import Path

import numpy as np
import pytest

from replicell.workbench import inputs as wi

N_GENES = 150
SIG_UP = ["SIGU1", "SIGU2", "SIGU3"]
SIG_DOWN = ["SIGD1", "SIGD2"]


def _counts(
    sep: str = "\t",
    donors: list[str] | None = None,
    genes: list[str] | None = None,
    seed: int = 1,
) -> str:
    donors = donors or [f"secret-donor-{i}" for i in range(10)]
    genes = genes or [*SIG_UP, *SIG_DOWN, *[f"BG{i}" for i in range(N_GENES)]]
    rng = np.random.default_rng(seed)
    lines = [sep.join(["gene", *donors])]
    for g in genes:
        lines.append(
            sep.join([g, *map(str, rng.integers(0, 50, len(donors)).tolist())])
        )
    return "\n".join(lines) + "\n"


def _donors(sep: str = "\t", covs: bool = True) -> str:
    head = ["donor", "group"] + (["age", "batch_x"] if covs else [])
    lines = [sep.join(head)]
    rng = np.random.default_rng(2)
    for i in range(10):
        row = [f"secret-donor-{i}", "case" if i < 5 else "control"]
        if covs:
            row += [str(40 + 3 * i + int(rng.integers(0, 5))), f"{rng.normal():.3f}"]
        lines.append(sep.join(row))
    return "\n".join(lines) + "\n"


def _sig(sep: str = "\t", extra: list[tuple[str, str]] | None = None) -> str:
    rows = [(g, "up") for g in SIG_UP] + [(g, "down") for g in SIG_DOWN] + (extra or [])
    return (
        "\n".join([sep.join(["gene", "direction"]), *[sep.join(r) for r in rows]])
        + "\n"
    )


def _payload(**kw: object) -> dict[str, object]:
    p: dict[str, object] = {
        "counts": _counts(),
        "donors": _donors(),
        "signature": _sig(),
        "title": "Synthetic test",
        "cell_type": "beta cell",
        "expected": "positive",
    }
    p.update(kw)
    return p


# --------------------------------------------------------------------- happy path
def test_audit_fields_and_values() -> None:
    a = wi.prepare(_payload()).audit
    assert set(a) == {
        "title",
        "cell_type",
        "expected",
        "n_case",
        "n_control",
        "n_genes",
        "n_up",
        "n_down",
        "signature_total",
        "missing_genes",
        "covariates",
        "df",
        "warnings",
        "protocol_sha256",
    }
    assert (a["n_case"], a["n_control"], a["n_genes"]) == (5, 5, N_GENES + 5)
    assert (a["n_up"], a["n_down"], a["signature_total"]) == (3, 2, 5)
    assert a["covariates"] == ["age", "batch_x"] and a["df"] == 10 - 4
    assert a["missing_genes"] == []
    assert "secret" not in repr(a)


def test_csv_bom_crlf_and_whitespace_equivalent() -> None:
    p = _payload(
        counts="\ufeff" + _counts(",").replace("\n", "\r\n"),
        donors=_donors(",").replace("donor,group", " donor , group "),
        signature=_sig(","),
    )
    a = wi.prepare(p).audit
    b = wi.prepare(_payload()).audit
    assert {k: a[k] for k in a if k != "protocol_sha256"} == {
        k: b[k] for k in b if k != "protocol_sha256"
    }


def test_digest_deterministic_and_bound() -> None:
    d = wi.prepare(_payload()).audit["protocol_sha256"]
    assert d == wi.prepare(_payload()).audit["protocol_sha256"]
    run = _payload(confirmed=True, protocol_sha256=d)
    assert wi.prepare(run).audit["protocol_sha256"] == d
    for change in (
        {"expected": "negative"},
        {"title": "Other"},
        {"cell_type": "alpha"},
        {"counts": _counts(seed=3)},
        {"donors": _donors().replace("\n", "\r\n")},
        {"signature": _sig(extra=[("BG0", "up")])},
    ):
        assert wi.prepare(_payload(**change)).audit["protocol_sha256"] != d


def test_partial_coverage_and_warnings() -> None:
    a = wi.prepare(
        _payload(signature=_sig(extra=[("NOPE1", "up"), ("NOPE2", "down")]))
    ).audit
    assert a["missing_genes"] == ["NOPE1", "NOPE2"]
    assert (a["n_up"], a["n_down"], a["signature_total"]) == (3, 2, 7)
    w = " ".join(a["warnings"])
    for needle in (
        "independence",
        "overlap",
        "Partial coverage",
        "More than 20%",
        "Small sample",
        "Small background",
        "Exploratory",
    ):
        assert needle in w


def test_zero_total_gene_kept_with_warning() -> None:
    c = _counts().splitlines()
    c[1] = "\t".join(["SIGU1", *["0"] * 10])
    a = wi.prepare(_payload(counts="\n".join(c))).audit
    assert any("zero total" in w for w in a["warnings"])


def test_no_covariates() -> None:
    a = wi.prepare(_payload(donors=_donors(covs=False))).audit
    assert a["covariates"] == [] and a["df"] == 8


# --------------------------------------------------------------------- writing
def test_write_pseudonyms_alignment(tmp_path: Path) -> None:
    # Donor table in reversed order: output must follow counts column order.
    d = _donors().splitlines()
    shuffled = "\n".join([d[0], *reversed(d[1:])])
    prep = wi.prepare(_payload(donors=shuffled, signature=_sig(extra=[("NOPE", "up")])))
    out = tmp_path / "w"
    prep.write(out)
    assert oct(out.stat().st_mode & 0o777) == "0o700"
    files = {p.name: p.read_text() for p in out.iterdir()}
    assert set(files) == {"counts.tsv", "donors.tsv", "signature.tsv"}
    assert all((out / n).stat().st_mode & 0o777 == 0o600 for n in files)
    blob = "".join(files.values())
    assert "secret" not in blob and "SIG" not in blob and "BG" not in blob
    counts = [r.split("\t") for r in files["counts.tsv"].splitlines()]
    assert counts[0] == ["gene", *[f"D{i:03d}" for i in range(1, 11)]]
    assert counts[1][0] == "G000001" and len(counts) == N_GENES + 6
    orig = [r.split("\t") for r in _counts().splitlines()]
    assert counts[1][1:] == orig[1][1:]  # raw integers preserved
    donors = [r.split("\t") for r in files["donors.tsv"].splitlines()]
    assert donors[0] == ["donor", "group", "cov1", "cov2"]
    assert [r[1] for r in donors[1:]] == ["case"] * 5 + ["control"] * 5
    src = {r.split("\t")[0]: r.split("\t")[2] for r in d[1:]}
    assert float(donors[1][2]) == float(src["secret-donor-0"])
    sig = [r.split("\t") for r in files["signature.tsv"].splitlines()]
    assert sig[0] == ["gene", "direction"] and len(sig) == 6
    assert sig[1] == ["G000001", "up"] and sig[4] == ["G000004", "down"]


def test_write_never_overwrites(tmp_path: Path) -> None:
    prep = wi.prepare(_payload())
    prep.write(tmp_path / "w")
    before = (tmp_path / "w" / "counts.tsv").read_text()
    with pytest.raises(ValueError, match="already exist"):
        prep.write(tmp_path / "w")
    assert (tmp_path / "w" / "counts.tsv").read_text() == before
    f = tmp_path / "file"
    f.write_text("x")
    with pytest.raises(ValueError, match="not a directory"):
        prep.write(f)


# --------------------------------------------------------------------- invalid
def _swap(text: str, old: str, new: str) -> str:
    assert old in text
    return text.replace(old, new, 1)


BAD = [
    ({"counts": 5}, "text value"),
    ({"extra": "x"}, "unknown fields"),
    ({"title": ""}, "title"),
    ({"title": "x" * 101}, "title"),
    ({"title": "a\nb"}, "title"),
    ({"cell_type": "   "}, "blank"),
    ({"expected": "up"}, "expected"),
    ({"counts": "\ud800"}, "UTF-8"),
    ({"counts": "gene\tA\x00"}, "NUL"),
    ({"counts": ""}, "empty"),
    ({"counts": "gene\tA\n"}, "no data"),
]


@pytest.mark.parametrize("change,msg", BAD)
def test_payload_errors(change: dict[str, object], msg: str) -> None:
    with pytest.raises(ValueError, match=msg):
        wi.prepare(_payload(**change))


def _counts_mut(old: str, new: str) -> str:
    return _swap(_counts(), old, new)


COUNT_BAD = [
    (lambda c: _swap(c, "gene\t", "id\t"), "named 'gene'"),
    (lambda c: _swap(c, "secret-donor-1\t", "secret-donor-0\t"), "duplicate column"),
    (lambda c: _swap(c, "SIGU2\t", "SIGU1\t"), "duplicate identifiers"),
    (lambda c: c.replace("\n", "\n\n", 3), "blank line"),
    (lambda c: _swap(c, "\nSIGU1\t", "\nSIGU1\t\t"), "number of fields"),
]


@pytest.mark.parametrize("mut,msg", COUNT_BAD)
def test_counts_structure_errors(mut, msg: str) -> None:
    with pytest.raises(ValueError, match=msg):
        wi.prepare(_payload(counts=mut(_counts())))


@pytest.mark.parametrize(
    "value,msg",
    [
        ("-1", "nonnegative"),
        ("1.5", "nonnegative"),
        ("nan", "nonnegative"),
        ("1e3", "nonnegative"),
        ("10000000000000", "too large"),
        ("1000000000001", "too large"),
        ("", "blank"),
    ],
)
def test_count_values(value: str, msg: str) -> None:
    rows = _counts().splitlines()
    cells = rows[1].split("\t")
    cells[3] = value
    rows[1] = "\t".join(cells)
    with pytest.raises(ValueError, match=msg):
        wi.prepare(_payload(counts="\n".join(rows)))


def test_zero_library() -> None:
    rows = [r.split("\t") for r in _counts().splitlines()]
    for r in rows[1:]:
        r[4] = "0"
    with pytest.raises(ValueError, match="positive total"):
        wi.prepare(_payload(counts="\n".join("\t".join(r) for r in rows)))


def test_resource_limits(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(wi, "MAX_ENTRIES", 100)
    with pytest.raises(ValueError, match="count entries"):
        wi.prepare(_payload())
    monkeypatch.setattr(wi, "MAX_ENTRIES", 4_000_000)
    monkeypatch.setattr(wi, "MAX_GENES", 50)
    with pytest.raises(ValueError, match="too many rows|more than"):
        wi.prepare(_payload())
    monkeypatch.setattr(wi, "MAX_GENES", 60_000)
    monkeypatch.setattr(wi, "MAX_DONORS", 5)
    with pytest.raises(ValueError, match="more than 5 donors|too many rows"):
        wi.prepare(_payload())
    monkeypatch.setattr(wi, "MAX_TEXT_BYTES", 10)
    with pytest.raises(ValueError, match="too large"):
        wi.prepare(_payload())


def test_background_required() -> None:
    genes = [*SIG_UP, *SIG_DOWN, *[f"BG{i}" for i in range(50)]]
    with pytest.raises(ValueError, match="background"):
        wi.prepare(_payload(counts=_counts(genes=genes)))
    with pytest.raises(ValueError, match="background"):
        wi.prepare(_payload(counts=_counts(genes=[*SIG_UP, *SIG_DOWN])))


DONOR_BAD = [
    (lambda d: _swap(d, "donor\tgroup", "id\tgroup"), "donor,group"),
    (lambda d: _swap(d, "\tcase", "\tCase"), "'case' or 'control'"),
    (
        lambda d: _swap(d, "secret-donor-1\t", "secret-donor-0\t"),
        "duplicate identifiers",
    ),
    (lambda d: _swap(d, "secret-donor-1\t", "secret-donor-x\t"), "same donor IDs"),
    (lambda d: _swap(d, "age", "batch_x"), "duplicate column"),
]


@pytest.mark.parametrize("mut,msg", DONOR_BAD)
def test_donor_errors(mut, msg: str) -> None:
    with pytest.raises(ValueError, match=msg):
        wi.prepare(_payload(donors=mut(_donors())))


def test_missing_donor_row_no_silent_loss() -> None:
    d = _donors().splitlines()
    with pytest.raises(ValueError, match="same donor IDs"):
        wi.prepare(_payload(donors="\n".join(d[:-1])))


def test_group_minimum() -> None:
    d = _donors(covs=False).replace("control", "case", 2)
    with pytest.raises(ValueError, match="at least 4 donors"):
        wi.prepare(_payload(donors=d))


@pytest.mark.parametrize("value", ["abc", "NaN", "inf", "1e999", "", "M"])
def test_covariate_values(value: str) -> None:
    rows = _donors().splitlines()
    cells = rows[1].split("\t")
    cells[2] = value
    rows[1] = "\t".join(cells)
    with pytest.raises(ValueError, match="numeric|finite|blank"):
        wi.prepare(_payload(donors="\n".join(rows)))


def test_too_many_covariates() -> None:
    rows = [r + "\t1\t2\t3\t4" for r in _donors().splitlines()]
    rows[0] = "donor\tgroup\tage\tbatch_x\tc3\tc4\tc5\tc6"
    with pytest.raises(ValueError, match="at most 5"):
        wi.prepare(_payload(donors="\n".join(rows)))


def _cov_donors(values: list[float]) -> str:
    lines = ["donor\tgroup\tz"]
    for i, v in enumerate(values):
        lines.append(f"secret-donor-{i}\t{'case' if i < 5 else 'control'}\t{v}")
    return "\n".join(lines)


def test_design_constant_collinear_leverage_df() -> None:
    with pytest.raises(ValueError, match="constant"):
        wi.prepare(_payload(donors=_cov_donors([1.0] * 10)))
    with pytest.raises(ValueError, match="rank deficient"):  # z equals group
        wi.prepare(_payload(donors=_cov_donors([1.0] * 5 + [0.0] * 5)))
    with pytest.raises(ValueError, match="leverage"):
        wi.prepare(_payload(donors=_cov_donors([0.0] * 9 + [1e9])))
    rng = np.random.default_rng(5)
    lines = ["donor\tgroup\ta\tb\tc\td\te"]
    for k in range(8):
        cov = "\t".join(f"{v:.4f}" for v in rng.normal(size=5))
        lines.append(f"secret-donor-{k}\t{'case' if k < 4 else 'control'}\t{cov}")
    counts = _counts(donors=[f"secret-donor-{k}" for k in range(8)])
    with pytest.raises(ValueError, match="residual degrees"):  # 8 - 7 = 1 < 3
        wi.prepare(_payload(donors="\n".join(lines), counts=counts))


SIG_BAD = [
    (_sig().replace("direction", "dir"), "gene,direction"),
    (_sig().replace("\tup", "\tUP", 1), "'up' or 'down'"),
    (_sig(extra=[("SIGU1", "down")]), "duplicate identifiers"),
    (
        _sig().replace("SIGD1", "NOPE1").replace("SIGD2", "NOPE2"),
        "both 'up' and 'down'",
    ),
    ("gene\tdirection\nSIGU1\tup\n", "both"),
]


@pytest.mark.parametrize("text,msg", SIG_BAD)
def test_signature_errors(text: str, msg: str) -> None:
    with pytest.raises(ValueError, match=msg):
        wi.prepare(_payload(signature=text))


def test_signature_case_sensitive() -> None:
    a = wi.prepare(_payload(signature=_sig(extra=[("bg0", "up")]))).audit
    assert a["missing_genes"] == ["bg0"]


def test_errors_never_echo_values() -> None:
    cases = [
        _payload(donors=_swap(_donors(), "secret-donor-1\t", "secret-donor-x\t")),
        _payload(counts=_swap(_counts(), "SIGU2\t", "SIGU1\t")),
        _payload(donors=_swap(_donors(), "\tcase", "\tsecret-label")),
    ]
    for p in cases:
        with pytest.raises(ValueError) as exc:
            wi.prepare(copy.deepcopy(p))
        assert "secret" not in str(exc.value) and "SIGU" not in str(exc.value)


def test_not_dict() -> None:
    with pytest.raises(ValueError, match="object"):
        wi.prepare(["x"])  # type: ignore[arg-type]
