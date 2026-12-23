"""Opt-in end-to-end test of ``replicell primary`` (Python CLI + R adapter).

Runs only when an ``Rscript`` executable is available, via the
``REPLICELL_TEST_RSCRIPT`` environment variable or on ``PATH``. All inputs are
synthetic and generated in a temporary directory; no subject data are used.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
from pathlib import Path

import numpy as np
import pytest

from replicell import cli

N_GENES = 26936
N_DONORS = 34
N_CELLS = 63350
CELLS_EXCLUDED = 35679
# (match_type, n_up, n_down, include_primary, include_exact66)
MAPPING_PLAN = (
    ("exact", 50, 16, "1", "1"),
    ("hgnc_previous", 1, 3, "1", "0"),
    ("historical_gencode", 7, 1, "1", "0"),
    ("absent_target", 1, 0, "0", "0"),
)
MAPPING_HEADER = (
    "source_symbol",
    "direction",
    "stable_ensg",
    "target_feature_name",
    "gencode_versions",
    "match_type",
    "include_primary",
    "include_exact66",
)


def _rscript() -> Path | None:
    configured = os.environ.get("REPLICELL_TEST_RSCRIPT")
    found = configured or shutil.which("Rscript")
    return Path(found) if found else None


RSCRIPT = _rscript()
pytestmark = pytest.mark.skipif(RSCRIPT is None, reason="Rscript not available")


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _ensg(i: int) -> str:
    return f"ENSG{i:011d}"


def _write_tsv(path: Path, header: list[str], rows: list[list[str]]) -> None:
    lines = ["\t".join(header), *("\t".join(r) for r in rows)]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_mapping(path: Path) -> tuple[list[str], list[str]]:
    rows, up, down, k = [], [], [], 0
    for match_type, n_up, n_down, primary, exact in MAPPING_PLAN:
        for direction, n in (("up", n_up), ("down", n_down)):
            for _ in range(n):
                k += 1
                ensg = _ensg(N_GENES + 100 + k if match_type == "absent_target" else k)
                symbol = f"SYM{k}"
                target = {"exact": symbol, "absent_target": ""}.get(
                    match_type, f"TGT{k}"
                )
                if primary == "1":
                    (up if direction == "up" else down).append(ensg)
                rows.append(
                    [symbol, direction, ensg, target, "v38", match_type, primary, exact]
                )
    _write_tsv(path, list(MAPPING_HEADER), rows)
    return up, down


def _make_prepared(root: Path, up: list[str], down: list[str]) -> Path:
    rng = np.random.default_rng(20261221)
    pseudonyms = [f"D{i + 1:03d}" for i in range(N_DONORS)]
    t2d = np.array([i % 2 == 1 for i in range(N_DONORS)])  # 17 ND / 17 T2D
    n_cells = np.full(N_DONORS, N_CELLS // N_DONORS)
    n_cells[: N_CELLS % N_DONORS] += 1
    genes = [_ensg(i) for i in range(1, N_GENES + 1)]
    base = rng.gamma(2.0, 10.0, size=(N_GENES, 1))
    lam = np.repeat(base, N_DONORS, axis=1)
    index = {g: i for i, g in enumerate(genes)}
    up_rows = [index[g] for g in up]
    down_rows = [index[g] for g in down]
    lam[np.ix_(up_rows, t2d)] *= 2.0
    lam[np.ix_(down_rows, t2d)] *= 0.5
    counts = rng.poisson(lam).astype(np.int64)
    counts[N_GENES - 1] = 0  # all-zero gene

    # Shuffle donor columns in counts and rows in donors: alignment by pseudonym.
    col_order = rng.permutation(N_DONORS)
    row_order = rng.permutation(N_DONORS)
    out = root / "prepared"
    out.mkdir()
    _write_tsv(
        out / "counts.tsv",
        ["stable_ensg", *(pseudonyms[j] for j in col_order)],
        [[g, *(str(v) for v in counts[i, col_order])] for i, g in enumerate(genes)],
    )
    donor_rows = []
    for j in row_order:
        donor_rows.append(
            [
                pseudonyms[j],
                "T2D" if t2d[j] else "ND",
                str(30 + (j * 7) % 40),
                "male" if (j // 2) % 2 else "female",
                "v3" if (j * 5) % 3 else "v2",
                f"{22 + (j % 9) * 1.1:.2f}",
                f"{22 + (j % 9) * 1.1:.2f}",
                str(int(n_cells[j])),
            ]
        )
    _write_tsv(out / "donors.tsv", list(cli.DONOR_COLUMNS), donor_rows)
    return out


CENTERS_COMMON = ("Synthetic  Site Alpha", "synthetic site beta")
CENTERS_SOLO = {"ND": "Synthetic Site Gamma", "T2D": "Synthetic Site Delta"}
N_PD = 14
SENS_COLUMNS = [
    "analysis", "status", "n_nd", "n_t2d", "estimate", "se", "df",
    "p_value", "ci_low", "ci_high", "conclusion",
]  # fmt: skip
SENS_FIXED = (
    "primary_check", "exact66", "bmi_ev1", "bmi_h5ad",
    "common_centers", "up_only", "down_only",
)  # fmt: skip


def _write_ev1(path: Path) -> Path:
    """Synthetic EV1 whose sorted ND/T2D IDs map to D001..D034 in order."""
    openpyxl = pytest.importorskip("openpyxl")
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Donor_Demographics"
    ws.append(["Table EV1 synthetic"])
    ws.append(
        [
            "Donor ID", "Diabetes status", "Age (years)", "Sex",
            "BMI (kg/m2)", "10X scRNA-seq Chemistry", "Source Center",
        ]
    )  # fmt: skip
    rows = []
    for j in range(N_DONORS):
        dx = "T2D" if j % 2 else "ND"
        centre = CENTERS_COMMON[j % 2 ^ (j // 2) % 2] if j < 26 else CENTERS_SOLO[dx]
        rows.append(
            [
                f"SYN-{j:03d}",
                dx,
                30 + (j * 7) % 40,
                "Male" if (j // 2) % 2 else "Female",
                round(22 + (j % 9) * 1.1, 2),
                "V3" if (j * 5) % 3 else "V2",
                centre,
            ]
        )
    for p in range(N_PD):  # PD donors sort after all included IDs; ignored
        rows.append([f"SYNP{p:03d}", "PD", 50, "Female", 25.0, "V2", "Other Site"])
    for r in reversed(rows):  # stable order must not depend on row order
        ws.append(r)
    ws.append([])
    ws.append([None, "Diabetes status- ND: non-diabetic"])
    wb.save(path)
    return path


def test_primary_end_to_end(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture
) -> None:
    mapping = tmp_path / "mapping.tsv"
    protocol = tmp_path / "protocol.md"
    protocol.write_text("synthetic protocol\n", encoding="utf-8")
    up, down = _write_mapping(mapping)
    prepared = _make_prepared(tmp_path, up, down)
    ev1 = _write_ev1(tmp_path / "ev1.xlsx")

    hashes = {
        "h5ad": hashlib.sha256(b"synthetic-h5ad").hexdigest(),
        "ev1": _sha(ev1),
        "mapping": _sha(mapping),
        "protocol": _sha(protocol),
    }
    for role, digest in hashes.items():
        monkeypatch.setitem(cli.EXPECTED_SHA256, role, digest)
    manifest = {
        "protocol_version": cli.PROTOCOL_VERSION,
        "input_sha256": hashes,
        "package_versions": cli.package_versions(),
        "mapping_summary": {
            "source_total": 79,
            "source_up": 59,
            "source_down": 20,
            "primary_total": 78,
            "primary_up": 58,
            "primary_down": 20,
            "exact_total": 66,
            "exact_up": 50,
            "exact_down": 16,
            "hgnc_previous_total": 4,
            "hgnc_previous_up": 1,
            "hgnc_previous_down": 3,
            "historical_gencode_total": 8,
            "historical_gencode_up": 7,
            "historical_gencode_down": 1,
            "absent_target_total": 1,
            "absent_target_up": 1,
            "absent_target_down": 0,
        },  # fmt: skip
        "n_genes": N_GENES,
        "n_donors": N_DONORS,
        "cells_included": N_CELLS,
        "cells_excluded": CELLS_EXCLUDED,
        "output_sha256": {n: _sha(prepared / n) for n in ("counts.tsv", "donors.tsv")},
    }
    (prepared / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")

    output = tmp_path / "primary"
    code = cli.main(
        [
            "primary",
            "--prepared", str(prepared),
            "--mapping", str(mapping),
            "--protocol", str(protocol),
            "--output", str(output),
            "--rscript", str(RSCRIPT),
        ]
    )  # fmt: skip
    assert code == 0

    result_text = (output / "result.json").read_text(encoding="utf-8")
    result = json.loads(result_text)
    for key in ("estimate", "se", "df", "p_value", "ci_low", "ci_high"):
        assert isinstance(result[key], int | float)
    assert result["df"] == 29
    assert result["se"] > 0
    assert 0 <= result["p_value"] < 0.05
    assert result["estimate"] > 0
    assert result["ci_low"] > 0
    assert result["conclusion"] == "supported"
    assert (output / "manifest.json").is_file()

    texts = [result_text, (output / "manifest.json").read_text(encoding="utf-8")]
    texts.append(caplog.text)
    for text in texts:
        assert not any(f"D{i:03d}" in text for i in range(1, N_DONORS + 1))

    newdir = tmp_path / "robustness"
    code = cli.main(
        [
            "robustness",
            "--prepared", str(prepared),
            "--primary", str(output),
            "--mapping", str(mapping),
            "--protocol", str(protocol),
            "--ev1", str(ev1),
            "--output", str(newdir),
            "--rscript", str(RSCRIPT),
        ]
    )  # fmt: skip
    assert code == 0
    assert sorted(p.name for p in newdir.iterdir()) == [
        "manifest.json", "secondary.tsv", "sensitivities.tsv",
    ]  # fmt: skip

    sens_text = (newdir / "sensitivities.tsv").read_text(encoding="utf-8")
    header, *lines = [ln.split("\t") for ln in sens_text.splitlines()]
    assert header == SENS_COLUMNS
    sens = [dict(zip(header, ln, strict=True)) for ln in lines]
    names = [r["analysis"] for r in sens]
    assert sum(n.startswith("loo") for n in names) == N_DONORS
    assert set(SENS_FIXED) <= set(names)
    assert len(names) == N_DONORS + len(SENS_FIXED)
    by = {r["analysis"]: r for r in sens}
    check = by["primary_check"]
    for key in ("estimate", "se", "df", "p_value", "ci_low", "ci_high"):
        assert float(check[key]) == pytest.approx(result[key], rel=1e-6)
    assert check["conclusion"] == result["conclusion"]
    common = by["common_centers"]
    assert (common["n_nd"], common["n_t2d"]) == ("13", "13")
    assert float(common["se"]) > 0  # estimable: full-rank subset

    sec_text = (newdir / "secondary.tsv").read_text(encoding="utf-8")
    sec_header, *sec_lines = [ln.split("\t") for ln in sec_text.splitlines()]
    assert sec_header == [
        "stable_ensg", "direction", "testable", "log2fc", "p_value", "fdr",
    ]  # fmt: skip
    assert len(sec_lines) == 78
    assert {ln[0] for ln in sec_lines} == set(up + down)

    texts = [sens_text, sec_text, (newdir / "manifest.json").read_text("utf-8")]
    texts.append(caplog.text)
    labels = [*CENTERS_COMMON, *CENTERS_SOLO.values(), "Other Site", "SYN"]
    for text in texts:
        assert not any(f"D{i:03d}" in text for i in range(1, N_DONORS + 1))
        low = text.casefold()
        assert not any(" ".join(x.split()).casefold() in low for x in labels)
