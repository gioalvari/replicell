"""Tests for replicell.cohort.build_cohort using synthetic H5AD/EV1 files."""

from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np
import openpyxl
import pytest

from replicell.cohort import OUTPUT_KEYS, build_cohort

DX_H5 = {
    "ND": "normal",
    "T2D": "type 2 diabetes mellitus",
    "PD": "prediabetes syndrome",
}


def make_donors() -> list[dict[str, object]]:
    donors = []
    groups = ["ND"] * 17 + ["T2D"] * 17 + ["PD"] * 14
    for i, dx in enumerate(groups):
        donors.append(
            {
                "id": f"HP{i:03d}-01",
                "dx": dx,
                "age": 20 + (i * 7) % 50,
                "sex": "male" if i % 2 else "female",
                "chem": "v3" if i % 3 else "v2",
                "bmi": 22.0 + (i % 10) * 0.5,
                "n": 2 + i % 3,
            }
        )
    return donors


def write_h5(
    path: Path,
    donors: list[dict[str, object]],
    categorical: bool = True,
    mutate: dict[str, object] | None = None,
) -> None:
    cols: dict[str, list[object]] = {
        k: []
        for k in (
            "donor_id",
            "disease",
            "sex",
            "assay",
            "development_stage",
            "BMI",
            "cell_type",
        )
    }
    for d in donors:
        for _ in range(int(d["n"])):  # type: ignore[call-overload]
            cols["donor_id"].append(d["id"])
            cols["disease"].append(DX_H5[str(d["dx"])])
            cols["sex"].append(d["sex"])
            cols["assay"].append(f"10x 3' {d['chem']}")
            cols["development_stage"].append(f"{d['age']}-year-old stage")
            cols["BMI"].append(float(d["bmi"]) + 0.3)  # type: ignore[arg-type]
            cols["cell_type"].append("type B pancreatic cell")
    if mutate:
        cols.update(mutate)  # type: ignore[arg-type]
    n = len(cols["donor_id"])
    sdt = h5py.string_dtype()
    with h5py.File(path, "w") as f:
        obs = f.create_group("obs")
        obs.attrs["_index"] = "_index"
        obs.create_dataset(
            "_index",
            data=np.array([f"c{i}" for i in range(n)], dtype=object),
            dtype=sdt,
        )
        for name, vals in cols.items():
            if name == "BMI":
                obs.create_dataset(name, data=np.asarray(vals))
            elif categorical:
                cats = sorted(set(map(str, vals)))
                g = obs.create_group(name)
                g.attrs["encoding-type"] = "categorical"
                g.create_dataset(
                    "categories", data=np.array(cats, dtype=object), dtype=sdt
                )
                g.create_dataset(
                    "codes",
                    data=np.array([cats.index(str(v)) for v in vals], dtype=np.int8),
                )
            else:
                obs.create_dataset(name, data=np.array(vals, dtype=object), dtype=sdt)


def write_ev1(
    path: Path, donors: list[dict[str, object]], id_fn=lambda s: s, trailer=()
) -> None:
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Donor_Demographics"
    ws.append(["Table EV1"])
    ws.append([])
    ws.append(
        [
            "Donor ID",
            "Diabetes status",
            "Age (years)",
            "Sex",
            "BMI (kg/m2)",
            "10X scRNA-seq Chemistry",
        ]
    )
    for d in donors:
        ws.append(
            [
                id_fn(d["id"]),
                d["dx"],
                d["age"],
                str(d["sex"]).capitalize(),
                d["bmi"],
                str(d["chem"]).upper(),
            ]
        )
    for extra in trailer:
        ws.append(extra)
    wb.save(path)


LEGEND = [
    [],
    [None, "Diabetes status- ND: non-diabetic; T2D: type 2 diabetes"],
    [None, "Ancestry- E: European"],
    [None, "NR: not reported"],
]


def run(tmp_path: Path, donors=None, ev_donors=None, **kw):
    donors = donors if donors is not None else make_donors()
    h5p, evp = tmp_path / "x.h5ad", tmp_path / "ev1.xlsx"
    write_h5(
        h5p, donors, **{k: v for k, v in kw.items() if k in ("categorical", "mutate")}
    )
    write_ev1(
        evp,
        ev_donors if ev_donors is not None else donors,
        **{k: v for k, v in kw.items() if k in ("id_fn", "trailer")},
    )
    with h5py.File(h5p, "r") as f:
        return build_cohort(f, evp)


@pytest.mark.parametrize("categorical", [True, False])
def test_good(tmp_path: Path, categorical: bool) -> None:
    donors = make_donors()
    rows, groups = run(
        tmp_path, categorical=categorical, id_fn=lambda s: s.replace("-", " - ")
    )
    assert len(rows) == 34
    assert [r["pseudonym"] for r in rows][:2] == ["D001", "D002"]
    assert all(tuple(r) == OUTPUT_KEYS for r in rows)
    assert all(isinstance(v, str) for r in rows for v in r.values())
    assert {r["diagnosis"] for r in rows} == {"ND", "T2D"}
    assert not any("HP" in v for r in rows for v in r.values())
    assert groups.shape[0] == sum(int(d["n"]) for d in donors)  # type: ignore[call-overload]
    assert groups.dtype.kind == "i"
    pd_cells = sum(int(d["n"]) for d in donors if d["dx"] == "PD")  # type: ignore[call-overload]
    assert (groups == -1).sum() == pd_cells
    for i, r in enumerate(rows):
        assert int(r["n_cells"]) == (groups == i).sum()
        assert float(r["bmi_h5ad"]) == pytest.approx(float(r["bmi_ev1"]) + 0.3)


def test_footnote_legend_accepted(tmp_path: Path) -> None:
    rows, _ = run(tmp_path, trailer=LEGEND)
    assert len(rows) == 34


def test_incomplete_donor_after_blank_rejected(tmp_path: Path) -> None:
    bad = [[], [None, "T2D", 50, "Male", 25.0, "V3"]]
    with pytest.raises(ValueError, match="without donor ID"):
        run(tmp_path, trailer=bad)


def test_malformed_row_after_footnotes_rejected(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="after footnotes"):
        run(tmp_path, trailer=[*LEGEND, [None, "Something else"]])


def test_footnote_without_blank_rejected(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="without donor ID"):
        run(tmp_path, trailer=LEGEND[1:])


def test_discordant_sex(tmp_path: Path) -> None:
    ev = make_donors()
    ev[0]["sex"] = "male" if ev[0]["sex"] == "female" else "female"
    with pytest.raises(ValueError, match="sex") as e:
        run(tmp_path, ev_donors=ev)
    assert "HP" not in str(e.value)


def test_missing_donor(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="one-to-one"):
        run(tmp_path, ev_donors=make_donors()[:-1])


def test_wrong_counts(tmp_path: Path) -> None:
    d = make_donors()
    d[0]["dx"] = "T2D"
    with pytest.raises(ValueError, match="counts"):
        run(tmp_path, donors=d)


def test_collision(tmp_path: Path) -> None:
    d = make_donors()
    d[1]["id"] = "HP000 01"
    with pytest.raises(ValueError, match="collide"):
        run(tmp_path, donors=d)


def test_inconsistent_donor(tmp_path: Path) -> None:
    d = make_donors()
    n = sum(int(x["n"]) for x in d)  # type: ignore[call-overload]
    sexes = []
    for x in d:
        sexes += [x["sex"]] * int(x["n"])  # type: ignore[call-overload]
    sexes[0] = "male" if sexes[0] == "female" else "female"
    assert len(sexes) == n
    with pytest.raises(ValueError, match="Inconsistent"):
        run(tmp_path, donors=d, mutate={"sex": sexes})


def test_length_mismatch(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="length"):
        run(tmp_path, mutate={"BMI": [25.0]})


def test_bad_cell_type(tmp_path: Path) -> None:
    d = make_donors()
    n = sum(int(x["n"]) for x in d)  # type: ignore[call-overload]
    with pytest.raises(ValueError, match="cell_type"):
        run(tmp_path, mutate={"cell_type": ["alpha"] * n})


def test_missing_column(tmp_path: Path) -> None:
    p = tmp_path / "x.h5ad"
    write_h5(p, make_donors())
    write_ev1(tmp_path / "e.xlsx", make_donors())
    with h5py.File(p, "a") as f:
        del f["obs"]["assay"]
    with h5py.File(p, "r") as f, pytest.raises(ValueError, match="assay"):
        build_cohort(f, tmp_path / "e.xlsx")


def test_rank_deficient(tmp_path: Path) -> None:
    d = make_donors()
    for x in d:
        x["chem"] = "v3"
    with pytest.raises(ValueError, match="rank"):
        run(tmp_path, donors=d)
