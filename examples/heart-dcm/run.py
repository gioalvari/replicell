"""Download the target data and run the analyses fixed in PROTOCOL.md."""

import argparse
import hashlib
import json
import math
import shutil
import time
import urllib.request
from pathlib import Path
from typing import Any

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem

from replicell import Study

HERE = Path(__file__).resolve().parent
VERSION = "9b7c7203-91cd-4e87-aff7-92ed572307dc"
URL = f"https://datasets.cellxgene.cziscience.com/{VERSION}.h5ad"
DCM = "dilated cardiomyopathy"
CELL_TYPE = "fibroblast of cardiac tissue"
AGE = {  # midpoint of the published age band
    "third decade stage": 25,
    "fourth decade stage": 35,
    "fifth decade stage": 45,
    "sixth decade stage": 55,
    "seventh decade stage": 65,
    "eighth decade stage": 75,
}
CHILD = {"postnatal stage", "pediatric stage"}
CHILD_AGE = 10
ANALYSES = {
    "primary": {},
    "fibroblast-specific genes": {"signature": "signature-specific.tsv"},
    "without American donors": {"drop_ethnicity": "American"},
    "with children": {"children": True},
    "no covariates": {"covariates": ()},
}
KEEP = (
    "n_case", "n_control", "n_up", "n_down", "estimate", "se", "ci_low", "ci_high",
    "df", "p_value", "verdict", "diagnostics", "protocol_sha256",
)  # fmt: skip


def download(path: Path, attempts: int = 20) -> None:
    """Fetch the H5AD (978 MB) once, resuming after an interruption."""
    if path.exists():
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_suffix(".part")
    print(f"downloading {URL}", flush=True)
    for attempt in range(attempts):
        done = part.stat().st_size if part.exists() else 0
        request = urllib.request.Request(URL, headers={"Range": f"bytes={done}-"})  # noqa: S310
        try:
            with urllib.request.urlopen(request, timeout=30) as r:  # noqa: S310
                total = int(r.headers["Content-Range"].rsplit("/", 1)[1])
                with part.open("ab") as f:
                    shutil.copyfileobj(r, f, 1 << 20)
            if part.stat().st_size == total:
                part.rename(path)
                return
        except OSError as exc:
            print(f"interrupted ({exc}), attempt {attempt + 1}", flush=True)
            time.sleep(min(2**attempt, 30))
    raise SystemExit("download failed; run the command again to resume")


def check_file(path: Path) -> None:
    """Stop unless the file is the one the protocol was written for."""
    want = json.loads((HERE / "locks.json").read_text())["h5ad_sha256"]
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != want:
            raise SystemExit(f"{path} is not the expected file; delete it and retry")


def load(path: Path) -> ad.AnnData:
    """Read raw counts for left-ventricle nuclei with 10x 3' v3 chemistry."""
    columns = (
        "donor_id", "disease", "sex", "development_stage", "assay", "tissue",
        "cell_type", "self_reported_ethnicity",
    )  # fmt: skip
    with h5py.File(path, "r") as f:
        obs = pd.DataFrame(
            {c: np.asarray(read_elem(f["obs"][c])).astype(str) for c in columns}
        )
        genes = np.asarray(read_elem(f["raw/var"][f["raw/var"].attrs["_index"]]))
        keep = (
            obs["disease"].isin([DCM, "normal"])
            & (obs["assay"] == "10x 3' v3")
            & (obs["tissue"] == "heart left ventricle")
            & (obs["cell_type"] == CELL_TYPE)
        ).to_numpy()
        counts = read_elem(f["raw/X"])[keep]
    obs = obs[keep].reset_index(drop=True)
    obs.index = obs.index.astype(str)
    stage = obs["development_stage"]
    if unknown := set(stage) - set(AGE) - CHILD:
        raise SystemExit(f"unexpected age bands: {unknown}")
    obs["age"] = stage.map(AGE).fillna(CHILD_AGE).astype(float)
    obs["male"] = (obs["sex"] == "male").astype(float)
    return ad.AnnData(X=counts, obs=obs, var=pd.DataFrame(index=genes.astype(str)))


def study(data: ad.AnnData, title: str, options: dict[str, Any]) -> Study:
    """Build one of the analyses listed in ANALYSES."""
    keep = np.ones(data.n_obs, bool)
    if not options.get("children"):
        keep &= ~data.obs["development_stage"].isin(CHILD).to_numpy()
    if "drop_ethnicity" in options:
        drop = data.obs["self_reported_ethnicity"] == options["drop_ethnicity"]
        keep &= ~drop.to_numpy()
    return Study.from_anndata(
        data[keep].copy(),
        signature=HERE / options.get("signature", "signature.tsv"),
        title=f"DCM fibroblasts: {title}",
        cell_type=CELL_TYPE,
        expected="positive",
        donor="donor_id",
        group="disease",
        cell_type_key="cell_type",
        case=DCM,
        control="normal",
        layer="X",
        covariates=options.get("covariates", ("age", "male")),
    )


def main() -> None:
    """Check the locked inputs, run every analysis and write the results."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--h5ad",
        type=Path,
        default=Path.home() / ".cache/replicell" / f"{VERSION}.h5ad",
    )
    parser.add_argument("--rscript", default=None, help="path to Rscript")
    parser.add_argument("--out", type=Path, default=Path("heart-dcm-results.json"))
    parser.add_argument(
        "--write-locks",
        action="store_true",
        help="audit only; used once, before fitting",
    )
    args = parser.parse_args()
    download(args.h5ad)
    if not args.write_locks:
        check_file(args.h5ad)
    data = load(args.h5ad)
    studies = {name: study(data, name, opt) for name, opt in ANALYSES.items()}
    audits = {name: s.audit() for name, s in studies.items()}
    if args.write_locks:
        with args.h5ad.open("rb") as f:
            digest = hashlib.file_digest(f, "sha256").hexdigest()
        keys = ("protocol_sha256", "n_case", "n_control", "n_up", "n_down")
        locks = {n: {k: a[k] for k in keys} for n, a in audits.items()}
        text = json.dumps({"h5ad_sha256": digest, "analyses": locks}, indent=2)
        (HERE / "locks.json").write_text(text + "\n")
        print(text)
        return
    locks = json.loads((HERE / "locks.json").read_text())["analyses"]
    results = {}
    for name, s in studies.items():
        # A digest different from the published one makes the run fail.
        fit = s.run(
            protocol_sha256=locks[name]["protocol_sha256"],
            confirmed=True,
            rscript=args.rscript,
        ).to_dict()
        results[name] = {k: fit[k] for k in KEEP}
        print(
            f"{name}: {fit['estimate']:.3f} "
            f"({fit['ci_low']:.3f} to {fit['ci_high']:.3f}), {fit['verdict']}"
        )
    args.out.write_text(json.dumps(results, indent=2) + "\n")
    print(f"written {args.out}")
    published = json.loads((HERE / "results.json").read_text())
    for name, new in results.items():
        old = published[name]
        same = new["verdict"] == old["verdict"] and all(
            math.isclose(new[k], old[k], rel_tol=1e-6)
            for k in ("estimate", "ci_low", "ci_high")
        )
        if not same:
            raise SystemExit(f"{name}: differs from the published result")
    print("all five analyses match the published results")


if __name__ == "__main__":
    main()
