"""Write worked-example.json: the steps of the main heart analysis, person by person.

Run from the repository root, after examples/heart-dcm/run.py has downloaded the data:
python report/worked_example.py RSCRIPT
"""

import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd

from replicell.workbench import inputs

HERE = Path(__file__).resolve().parent
HEART = HERE.parent / "examples/heart-dcm"
GENE = ("ENSG00000182197", "EXT1")  # the "up" gene with the most reads


def main() -> None:
    """Rebuild the inputs, run the R functions and keep anonymous values."""
    sys.path.insert(0, str(HEART))
    import run

    path = Path.home() / ".cache/replicell" / f"{run.VERSION}.h5ad"
    run.check_file(path)
    study = run.study(run.load(path), "primary", {})
    with tempfile.TemporaryDirectory() as tmp:
        payload = {
            "counts": study._counts,
            "donors": study._donors,
            "signature": study._signature,
            "title": study.title,
            "cell_type": study.cell_type,
            "expected": study.expected,
        }
        prepared = inputs.prepare(payload)
        prepared.write(Path(tmp, "in"))
        out = Path(tmp, "out.tsv")
        # The inputs name genes by their position in the counts table.
        genes = [line.split("\t", 1)[0] for line in study._counts.splitlines()]
        gene = f"G{genes.index(GENE[0]):06d}"
        command = [sys.argv[1], "--vanilla", str(HERE / "worked_example.R")]
        command += [str(Path(tmp, "in")), gene, str(out)]
        subprocess.run(command, check=True, cwd=HERE.parent)  # noqa: S603
        people = pd.read_csv(out, sep="\t")
    published = json.loads((HEART / "results.json").read_text())["primary"]
    if not math.isclose(people["estimate"][0], published["estimate"], rel_tol=1e-6):
        raise SystemExit("differs from the published heart result")
    result: dict = {"gene": GENE[1], "groups": {}}
    for case, name in ((1, "patients"), (0, "controls")):
        group = people[people["case"] == case].sort_values("score")
        middle = group.iloc[(len(group) - 1) // 2]  # lower of the two middle people
        steps = ("reads", "total", "gene", "similar", "up", "down", "score")
        result["groups"][name] = {
            "scores": [round(v, 4) for v in group["score"]],
            "mean": round(group["score"].mean(), 4),
            "example": {k: round(float(middle[k]), 4) for k in steps},
        }
    (HERE / "worked-example.json").write_text(json.dumps(result, indent=1) + "\n")


if __name__ == "__main__":
    main()
