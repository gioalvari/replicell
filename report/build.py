"""Build report/replicell-report.pdf from the published result files.

Needs pandoc and tectonic. Run from anywhere: python report/build.py
"""

import json
import subprocess
import tempfile
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
BLUE, ORANGE, GREY = "repblue", "reporange", "repgrey"
HEADER = r"""
\usepackage{pgfplots,booktabs,xcolor,float,microtype}
\pgfplotsset{compat=1.17}
\definecolor{repblue}{HTML}{1F5F8B}
\definecolor{reporange}{HTML}{C8551B}
\definecolor{repgrey}{HTML}{8A8A8A}
\pgfplotsset{every axis/.append style={font=\small, axis line style={gray!60},
  tick style={gray!60}, legend style={draw=none, fill=none, font=\small}}}
\usepackage[font=small,labelfont=bf]{caption}
\setlength{\emergencystretch}{2em}
"""


def load(path: str) -> dict:
    """Read one published result file."""
    return json.loads((ROOT / path).read_text())


def percent(share: float) -> Decimal:
    """Round a published share to one decimal, halves up."""
    return (100 * Decimal(str(share))).quantize(Decimal("0.1"), ROUND_HALF_UP)


def figure(body: str, caption: str) -> str:
    """Wrap a drawing in a captioned figure."""
    return (
        "\\begin{figure}[H]\n\\centering\n"
        f"{body}\n\\caption{{{caption}}}\n\\end{{figure}}"
    )


def labels(names: list[str]) -> str:
    """Return the y axis options for named rows, first row on top."""
    n = len(names)
    ticks = ",".join(str(n - i) for i in range(n))
    text = ",".join("{" + name + "}" for name in names)
    return (
        f"ytick={{{ticks}}}, yticklabels={{{text}}}, ymin=0.4, ymax={n + 0.6}, "
        "ytick style={draw=none}, y tick label style={align=right}"
    )


def heart() -> str:
    """Forest plot of the five heart analyses."""
    res = load("examples/heart-dcm/results.json")
    rows = [
        ("Primary (44 / 12)", "primary"),
        ("Genes not shared with other cell types", "fibroblast-specific genes"),
        ("Without American donors (39 / 12)", "without American donors"),
        ("With children (50 / 12)", "with children"),
        ("No covariates", "no covariates"),
    ]
    pts = []
    for i, (_, key) in enumerate(rows):
        r, y = res[key], len(rows) - i
        pts.append(
            f"\\addplot[{BLUE}, thick, forget plot] coordinates "
            f"{{({r['ci_low']:.4f},{y}) ({r['ci_high']:.4f},{y})}};"
            f"\\addplot[{BLUE}, only marks, mark=square*] coordinates "
            f"{{({r['estimate']:.4f},{y})}};"
            f"\\node[anchor=west, font=\\small] at (axis cs:1.62,{y}) "
            f"{{{r['estimate']:.2f} ({r['ci_low']:.2f} to {r['ci_high']:.2f})}};"
        )
    spec = res["primary"]["diagnostics"]["specificity"]
    body = (
        "\\begin{tikzpicture}\\begin{axis}[width=9.6cm, height=5cm, xmin=-0.2, "
        "xmax=1.6, clip=false, axis x line*=bottom, axis y line*=left, "
        "xlabel={Score difference, patients minus controls (log2 units)}, "
        f"{labels([r[0] for r in rows])}]"
        f"\\fill[{GREY}, opacity=0.3] (axis cs:{spec['null_low']:.4f},0.4) "
        f"rectangle (axis cs:{spec['null_high']:.4f},5.6);"
        "\\draw[gray] (axis cs:0,0.4) -- (axis cs:0,5.6);"
        + "\n".join(pts)
        + "\\end{axis}\\end{tikzpicture}"
    )
    return figure(
        body,
        "The heart signature in other people. Squares: estimates; lines: 95\\% "
        "intervals; in brackets, patients / controls. Grey band: central 95\\% of "
        "the estimates from 2,000 random gene sets (primary analysis).",
    )


def calibration() -> str:
    """Table of false alarms in the calibration study."""
    res = load("validation/calibration/results.json")
    rows = [
        ("4", "null-4"),
        ("4, no age or sex adjustment", "null-4-no-covariates"),
        ("6", "null-6"),
        ("10", "null-10"),
        ("20", "null-20"),
        ("6 against 20", "null-6-vs-20"),
        ("6, 60-gene signature", "null-6-small-signature"),
        ("10, 60-gene signature", "null-10-small-signature"),
        ("10, with 50 nuclei per donor", "null-10-cells-50-vs-50"),
        ("10, with 50 against 200 nuclei", "null-10-cells-50-vs-200"),
    ]
    lines = []
    for name, key in rows:
        r = res[key]
        cells = [r["refused"], r["excludes_zero"][0], r["random_genes"][0]]
        text = [f"{percent(v)}\\%" for v in cells]
        if cells[2] > 0.1:
            text[2] = f"\\textbf{{{text[2]}}}"
        lines.append(" & ".join([name, *text]) + " \\\\")
    return (
        "\\begin{table}[H]\n\\centering\\small\n"
        "\\caption{False alarms with no true difference, version 0.7. Refused: "
        "designs the software declines to analyse, left out of the rates. For "
        "2,000 repeats the simulation error is about 0.5 points.}\n"
        "\\begin{tabular}{lrrr}\\toprule\nDonors per group & Refused & "
        "Interval excludes zero & Random-gene $p \\le 0.05$ \\\\\n"
        " & & (expected 5\\%) & (expected 5\\%) \\\\\\midrule\n"
        + "\n".join(lines)
        + "\n\\bottomrule\\end{tabular}\n\\end{table}"
    )


def methods() -> str:
    """Table comparing Replicell with existing methods."""
    res = load("validation/methods/results.json")
    groups = {
        "Do the groups differ?": [
            ("Replicell", "replicell"),
            ("Ordinary $t$ test, same score", "ordinary_t"),
            ("Nucleus scores averaged per donor", "cell_mean"),
            ("limma fry", "fry"),
            ("Test across nuclei", "cell_test"),
        ],
        "Do these genes stand out?": [
            ("Replicell, random genes", "replicell_random"),
            ("limma camera, estimated correlation", "camera_estimated"),
            ("limma camera, default correlation", "camera"),
        ],
    }
    lines = []
    for title, rows in groups.items():
        lines.append(f"\\multicolumn{{5}}{{l}}{{\\textit{{{title}}}}} \\\\")
        for name, key in rows:
            rates = [
                res["scenarios"][f"null-{n}"][key]["false_alarms"][0]
                for n in (4, 6, 10, 20)
            ]
            uneven = res["scenarios"]["null-10-cells-50-vs-200"][key]
            row = res["methods"][key]
            cells = [
                f"{percent(min(rates))} to {percent(max(rates))}\\%",
                f"{percent(uneven['false_alarms'][0])}\\%",
                f"{percent(row['average_found'])}\\%",
                f"{percent(row['average_found_equal'])}\\%",
            ]
            lines.append(" & ".join([f"\\quad {name}", *cells]) + " \\\\")
    return (
        "\\begin{table}[H]\n\\centering\\small\n"
        "\\caption{Replicell and existing methods on the same patients. Found: average "
        "over eight scenarios with a true difference (4 to 20 donors per group, 0.5 "
        "and 1.0 log2 units per gene). Equal alarms: the same, with every method set "
        "to 5\\% false alarms.}\n"
        "\\begin{tabular}{lrrrr}\\toprule\n & \\multicolumn{2}{c}{False alarms "
        "(expected 5\\%)} & \\multicolumn{2}{c}{True differences} \\\\\n"
        "Method & 4 to 20 donors & 50 / 200 nuclei & Found & Equal alarms "
        "\\\\\\midrule\n" + "\n".join(lines) + "\n\\bottomrule\\end{tabular}\n"
        "\\end{table}"
    )


def power() -> str:
    """Share of true differences found, by donors per group."""
    res = load("validation/calibration/results.json")
    curves = []
    for size, color, mark, name in (
        ("1", BLUE, "*", "Larger difference (score 0.70)"),
        ("0.5", ORANGE, "square*", "Smaller difference (score 0.36)"),
    ):
        pts = " ".join(
            f"({n},{100 * res[f'effect-{size}-{n}']['supported'][0]:.2f})"
            for n in (4, 6, 10, 20)
        )
        curves.append(
            f"\\addplot[{color}, thick, mark={mark}] coordinates {{{pts}}};"
            f"\\addlegendentry{{{name}}}"
        )
    body = (
        "\\begin{tikzpicture}\\begin{axis}[width=9.5cm, height=5.4cm, xmin=3, "
        "xmax=21, ymin=0, ymax=105, xtick={4,6,10,20}, ytick={0,25,50,75,100}, "
        "xlabel={Donors per group}, ylabel={Differences found (\\%)}, "
        "ymajorgrids, grid style={gray!20}, axis x line*=bottom, axis y line*=left, "
        "legend pos=outer north east, legend cell align=left]"
        + "\n".join(curves)
        + "\\end{axis}\\end{tikzpicture}"
    )
    return figure(
        body,
        "How often a true difference is reported as supported. Genes were changed by "
        "1.0 and 0.5 log2 units; the average score is smaller because weakly "
        "expressed genes change less on this scale. The heart example measured 1.27.",
    )


def verdict() -> str:
    """Table of the old and new verdict on the same repeats."""
    res = load("validation/verdict/results.json")["scenarios"]
    groups = {
        "No true difference: false higher / lower (expected 2.5\\% each)": [
            ("6 per group", "null-6"),
            ("6 per group, adjusted for age and sex", "null-6-adjusted"),
            ("6 against 20, smaller group more variable", "null-6-vs-20-varied"),
            ("10 per group, 50 against 200 nuclei", "null-50-200"),
            ("10 per group, 50 against 400 nuclei", "null-50-400"),
        ],
        "True difference of 1.0 log2 units per gene: found": [
            ("4 per group", "effect-1-4"),
            ("6 per group", "effect-1-6"),
            ("6 per group, adjusted for age and sex", "effect-1-6-adjusted"),
            ("10 per group", "effect-1-10"),
            ("10 per group, 50 against 200 nuclei", "effect-1-50-200"),
        ],
    }
    lines = []
    for title, rows in groups.items():
        lines.append(f"\\multicolumn{{3}}{{l}}{{\\textit{{{title}}}}} \\\\")
        for name, key in rows:
            keys = ("higher", "lower") if key.startswith("null") else ("higher",)
            cells = [
                " / ".join(f"{percent(res[key][v][k][0])}\\%" for k in keys)
                for v in ("old", "new")
            ]
            lines.append(" & ".join([f"\\quad {name}", *cells]) + " \\\\")
    return (
        "\\begin{table}[H]\n\\centering\\small\n"
        "\\caption{Versions 0.8 and 0.9 on the same random splits.}\n"
        "\\begin{tabular}{lrr}\\toprule\n & Version 0.8 & Version 0.9 "
        "\\\\\\midrule\n" + "\n".join(lines) + "\n\\bottomrule\\end{tabular}\n"
        "\\end{table}"
    )


def blood() -> str:
    """Table of version 0.9 on the two groups of blood donors."""
    res = load("validation/blood/results.json")
    groups = {
        "No true difference: false higher / lower (expected 2.5\\% each)": [
            ("4 per group", "null-4"),
            ("6 per group", "null-6"),
            ("20 per group", "null-20"),
            ("6 per group, adjusted", "null-6-adjusted"),
            ("6 against 20, smaller group more variable", "null-6-vs-20-varied"),
            ("10 per group, 50 against 400 cells", "null-50-400"),
            ("10 per group, half the reads in cases", "null-half-reads"),
        ],
        "True difference of 1.0 log2 units per gene: found": [
            ("4 per group", "effect-1-4"),
            ("6 per group", "effect-1-6"),
            ("10 per group", "effect-1-10"),
            ("20 per group", "effect-1-20"),
        ],
    }
    lines = []
    for title, rows in groups.items():
        lines.append(f"\\multicolumn{{3}}{{l}}{{\\textit{{{title}}}}} \\\\")
        for name, key in rows:
            keys = ("higher", "lower") if key.startswith("null") else ("higher",)
            cells = [
                " / ".join(
                    f"{percent(res[g]['scenarios'][key]['new'][k][0])}\\%" for k in keys
                )
                for g in ("healthy", "lupus")
            ]
            lines.append(" & ".join([f"\\quad {name}", *cells]) + " \\\\")
    return (
        "\\begin{table}[H]\n\\centering\\small\n"
        "\\caption{Version 0.9 on blood monocytes. Adjusted: age and sex (healthy "
        "adults), age and ancestry (lupus).}\n"
        "\\begin{tabular}{lrr}\\toprule\n & Healthy adults & Lupus "
        "\\\\\\midrule\n" + "\n".join(lines) + "\n\\bottomrule\\end{tabular}\n"
        "\\end{table}"
    )


def alzheimer() -> str:
    """Table of the Alzheimer gene lists in the test cohort."""
    res = load("examples/alzheimer/results.json")
    names = {
        "Exc": "Excitatory neurons (main)",
        "Inh": "Inhibitory neurons",
        "Astro": "Astrocytes",
        "Oligo": "Oligodendrocytes",
        "OPC": "Oligodendrocyte precursors",
        "Micro": "Microglia",
    }
    titles = {"mathys": "Published lists", "comparison": "Comparison lists"}
    lines = []
    for key, title in titles.items():
        lines.append(f"\\multicolumn{{4}}{{l}}{{\\textit{{{title}}}}} \\\\")
        for cell_type, name in names.items():
            r = res[key][cell_type]
            low = f"{r['ci_low']:.2f}".replace("-", "$-$")
            lines.append(
                f"\\quad {name} & {r['expected']:.2f} & {r['estimate']:.2f} "
                f"({low} to {r['ci_high']:.2f}) & {r['reading'].capitalize()} \\\\"
            )
    return (
        "\\begin{table}[H]\n\\centering\\small\n"
        "\\caption{Alzheimer gene lists in 100 patients and 100 controls: difference "
        "in log2 units (95\\% interval). Expected: average change in the original "
        "study.}\n\\begin{tabular}{lrrl}\\toprule\n & Expected & Measured & Reading "
        "\\\\\\midrule\n" + "\n".join(lines) + "\n\\bottomrule\\end{tabular}\n"
        "\\end{table}"
    )


def dumbbell(rows: list[tuple[str, float, float]], title: str, xlabel: str) -> str:
    """Before/after panel; values are percentages."""
    out = []
    for i, (_, old, new) in enumerate(rows):
        y = len(rows) - i
        out.append(
            "\\addplot[gray!50, thick] coordinates "
            f"{{({old:.2f},{y}) ({new:.2f},{y})}};"
        )
    for color, mark, k in ((ORANGE, "o", 1), (BLUE, "*", 2)):
        pts = " ".join(f"({r[k]:.2f},{len(rows) - i})" for i, r in enumerate(rows))
        out.append(
            f"\\addplot[{color}, thick, only marks, mark={mark}] coordinates {{{pts}}};"
        )
    return (
        "\\begin{tikzpicture}[baseline=(current axis.south)]"
        "\\begin{axis}[width=5.7cm, height=6.2cm, "
        "xmin=0, xmax=45, xtick={0,10,20,30,40}, axis x line*=bottom, "
        f"axis y line*=left, title style={{text depth=0.3ex, text height=1.6ex}}, "
        f"title={{{title}}}, xlabel={{{xlabel}}}, "
        f"{labels([r[0] for r in rows])}]"
        f"\\draw[gray, dashed] (axis cs:5,0.4) -- (axis cs:5,{len(rows) + 0.6});"
        + "\n".join(out)
        + "\\end{axis}\\end{tikzpicture}"
    )


def defect() -> str:
    """False alarms before and after the correction."""
    res = load("validation/random-sets/results-2.json")["scenarios"]

    def worse(r: dict, when: str) -> float:
        return 100 * max(r[f"{when}_high"][0], r[f"{when}_low"][0])

    checks = [
        ("50 / 70", "null-50-70"),
        ("50 / 200", "null-50-200"),
        ("50 / 400", "null-50-400"),
        ("200 / 400", "null-200-400"),
        ("All nuclei", "null-all"),
        ("Half the reads", "null-half-reads"),
        ("50 / 200, 60 genes", "null-small-signature-50-200"),
    ]
    pairs = [
        ("50 / 50", "paired-null-50-50"),
        ("50 / 70", "paired-null-50-70"),
        ("50 / 100", "paired-null-50-100"),
        ("50 / 200", "paired-null-50-200"),
        ("200 / 400", "paired-null-200-400"),
        ("50 / 50, varied", "paired-null-varied-50-50"),
        ("50 / 200, varied", "paired-null-varied-50-200"),
    ]
    left = dumbbell(
        [(n, worse(res[k], "old"), worse(res[k], "new")) for n, k in checks],
        "Random-gene check",
        "False alarms (\\%)",
    )
    right = dumbbell(
        [
            (n, 100 * res[k]["verdict_old"][0], 100 * res[k]["verdict_new"][0])
            for n, k in pairs
        ],
        "Paired verdict",
        "False alarms (\\%)",
    )
    return figure(
        left + "\\hfill " + right,
        "False alarms before (open orange) and after (filled blue) the correction. "
        "Rows: nuclei per donor in cases / controls. Dashed line: expected 5\\%. "
        "Left: different people, worse of the two directions. Right: pairs drawn "
        "from the same donor, or from two different donors (varied).",
    )


def main() -> None:
    """Fill the text with figures and write the PDF."""
    text = (HERE / "report.md").read_text()
    for make in (heart, calibration, power, methods, defect, verdict, blood, alzheimer):
        mark = "{{" + make.__name__ + "}}"
        if text.count(mark) != 1:
            raise SystemExit(f"report.md must contain {mark} once")
        text = text.replace(mark, f"```{{=latex}}\n{make()}\n```")
    with tempfile.TemporaryDirectory() as tmp:
        source, header = Path(tmp, "report.md"), Path(tmp, "header.tex")
        source.write_text(text)
        header.write_text(HEADER)
        subprocess.run(  # noqa: S603
            [  # noqa: S607
                "pandoc",
                str(source),
                "--citeproc",
                f"--bibliography={HERE / 'refs.bib'}",
                f"--include-in-header={header}",
                "--pdf-engine=tectonic",
                "--number-sections",
                "-V",
                "geometry:a4paper,margin=2.3cm",
                "-V",
                "fontsize=10pt",
                "-V",
                "colorlinks=true",
                "-V",
                "linkcolor=repblue",
                "-V",
                "urlcolor=repblue",
                "-o",
                str(HERE / "replicell-report.pdf"),
            ],
            check=True,
        )


if __name__ == "__main__":
    main()
