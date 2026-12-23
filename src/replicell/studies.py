"""Assemble a multi-study Replicell HTML page from validated aggregate study files.

Each ``--study`` JSON file holds one aggregate summary (no donor-level data).
Output: ``Replicell.html``, ``estimates.csv`` and ``manifest.json`` in a new
private directory.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import io
import json
import math
import os
import re
from pathlib import Path

from replicell.report import render, safe_json, sha256

STR_FIELDS = (
    "title",
    "short_title",
    "tissue",
    "cell_type",
    "endpoint",
    "question",
    "source",
    "target",
    "design",
    "contrast",
    "unit",
    "method",
    "interpretation",
)
NUM_FIELDS = ("estimate", "ci_low", "ci_high", "p_value")
KEYS = frozenset(
    {
        "id",
        "source_url",
        "target_url",
        "expected",
        "n_case",
        "n_control",
        "paired",
        "limitations",
        "sensitivities",
        "loo",
        "protocol_sha256",
        "input_sha256",
        "detail_file",
        *STR_FIELDS,
        *NUM_FIELDS,
    }
)
SENS_KEYS = frozenset({"label", "estimate", "ci_low", "ci_high", "n_case", "n_control"})
LOO_KEYS = frozenset({"n", "min", "max"})
SLUG = re.compile(r"^[a-z0-9]+(?:-[a-z0-9]+)*$")
SHA = re.compile(r"^[0-9a-f]{64}$")
DETAIL = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_-]*(?:\.[A-Za-z0-9_-]+)*\.html$")
URL = re.compile(r"^https://[A-Za-z0-9.-]+(?:/[^\s\"'<>\\]*)?$")
CONTROL = re.compile(r"[\x00-\x08\x0b-\x1f\x7f]")
CSV_COLUMNS = (
    "id",
    "short_title",
    "endpoint",
    "unit",
    "expected",
    "n_case",
    "n_control",
    "paired",
    "estimate",
    "ci_low",
    "ci_high",
    "p_value",
)
Rec = dict[str, object]


class StudyError(ValueError):
    """Raised when a study file fails validation."""


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise StudyError(msg)


def _text(value: object, where: str, max_len: int = 4000) -> str:
    _check(isinstance(value, str), f"{where}: must be a string")
    s = str(value)
    _check(len(s.strip()) > 0 and len(s) <= max_len, f"{where}: empty or too long")
    _check(not CONTROL.search(s), f"{where}: control characters")
    return s


def _num(value: object, where: str) -> float:
    ok = isinstance(value, (int, float)) and not isinstance(value, bool)
    _check(ok and math.isfinite(value), f"{where}: must be a finite number")  # type: ignore[arg-type]
    return float(value)  # type: ignore[arg-type]


def _n(value: object, where: str) -> int:
    ok = isinstance(value, int) and not isinstance(value, bool)
    _check(ok and value >= 2, f"{where}: integer >= 2 required")  # type: ignore[operator]
    return int(value)  # type: ignore[arg-type]


def _interval(obj: Rec, where: str) -> None:
    est, lo, hi = (
        _num(obj[k], f"{where}.{k}") for k in ("estimate", "ci_low", "ci_high")
    )
    _check(lo <= est <= hi, f"{where}: need ci_low <= estimate <= ci_high")


def _keys(obj: object, keys: frozenset[str], where: str) -> Rec:
    _check(isinstance(obj, dict), f"{where}: must be an object")
    got = set(obj)  # type: ignore[arg-type]
    _check(
        got == keys, f"{where}: missing {sorted(keys - got)} extra {sorted(got - keys)}"
    )
    return obj  # type: ignore[return-value]


def validate_study(raw: object) -> Rec:
    """Validate one study object and return it unchanged.

    Parameters
    ----------
    raw : object
        Parsed JSON value.

    Returns
    -------
    dict
        The validated study.
    """
    s = _keys(raw, KEYS, "study")
    sid = s["id"]
    _check(
        isinstance(sid, str) and len(sid) <= 64 and bool(SLUG.match(sid)), "id: slug"
    )
    w = f"study {sid}"
    for k in STR_FIELDS:
        _text(s[k], f"{w}.{k}")
    for k in ("source_url", "target_url"):
        url = _text(s[k], f"{w}.{k}", 2000)
        _check(bool(URL.match(url)), f"{w}.{k}: https URL required")
    _check(s["expected"] in ("positive", "negative"), f"{w}.expected")
    n_case, n_ctrl = (
        _n(s["n_case"], f"{w}.n_case"),
        _n(s["n_control"], f"{w}.n_control"),
    )
    _check(isinstance(s["paired"], bool), f"{w}.paired: boolean")
    _check(not s["paired"] or n_case == n_ctrl, f"{w}: paired needs equal n")
    for k in NUM_FIELDS:
        _num(s[k], f"{w}.{k}")
    _interval(s, w)
    _check(0 <= s["p_value"] <= 1, f"{w}.p_value: 0..1")  # type: ignore[operator]
    lims = s["limitations"]
    _check(isinstance(lims, list) and bool(lims), f"{w}.limitations: non-empty list")
    for i, item in enumerate(lims):  # type: ignore[arg-type]
        _text(item, f"{w}.limitations[{i}]")
    sens = s["sensitivities"]
    _check(isinstance(sens, list), f"{w}.sensitivities: list")
    for i, row in enumerate(sens):  # type: ignore[arg-type]
        ws = f"{w}.sensitivities[{i}]"
        r = _keys(row, SENS_KEYS, ws)
        _text(r["label"], f"{ws}.label", 200)
        _interval(r, ws)
        _n(r["n_case"], f"{ws}.n_case")
        _n(r["n_control"], f"{ws}.n_control")
    loo = _keys(s["loo"], LOO_KEYS, f"{w}.loo")
    want = n_case if s["paired"] else n_case + n_ctrl
    _check(
        isinstance(loo["n"], int)
        and not isinstance(loo["n"], bool)
        and loo["n"] == want,
        f"{w}.loo.n must be {want}",
    )
    _check(
        _num(loo["min"], f"{w}.loo.min") <= _num(loo["max"], f"{w}.loo.max"),
        f"{w}.loo: min <= max",
    )
    for k in ("protocol_sha256", "input_sha256"):
        _check(isinstance(s[k], str) and bool(SHA.match(s[k])), f"{w}.{k}: sha256")  # type: ignore[arg-type]
    det = s["detail_file"]
    _check(
        det is None
        or (isinstance(det, str) and len(det) <= 100 and bool(DETAIL.match(det))),
        f"{w}.detail_file: single .html filename or null",
    )
    return s


def _cell(value: object) -> str:
    """Render a CSV cell; neutralise spreadsheet formulas in text."""
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    if isinstance(value, (int, float)):
        return repr(value)
    text = str(value)
    return "'" + text if text[:1] in ("=", "+", "-", "@", "\t", "\r") else text


def estimates_csv(studies: list[Rec]) -> str:
    """Return the aggregate estimates table as CSV text."""
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(CSV_COLUMNS)
    for s in studies:
        writer.writerow([_cell(s[c]) for c in CSV_COLUMNS])
    return buf.getvalue()


def load_studies(paths: list[Path]) -> tuple[list[Rec], dict[str, str]]:
    """Load and validate study files; return studies and slug -> file hash."""
    _check(len(paths) >= 2, "at least two --study files required")
    studies, hashes = [], {}
    for path in paths:
        try:
            raw = json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)
        except json.JSONDecodeError as exc:
            raise StudyError(f"study file {path.name}: invalid JSON") from exc
        s = validate_study(raw)
        _check(s["id"] not in hashes, f"duplicate study id {s['id']}")
        hashes[s["id"]] = sha256(path)  # type: ignore[index]
        studies.append(s)
    return studies, hashes  # type: ignore[return-value]


def _reject(token: str) -> float:
    raise StudyError(f"non-finite JSON constant {token}")


def _write_private(path: Path, text: str) -> None:
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
        handle.write(text)


def run(
    study_paths: list[Path], web: Path, output: Path, date: str | None = None
) -> Rec:
    """Validate, render and write the multi-study page to a new directory."""
    _check(not output.exists(), "output directory exists; refusing to overwrite")
    repo = Path(__file__).resolve().parents[2]
    out_abs = output.resolve()
    _check(not out_abs.is_relative_to(repo), "output must be outside the repository")
    studies, hashes = load_studies(study_paths)
    web_files = {n: web / n for n in ("index.html", "styles.css", "app.js")}
    texts = {n: p.read_text(encoding="utf-8") for n, p in web_files.items()}
    payload = {
        "date": date or dt.datetime.now(dt.UTC).date().isoformat(),
        "studies": studies,
    }
    html = render(
        texts["index.html"], texts["styles.css"], texts["app.js"], safe_json(payload)
    )
    output.mkdir(parents=True, mode=0o700)
    output.chmod(0o700)
    _write_private(output / "Replicell.html", html)
    _write_private(output / "estimates.csv", estimates_csv(studies))
    manifest: Rec = {
        "date": payload["date"],
        "studies": hashes,
        "code_sha256": {
            "replicell/studies.py": sha256(Path(__file__)),
            "replicell/report.py": sha256(Path(__file__).with_name("report.py")),
        },
        "web": {n: sha256(p) for n, p in web_files.items()},
        "outputs": {n: sha256(output / n) for n in ("Replicell.html", "estimates.csv")},
    }
    _write_private(output / "manifest.json", json.dumps(manifest, indent=2) + "\n")
    return manifest


def main(argv: list[str] | None = None) -> int:
    """Command-line entry point."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, action="append", required=True)
    parser.add_argument("--web", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    run(args.study, args.web, args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
