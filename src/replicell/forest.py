"""Self-contained forest plot report for cross-study signature replication.

``render_forest`` turns a replication result into two strings: a standalone
HTML report (inline CSS, inline SVG, no scripts, fonts or network assets) and a
standalone SVG figure. Nothing is written to disk.

All values taken from ``result`` are escaped before they reach markup.
"""

from __future__ import annotations

import math
import re
from html import escape
from typing import Any

from replicell.workbench.diagnostics import valid_diagnostics

__all__ = ["render_forest"]

_LABEL_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,39}$")
_MIN_STUDIES = 2
_MAX_STUDIES = 30

# Figure geometry (SVG user units).
_W = 940
_LEFT = 250  # label + counts column
_PLOT_W = 380
_RIGHT_X = _LEFT + _PLOT_W + 24
_ROW_H = 26
_TOP = 64
_FONT = "ui-sans-serif, system-ui, -apple-system, 'Segoe UI', sans-serif"
_MONO = "ui-monospace, SFMono-Regular, Menlo, Consolas, monospace"

_INK = "#1d2430"
_MUTED = "#5b6577"
_STUDY = "#24507a"
_POOLED = "#b3541e"
_PI = "#b3541e"
_GRID = "#e3e6ec"

_CAVEAT = (
    "Exploratory analysis. Estimates are study-specific adjusted signed score "
    "differences (case minus control) with robust 95% confidence intervals. "
    "They describe associations in the supplied data and are not "
    "diagnostic, prognostic or clinical evidence."
)


# --------------------------------------------------------------------------
# Validation
# --------------------------------------------------------------------------


def _num(value: object, field: str, *, allow_none: bool = False) -> float | None:
    if value is None and allow_none:
        return None
    if isinstance(value, bool) or not isinstance(value, int | float):
        raise ValueError(f"{field} must be a number")
    out = float(value)
    if not math.isfinite(out):
        raise ValueError(f"{field} must be finite")
    return out


def _count(value: object, field: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise ValueError(f"{field} must be a non-negative integer")
    return value


def _text(value: object, field: str) -> str:
    if not isinstance(value, str):
        raise ValueError(f"{field} must be a string")
    return value


def _str_list(value: object, field: str) -> list[str]:
    if value is None:
        return []
    if not isinstance(value, list) or not all(isinstance(v, str) for v in value):
        raise ValueError(f"{field} must be a list of strings")
    return list(value)


def _interval(lo: float | None, est: float | None, hi: float | None, f: str) -> None:
    if lo is not None and hi is not None and lo > hi:
        raise ValueError(f"{f}: lower bound exceeds upper bound")
    if est is not None and lo is not None and hi is not None and not lo <= est <= hi:
        raise ValueError(f"{f}: estimate lies outside its interval")


def _study(raw: object, i: int) -> dict[str, Any]:
    if not isinstance(raw, dict):
        raise ValueError(f"studies[{i}] must be a mapping")
    label = _text(raw.get("label"), f"studies[{i}].label")
    if not _LABEL_RE.fullmatch(label):
        raise ValueError(f"studies[{i}].label must be an ASCII slug of 1-40 chars")
    s: dict[str, Any] = {"label": label}
    for k in ("n_case", "n_control", "n_up", "n_down", "signature_total"):
        s[k] = _count(raw.get(k), f"studies[{i}].{k}")
    for k in ("estimate", "ci_low", "ci_high", "se"):
        s[k] = _num(raw.get(k), f"studies[{i}].{k}")
    if s["se"] <= 0:
        raise ValueError(f"studies[{i}].se must be positive")
    p = _num(raw.get("p_value"), f"studies[{i}].p_value", allow_none=True)
    if p is not None and not 0 <= p <= 1:
        raise ValueError(f"studies[{i}].p_value must lie in [0, 1]")
    s["p_value"] = p
    diag = raw.get("diagnostics")
    if diag is not None and not valid_diagnostics(diag):
        raise ValueError(f"studies[{i}].diagnostics is invalid")
    s["diagnostics"] = diag
    s["warnings"] = _str_list(raw.get("warnings"), f"studies[{i}].warnings")
    _interval(s["ci_low"], s["estimate"], s["ci_high"], f"studies[{i}]")
    return s


def _validate(result: dict[str, object]) -> dict[str, Any]:
    if not isinstance(result, dict):
        raise ValueError("result must be a mapping")
    expected = result.get("expected")
    if expected not in ("positive", "negative"):
        raise ValueError("expected must be 'positive' or 'negative'")
    raw_studies = result.get("studies")
    if not isinstance(raw_studies, list) or not (
        _MIN_STUDIES <= len(raw_studies) <= _MAX_STUDIES
    ):
        raise ValueError(f"studies must list {_MIN_STUDIES}-{_MAX_STUDIES} studies")
    studies = [_study(s, i) for i, s in enumerate(raw_studies)]
    if len({s["label"] for s in studies}) != len(studies):
        raise ValueError("study labels must be unique")

    pooled: dict[str, float | None] | None = None
    raw_pooled = result.get("pooled")
    if raw_pooled is not None:
        if not isinstance(raw_pooled, dict):
            raise ValueError("pooled must be a mapping or None")
        pooled = {}
        for k in ("estimate", "ci_low", "ci_high", "tau2", "i2_percent"):
            pooled[k] = _num(raw_pooled.get(k), f"pooled.{k}")
        for k in ("pred_low", "pred_high"):
            pooled[k] = _num(raw_pooled.get(k), f"pooled.{k}", allow_none=True)
        _interval(pooled["ci_low"], pooled["estimate"], pooled["ci_high"], "pooled")
        _interval(pooled["pred_low"], None, pooled["pred_high"], "pooled PI")

    loo: list[dict[str, Any]] = []
    raw_loo = result.get("leave_one_out") or []
    if not isinstance(raw_loo, list):
        raise ValueError("leave_one_out must be a list")
    for i, row in enumerate(raw_loo):
        if not isinstance(row, dict):
            raise ValueError(f"leave_one_out[{i}] must be a mapping")
        entry = {"omitted": _text(row.get("omitted"), f"leave_one_out[{i}].omitted")}
        for k in ("estimate", "ci_low", "ci_high"):
            entry[k] = _num(row.get(k), f"leave_one_out[{i}].{k}")
        loo.append(entry)

    return {
        "title": _text(result.get("title"), "title"),
        "contrast": _text(result.get("contrast"), "contrast"),
        "expected": expected,
        "sha": _text(result.get("protocol_sha256"), "protocol_sha256"),
        "studies": studies,
        "pooled": pooled,
        "loo": loo,
        "notes": _str_list(result.get("notes"), "notes"),
    }


# --------------------------------------------------------------------------
# Formatting helpers
# --------------------------------------------------------------------------


def _e(value: object) -> str:
    return escape(str(value), quote=True)


def _f(x: float | None, digits: int = 2) -> str:
    if x is None:
        return "n/a"
    out = f"{x:.{digits}f}"
    if out.startswith("-") and float(out) == 0:
        out = out[1:]
    return out.replace("-", "\u2212")


def _p(p: float | None) -> str:
    if p is None:
        return "n/a"
    if p < 1e-4:
        return f"{p:.1e}".replace("-", "\u2212")
    return f"{p:.2g}" if p < 0.01 else f"{p:.2f}"


def _ci(lo: float | None, hi: float | None) -> str:
    return f"{_f(lo)} to {_f(hi)}"


def _coverage(s: dict[str, Any]) -> tuple[int, int, float]:
    found = s["n_up"] + s["n_down"]
    total = s["signature_total"]
    return found, total, (found / total if total else 0.0)


def _dedup(items: list[str]) -> list[str]:
    seen: set[str] = set()
    out: list[str] = []
    for item in items:
        key = item.strip()
        if key and key not in seen:
            seen.add(key)
            out.append(key)
    return out


def _nice_step(span: float) -> float:
    raw = span / 6
    mag = 10 ** math.floor(math.log10(raw))
    for m in (1, 2, 2.5, 5, 10):
        if raw <= m * mag:
            return m * mag
    return 10 * mag


def _axis(v: dict[str, Any]) -> tuple[float, float, list[float]]:
    vals = [0.0]
    for s in v["studies"]:
        vals += [s["ci_low"], s["ci_high"]]
    p = v["pooled"]
    if p:
        vals += [
            x
            for x in (p["ci_low"], p["ci_high"], p["pred_low"], p["pred_high"])
            if x is not None
        ]
    lo, hi = min(vals), max(vals)
    span = hi - lo or 1.0
    lo -= span * 0.06
    hi += span * 0.06
    step = _nice_step(hi - lo)
    lo = math.floor(lo / step) * step
    hi = math.ceil(hi / step) * step
    n = round((hi - lo) / step)
    ticks = [round(lo + i * step, 10) for i in range(n + 1)]
    return lo, hi, ticks


# --------------------------------------------------------------------------
# SVG
# --------------------------------------------------------------------------


def _svg(v: dict[str, Any], *, standalone: bool) -> str:
    studies = v["studies"]
    pooled = v["pooled"]
    lo, hi, ticks = _axis(v)

    def x(val: float) -> float:
        return round(_LEFT + (val - lo) / (hi - lo) * _PLOT_W, 2)

    n_rows = len(studies) + (2 if pooled else 0)
    plot_top = _TOP
    plot_bot = plot_top + n_rows * _ROW_H + 8
    axis_y = plot_bot + 4
    height = axis_y + 78 + (14 if pooled and pooled["pred_low"] is not None else 0)

    weights = [1 / s["se"] ** 2 for s in studies]
    wmax = max(weights)

    out: list[str] = []
    ns = ' xmlns="http://www.w3.org/2000/svg"' if standalone else ""
    out.append(
        f'<svg{ns} viewBox="0 0 {_W} {height}" width="{_W}" height="{height}" '
        f'role="img" aria-labelledby="fp-t fp-d" font-family="{_FONT}" '
        f'class="forest">'
    )
    out.append(f'<title id="fp-t">{_e(v["title"])}: forest plot</title>')
    desc = (
        f"Forest plot of {len(studies)} studies for contrast {v['contrast']}. "
        f"Points are adjusted signed score differences with robust 95% CI; "
        f"vertical line at zero marks no difference; expected direction "
        f"{v['expected']}."
    )
    out.append(f'<desc id="fp-d">{_e(desc)}</desc>')
    if standalone:
        out.append(f'<rect width="{_W}" height="{height}" fill="#ffffff"/>')

    # Headers
    hy = _TOP - 16
    out.append(
        f'<g font-size="11" font-weight="600" fill="{_MUTED}" '
        f'letter-spacing="0.04em">'
        f'<text x="16" y="{hy}">STUDY</text>'
        f'<text x="{_LEFT - 14}" y="{hy}" text-anchor="end">CASE / CONTROL</text>'
        f'<text x="{_RIGHT_X}" y="{hy}">ESTIMATE [95% CI]</text>'
        f'<text x="{_W - 16}" y="{hy}" text-anchor="end">GENES</text></g>'
    )

    # Expected-direction band: shade the half of the axis where effect is expected.
    zx = x(0.0)
    if v["expected"] == "positive":
        bx, bw = zx, x(hi) - zx
    else:
        bx, bw = x(lo), zx - x(lo)
    out.append(
        f'<rect x="{bx}" y="{plot_top - 6}" width="{round(bw, 2)}" '
        f'height="{plot_bot - plot_top + 6}" fill="#eef3f8"/>'
    )

    # Grid + ticks
    for t in ticks:
        tx = x(t)
        out.append(
            f'<line x1="{tx}" y1="{plot_top - 6}" x2="{tx}" y2="{plot_bot}" '
            f'stroke="{_GRID}" stroke-width="1"/>'
        )
        out.append(
            f'<text x="{tx}" y="{axis_y + 16}" font-size="11" fill="{_MUTED}" '
            f'text-anchor="middle" font-family="{_MONO}">{_e(_f(t, 2))}</text>'
        )
    out.append(
        f'<line x1="{_LEFT}" y1="{plot_bot}" x2="{_LEFT + _PLOT_W}" y2="{plot_bot}" '
        f'stroke="{_MUTED}" stroke-width="1"/>'
    )
    out.append(
        f'<line x1="{zx}" y1="{plot_top - 6}" x2="{zx}" y2="{plot_bot}" '
        f'stroke="{_INK}" stroke-width="1.2"/>'
    )

    # Study rows
    for i, s in enumerate(studies):
        cy = plot_top + i * _ROW_H + _ROW_H / 2
        if i % 2 == 0:
            out.append(
                f'<rect x="8" y="{cy - _ROW_H / 2}" width="{_W - 16}" '
                f'height="{_ROW_H}" fill="#f7f8fa" opacity="0.6"/>'
            )
        found, total, cov = _coverage(s)
        flag = " *" if s["warnings"] else ""
        out.append(
            f'<text x="16" y="{cy + 4}" font-size="13" fill="{_INK}">'
            f"{_e(s['label'])}{_e(flag)}</text>"
        )
        out.append(
            f'<text x="{_LEFT - 14}" y="{cy + 4}" font-size="12" fill="{_MUTED}" '
            f'text-anchor="end" font-family="{_MONO}">'
            f"{s['n_case']} / {s['n_control']}</text>"
        )
        x1, x2 = x(s["ci_low"]), x(s["ci_high"])
        out.append(
            f'<line x1="{x1}" y1="{cy}" x2="{x2}" y2="{cy}" stroke="{_STUDY}" '
            f'stroke-width="1.6"/>'
        )
        for cx in (x1, x2):
            out.append(
                f'<line x1="{cx}" y1="{cy - 4}" x2="{cx}" y2="{cy + 4}" '
                f'stroke="{_STUDY}" stroke-width="1.6"/>'
            )
        half = round(3 + 4 * math.sqrt(weights[i] / wmax), 2)
        out.append(
            f'<rect x="{round(x(s["estimate"]) - half, 2)}" '
            f'y="{round(cy - half, 2)}" width="{2 * half}" height="{2 * half}" '
            f'fill="{_STUDY}"><title>{_e(s["label"])}: {_e(_f(s["estimate"]))} '
            f"[{_e(_ci(s['ci_low'], s['ci_high']))}]</title></rect>"
        )
        out.append(
            f'<text x="{_RIGHT_X}" y="{cy + 4}" font-size="12" fill="{_INK}" '
            f'font-family="{_MONO}">{_e(_f(s["estimate"]))} '
            f"[{_e(_f(s['ci_low']))}, {_e(_f(s['ci_high']))}]</text>"
        )
        cov_fill = _MUTED if cov >= 1 else _POOLED
        out.append(
            f'<text x="{_W - 16}" y="{cy + 4}" font-size="12" fill="{cov_fill}" '
            f'text-anchor="end" font-family="{_MONO}">{found}/{total}</text>'
        )

    # Pooled row
    if pooled:
        cy = plot_top + (len(studies) + 1) * _ROW_H + _ROW_H / 2 - 4
        sep = plot_top + len(studies) * _ROW_H + 6
        out.append(
            f'<line x1="16" y1="{sep}" x2="{_W - 16}" y2="{sep}" '
            f'stroke="{_MUTED}" stroke-width="0.8"/>'
        )
        out.append(
            f'<text x="16" y="{cy + 4}" font-size="13" font-weight="700" '
            f'fill="{_INK}">Random-effects pooled</text>'
        )
        if pooled["pred_low"] is not None and pooled["pred_high"] is not None:
            px1, px2 = x(pooled["pred_low"]), x(pooled["pred_high"])
            out.append(
                f'<line x1="{px1}" y1="{cy}" x2="{px2}" y2="{cy}" stroke="{_PI}" '
                f'stroke-width="1.4" stroke-dasharray="4 3"/>'
            )
            for cx in (px1, px2):
                out.append(
                    f'<line x1="{cx}" y1="{cy - 6}" x2="{cx}" y2="{cy + 6}" '
                    f'stroke="{_PI}" stroke-width="1.4"/>'
                )
        dl, dc, dr = x(pooled["ci_low"]), x(pooled["estimate"]), x(pooled["ci_high"])
        out.append(
            f'<polygon points="{dl},{cy} {dc},{cy - 8} {dr},{cy} {dc},{cy + 8}" '
            f'fill="{_POOLED}"><title>Pooled {_e(_f(pooled["estimate"]))} '
            f"[{_e(_ci(pooled['ci_low'], pooled['ci_high']))}]</title></polygon>"
        )
        out.append(
            f'<text x="{_RIGHT_X}" y="{cy + 4}" font-size="12" font-weight="700" '
            f'fill="{_INK}" font-family="{_MONO}">{_e(_f(pooled["estimate"]))} '
            f"[{_e(_f(pooled['ci_low']))}, {_e(_f(pooled['ci_high']))}]</text>"
        )

    # Axis caption + direction cue
    cap_y = axis_y + 36
    out.append(
        f'<text x="{_LEFT + _PLOT_W / 2}" y="{cap_y}" font-size="12" fill="{_INK}" '
        f'text-anchor="middle">Adjusted signed score difference (case \u2212 '
        f"control)</text>"
    )
    arrow = (
        "expected direction \u2192"
        if v["expected"] == "positive"
        else "\u2190 expected direction"
    )
    anchor = "start" if v["expected"] == "positive" else "end"
    ax = zx + 6 if v["expected"] == "positive" else zx - 6
    out.append(
        f'<text x="{ax}" y="{plot_top - 12}" font-size="11" fill="{_STUDY}" '
        f'text-anchor="{anchor}" font-style="italic">{arrow}</text>'
    )

    # Legend
    ly = cap_y + 22
    out.append(
        f'<g font-size="11" fill="{_MUTED}">'
        f'<rect x="16" y="{ly - 8}" width="8" height="8" fill="{_STUDY}"/>'
        f'<text x="30" y="{ly}">Study estimate (size \u221d 1/SE\u00b2), '
        f"robust 95% CI</text>"
    )
    if pooled:
        out.append(
            f'<polygon points="300,{ly - 4} 307,{ly - 9} 314,{ly - 4} 307,{ly + 1}" '
            f'fill="{_POOLED}"/><text x="320" y="{ly}">Pooled 95% CI</text>'
        )
        if pooled["pred_low"] is not None:
            out.append(
                f'<line x1="420" y1="{ly - 4}" x2="446" y2="{ly - 4}" stroke="{_PI}" '
                f'stroke-width="1.4" stroke-dasharray="4 3"/>'
                f'<text x="452" y="{ly}">95% prediction interval</text>'
            )
    out.append(
        f'<text x="{_W - 16}" y="{ly}" text-anchor="end">Genes = signature genes '
        f"measured / total</text></g>"
    )
    if pooled and pooled["pred_low"] is not None:
        out.append(
            f'<text x="16" y="{ly + 16}" font-size="11" fill="{_MUTED}">'
            f"Prediction interval: range for the effect in a new comparable study."
            f"</text>"
        )
    out.append("</svg>")
    return "\n".join(out)


# --------------------------------------------------------------------------
# HTML
# --------------------------------------------------------------------------

_CSS = """
:root{--ink:#1d2430;--muted:#5b6577;--line:#e3e6ec;--accent:#24507a;
--warm:#b3541e;--bg:#fbfaf7;--card:#fff}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);
font:15px/1.55 Charter,'Bitstream Charter','Iowan Old Style',Georgia,serif}
main{max-width:940px;margin:0 auto;padding:32px 20px 48px}
header{border-bottom:2px solid var(--ink);padding-bottom:14px;margin-bottom:20px}
.kicker{font:600 11px/1 ui-sans-serif,system-ui,sans-serif;letter-spacing:.14em;
text-transform:uppercase;color:var(--warm);margin:0 0 8px}
h1{font-size:1.9rem;line-height:1.15;margin:0 0 6px;font-weight:700}
h2{font:700 .8rem/1.2 ui-sans-serif,system-ui,sans-serif;letter-spacing:.1em;
text-transform:uppercase;color:var(--muted);margin:32px 0 10px}
.meta{color:var(--muted);font-size:.9rem;margin:0}
code,.mono{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;
font-size:.85em}
.sha{word-break:break-all}
.caveat{border-left:4px solid var(--warm);background:#fdf3ec;padding:10px 14px;
margin:0 0 20px;font-size:.92rem}
figure{margin:0;background:var(--card);border:1px solid var(--line);
border-radius:6px;padding:8px;overflow-x:auto}
figure svg{display:block;width:100%;height:auto;min-width:640px}
figcaption{font-size:.85rem;color:var(--muted);padding:8px 6px 2px}
.summary{display:grid;grid-template-columns:repeat(auto-fit,minmax(160px,1fr));
gap:10px;margin:0;padding:0}
.summary div{background:var(--card);border:1px solid var(--line);border-radius:6px;
padding:10px 12px}
.summary dt{font:600 11px/1.2 ui-sans-serif,system-ui,sans-serif;
letter-spacing:.06em;text-transform:uppercase;color:var(--muted)}
.summary dd{margin:4px 0 0;font-size:1.05rem}
.tbl{overflow-x:auto;border:1px solid var(--line);border-radius:6px;
background:var(--card)}
table{border-collapse:collapse;width:100%;font-size:.88rem}
caption{text-align:left;padding:8px 10px;color:var(--muted);font-size:.82rem}
th,td{padding:7px 10px;border-top:1px solid var(--line);text-align:left;
vertical-align:top}
thead th{font:600 11px/1.3 ui-sans-serif,system-ui,sans-serif;
letter-spacing:.05em;text-transform:uppercase;color:var(--muted);
background:#f5f6f8;border-top:0}
td.n{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;
text-align:right;white-space:nowrap}
tr.pooled td{font-weight:700;background:#fbf4ef}
.partial{color:var(--warm)}
ul{padding-left:1.2em;margin:6px 0}
li{margin:3px 0}
footer{margin-top:36px;color:var(--muted);font-size:.8rem;
border-top:1px solid var(--line);padding-top:10px}
@media (max-width:600px){main{padding:20px 12px 32px}h1{font-size:1.45rem}}
@media print{body{background:#fff;font-size:11pt}main{max-width:none;padding:0}
figure,.tbl,.summary div{border-color:#bbb;break-inside:avoid}
figure svg{min-width:0}.caveat{background:#fff}
thead th,tr.pooled td{background:#fff}h2{break-after:avoid}}
"""


def _study_table(v: dict[str, Any]) -> str:
    rows = []
    for s in v["studies"]:
        found, total, cov = _coverage(s)
        cls = "" if cov >= 1 else ' class="partial"'
        cov_txt = f"{found}/{total} ({cov * 100:.0f}%)"
        rows.append(
            "<tr>"
            f'<th scope="row">{_e(s["label"])}</th>'
            f'<td class="n">{s["n_case"]}</td><td class="n">{s["n_control"]}</td>'
            f'<td class="n">{_e(_f(s["estimate"]))}</td>'
            f'<td class="n">{_e(_ci(s["ci_low"], s["ci_high"]))}</td>'
            f'<td class="n">{_e(_f(s["se"], 3))}</td>'
            f'<td class="n">{_e(_p(s["p_value"]))}</td>'
            f'<td class="n">{s["n_up"]} / {s["n_down"]}</td>'
            f'<td class="n"><span{cls}>{_e(cov_txt)}</span></td>'
            "</tr>"
        )
    p = v["pooled"]
    if p:
        rows.append(
            '<tr class="pooled"><th scope="row">Random-effects pooled</th>'
            '<td class="n">&#8212;</td><td class="n">&#8212;</td>'
            f'<td class="n">{_e(_f(p["estimate"]))}</td>'
            f'<td class="n">{_e(_ci(p["ci_low"], p["ci_high"]))}</td>'
            '<td class="n">&#8212;</td><td class="n">&#8212;</td>'
            '<td class="n">&#8212;</td><td class="n">&#8212;</td></tr>'
        )
    return (
        '<div class="tbl"><table><caption>Study-specific estimates. Effect = '
        "adjusted signed score difference (case &#8722; control); CI = robust 95% "
        "confidence interval; p = two-sided, shown as a continuous value. Genes = "
        "up / down signature genes measured, and coverage of the full signature."
        "</caption><thead><tr>"
        '<th scope="col">Study</th><th scope="col">Cases</th>'
        '<th scope="col">Controls</th><th scope="col">Effect</th>'
        '<th scope="col">95% CI</th><th scope="col">SE</th>'
        '<th scope="col">p</th><th scope="col">Genes up / down</th>'
        '<th scope="col">Coverage</th></tr></thead><tbody>'
        + "".join(rows)
        + "</tbody></table></div>"
    )


def _summary(v: dict[str, Any]) -> str:
    p = v["pooled"]
    studies = v["studies"]
    sign = 1 if v["expected"] == "positive" else -1
    agree = sum(1 for s in studies if s["estimate"] * sign > 0)
    excl = sum(
        1 for s in studies if (s["ci_low"] > 0 if sign > 0 else s["ci_high"] < 0)
    )
    items = [
        ("Studies", str(len(studies))),
        (
            "Donors (case / control)",
            f"{sum(s['n_case'] for s in studies)} / "
            f"{sum(s['n_control'] for s in studies)}",
        ),
        ("Point estimate in expected direction", f"{agree} of {len(studies)}"),
        ("CI excludes zero in expected direction", f"{excl} of {len(studies)}"),
    ]
    if p:
        items += [
            (
                "Pooled effect",
                f"{_f(p['estimate'])} [{_ci(p['ci_low'], p['ci_high'])}]",
            ),
            (
                "Heterogeneity",
                f"I\u00b2 {p['i2_percent']:.0f}%, \u03c4\u00b2 {_f(p['tau2'], 3)}",
            ),
        ]
        if p["pred_low"] is not None and p["pred_high"] is not None:
            items.append(
                ("95% prediction interval", _ci(p["pred_low"], p["pred_high"]))
            )
        else:
            items.append(("95% prediction interval", "not estimable"))
    cells = "".join(
        f"<div><dt>{_e(k)}</dt><dd>{_e(val)}</dd></div>" for k, val in items
    )
    return f'<dl class="summary">{cells}</dl>'


def _loo(v: dict[str, Any]) -> str:
    loo = v["loo"]
    if not loo:
        return ""
    p = v["pooled"]
    sign = 1 if v["expected"] == "positive" else -1
    flips = [
        r
        for r in loo
        if (r["ci_low"] > 0 if sign > 0 else r["ci_high"] < 0)
        is not ((p["ci_low"] > 0 if sign > 0 else p["ci_high"] < 0) if p else False)
    ]
    ests = [r["estimate"] for r in loo]
    lead = (
        f"Pooled estimate ranged from {_f(min(ests))} to {_f(max(ests))} when "
        f"each study was omitted in turn."
    )
    if p:
        lead += (
            f" Omitting a single study changed whether the pooled CI excludes zero "
            f"in the expected direction in {len(flips)} of {len(loo)} cases."
        )
    rows = "".join(
        f'<tr><th scope="row">{_e(r["omitted"])}</th>'
        f'<td class="n">{_e(_f(r["estimate"]))}</td>'
        f'<td class="n">{_e(_ci(r["ci_low"], r["ci_high"]))}</td></tr>'
        for r in loo
    )
    return (
        f"<h2>Leave-one-out sensitivity</h2><p>{_e(lead)}</p>"
        '<div class="tbl"><table><caption>Pooled estimate after omitting one study.'
        '</caption><thead><tr><th scope="col">Omitted study</th>'
        '<th scope="col">Pooled effect</th><th scope="col">95% CI</th></tr>'
        f"</thead><tbody>{rows}</tbody></table></div>"
    )


_CALLS = {
    "specific": "beyond random sets",
    "not_specific": "not beyond random sets",
    "unavailable": "not available",
}


def _balance_cell(b: dict[str, Any] | None) -> str:
    if b is None:
        return '<td class="n">not known</td>'
    low = f", {b['low_donors']} below 50 cells" if b["low_donors"] else ""
    text = f"{b['ratio']:.2f}{low}"
    if b["flag"]:
        return f'<td class="n"><span class="partial">{_e(text)} (flagged)</span></td>'
    return f'<td class="n">{_e(text)}</td>'


def _diagnostics(v: dict[str, Any]) -> str:
    studies = [s for s in v["studies"] if s["diagnostics"] is not None]
    if not studies:
        return ""
    rows = []
    for s in studies:
        sp, bal = s["diagnostics"]["specificity"], s["diagnostics"]["balance"]
        ok = sp["status"] == "ok"
        cls = "" if sp["call"] == "specific" else ' class="partial"'
        rng = _ci(sp["null_low"], sp["null_high"]) if ok else "\u2014"
        rate = f"{sp['null_supported_rate'] * 100:.0f}%" if ok else "\u2014"
        rows.append(
            f'<tr><th scope="row">{_e(s["label"])}</th>'
            f"<td><span{cls}>{_e(_CALLS[sp['call']])}</span></td>"
            f'<td class="n">{_e(_p(sp["p_value"]) if ok else "\u2014")}</td>'
            f'<td class="n">{_e(rng)}</td><td class="n">{_e(rate)}</td>'
            f"{_balance_cell(bal['cells'])}{_balance_cell(bal['depth'])}</tr>"
        )
    return (
        "<h2>Random gene sets and donor balance</h2>"
        "<p>Each signature is compared with random gene sets of similar expression. "
        "This resamples genes, not people, so it is a descriptive check. Large "
        "case/control differences in cells or sequencing depth can affect an "
        "estimate. None of this changes the estimates above.</p>"
        '<div class="tbl"><table><caption>Ratios are case median / control median '
        "per donor; flagged at 1.5-fold or more, or when a donor has fewer than 50 "
        'cells.</caption><thead><tr><th scope="col">Study</th>'
        '<th scope="col">Signature is</th><th scope="col">Random-set p</th>'
        '<th scope="col">Random sets, middle 95%</th>'
        '<th scope="col">Random sets supported</th>'
        '<th scope="col">Cells ratio</th><th scope="col">Depth ratio</th>'
        "</tr></thead><tbody>" + "".join(rows) + "</tbody></table></div>"
    )


def _notes(v: dict[str, Any]) -> str:
    notes = _dedup(v["notes"])
    warn_src: dict[str, list[str]] = {}
    for s in v["studies"]:
        for w in _dedup(s["warnings"]):
            warn_src.setdefault(w, []).append(s["label"])
    partial = [s for s in v["studies"] if _coverage(s)[2] < 1]
    parts: list[str] = []
    if partial:
        items = "".join(
            f'<li><span class="mono">{_e(s["label"])}</span>: '
            f"{_coverage(s)[0]} of {s['signature_total']} signature genes measured "
            f"({_coverage(s)[2] * 100:.0f}%).</li>"
            for s in partial
        )
        parts.append(
            "<h2>Signature coverage</h2><p>Scores in these studies use a partial "
            "signature and act as proxies for the full score; compare them with "
            f"care.</p><ul>{items}</ul>"
        )
    if warn_src:
        items = "".join(
            f'<li>{_e(w)} <span class="meta">({_e(", ".join(src))})</span></li>'
            for w, src in warn_src.items()
        )
        parts.append(
            "<h2>Study warnings</h2><p>Studies marked * in the figure.</p>"
            f"<ul>{items}</ul>"
        )
    if notes:
        items = "".join(f"<li>{_e(n)}</li>" for n in notes)
        parts.append(f"<h2>Notes</h2><ul>{items}</ul>")
    return "".join(parts)


def _html(v: dict[str, Any], figure_svg: str) -> str:
    p = v["pooled"]
    cap = (
        "Squares: study estimates sized by inverse variance; whiskers: robust 95% CI. "
        "Shaded half: expected direction. Vertical line: no difference."
    )
    if p:
        cap += " Diamond: random-effects pooled estimate and 95% CI"
        cap += (
            "; dashed line: 95% prediction interval."
            if p["pred_low"] is not None
            else "."
        )
    else:
        cap += " No pooled estimate was computed for this contrast."
    return (
        '<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width,initial-scale=1">'
        '<meta name="robots" content="noindex">'
        '<meta http-equiv="Content-Security-Policy" content="default-src \'none\'; '
        "style-src 'unsafe-inline'; img-src data:\">"
        f"<title>{_e(v['title'])} &#8212; forest plot</title>"
        f"<style>{_CSS}</style></head><body><main>"
        '<header><p class="kicker">Replicell &#183; cross-study replication</p>'
        f"<h1>{_e(v['title'])}</h1>"
        f'<p class="meta">Contrast: <strong>{_e(v["contrast"])}</strong> &#183; '
        f"expected direction: <strong>{_e(v['expected'])}</strong></p></header>"
        f'<p class="caveat" role="note"><strong>Exploratory.</strong> '
        f"{_e(_CAVEAT.split('. ', 1)[1])}</p>"
        f"<figure>{figure_svg}<figcaption>{_e(cap)}</figcaption></figure>"
        f"<h2>Summary</h2>{_summary(v)}"
        f"<h2>Studies</h2>{_study_table(v)}"
        f"{_diagnostics(v)}{_loo(v)}{_notes(v)}"
        "<footer>Protocol SHA-256: "
        f'<code class="sha">{_e(v["sha"])}</code><br>'
        "Aggregate study-level results only; no donor or patient identifiers."
        "</footer></main></body></html>\n"
    )


def render_forest(result: dict[str, object]) -> tuple[str, str]:
    """Render a forest plot report.

    Parameters
    ----------
    result : dict[str, object]
        Replication result with ``title``, ``contrast``, ``expected``,
        ``protocol_sha256``, ``studies``, ``pooled``, ``leave_one_out`` and
        ``notes``. Extra keys are ignored.

    Returns
    -------
    tuple[str, str]
        Standalone HTML report and standalone SVG figure.

    Raises
    ------
    ValueError
        If ``result`` does not satisfy the data contract.
    """
    v = _validate(result)
    html = _html(v, _svg(v, standalone=False))
    return html, _svg(v, standalone=True)
