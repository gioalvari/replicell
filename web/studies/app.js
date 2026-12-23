/* Replicell multi-study report. Vanilla JS, offline, text-only DOM writes. */
(function (root) {
  "use strict";

  var SVGNS = "http://www.w3.org/2000/svg";

  /* ---------- pure helpers (exported for smoke tests) ---------- */

  function isNum(x) { return typeof x === "number" && isFinite(x); }

  function fmt(x, d) {
    if (!isNum(x)) return "—";
    // default: 3 decimals, or 3 significant digits for small magnitudes so tiny units stay readable
    var s = d === undefined && x !== 0 && Math.abs(x) < 0.01 ? String(+x.toPrecision(3)) : x.toFixed(d === undefined ? 3 : d);
    if (/^-0\.?0*$/.test(s)) s = s.slice(1);
    return s.replace(/^-/, "\u2212");
  }
  function fmtP(p) {
    if (!isNum(p)) return "—";
    if (p === 0) return "0";
    if (p < 0.001) { var e = p.toExponential(1).split("e"); return e[0] + " \u00d7 10" + sup(e[1]); }
    return p < 0.01 ? p.toFixed(4) : p.toFixed(3);
  }
  function sup(x) {
    var m = { "-": "\u207b", "+": "", 0: "\u2070", 1: "\u00b9", 2: "\u00b2", 3: "\u00b3", 4: "\u2074", 5: "\u2075", 6: "\u2076", 7: "\u2077", 8: "\u2078", 9: "\u2079" };
    return String(x).split("").map(function (c) { return m[c] !== undefined ? m[c] : c; }).join("");
  }
  function fmtCI(lo, hi) { return isNum(lo) && isNum(hi) ? fmt(lo) + " to " + fmt(hi) : "—"; }
  function fmtInt(x) { return isNum(x) ? Math.round(x).toLocaleString("en-US") : "—"; }

  /* Paired designs: n_case = n_control = number of pairs (not summed). */
  function sampleText(s) {
    if (s.paired) return fmtInt(s.n_case) + " pairs";
    return fmtInt(s.n_case) + " case / " + fmtInt(s.n_control) + " control";
  }
  function sampleSizeTotal(s) {
    if (!isNum(s.n_case) || !isNum(s.n_control)) return null;
    return s.paired ? s.n_case : s.n_case + s.n_control;
  }

  /* Direction verdict: only the CI relative to zero and the expected sign. */
  function verdict(expected, lo, hi) {
    if (!isNum(lo) || !isNum(hi) || (expected !== "positive" && expected !== "negative")) return "na";
    if (lo > 0) return expected === "positive" ? "support" : "opposite";
    if (hi < 0) return expected === "negative" ? "support" : "opposite";
    return "inconclusive";
  }
  var VERDICT_TEXT = {
    support: "Supports expected direction",
    opposite: "Opposite to expected direction",
    inconclusive: "Inconclusive",
    na: "Not available"
  };

  function expectCue(expected, x0, left, right, room) {
    if (expected !== "positive" && expected !== "negative") return null;
    var pos = expected === "positive";
    var text = pos ? "expected direction \u2192" : "\u2190 expected direction";
    var roomRight = right - x0, roomLeft = x0 - left;
    var useRight = pos ? roomRight >= room || roomRight >= roomLeft : !(roomLeft >= room || roomLeft >= roomRight);
    return useRight ? { x: Math.min(x0 + 6, right), anchor: "start", text: text } : { x: Math.max(x0 - 6, left), anchor: "end", text: text };
  }

  /* Exact p for display: never rounds a positive value to zero. */
  function fmtPExact(p) {
    if (!isNum(p) || p < 0 || p > 1) return "—";
    if (p === 0) return "reported as 0";
    if (p >= 0.001) return String(+p.toPrecision(4));
    var e = p.toExponential(3).split("e");
    return e[0] + " \u00d7 10" + sup(Number(e[1]));
  }

  /* Prespecified Holm correction over exactly the pair (ipf, ad). */
  var HOLM_IDS = ["ipf", "ad"];
  function holmPair(studies) {
    var pair = HOLM_IDS.map(function (id) { return (studies || []).filter(function (s) { return s && s.id === id; })[0] || null; });
    if (pair.some(function (s) { return !s; })) return null;
    var ok = pair.every(function (s) { return isNum(s.p_value) && s.p_value > 0 && s.p_value <= 1; });
    if (!ok) return { studies: pair, rows: null };
    var order = pair.slice().sort(function (a, b) { return a.p_value - b.p_value; });
    var q1 = Math.min(1, 2 * order[0].p_value);
    var q2 = Math.min(1, Math.max(q1, order[1].p_value));
    var adj = {}; adj[order[0].id] = q1; adj[order[1].id] = q2;
    return { studies: pair, rows: pair.map(function (s) { return { id: s.id, raw: s.p_value, adjusted: adj[s.id] }; }) };
  }

  /* IPF note: a shared-Vanderbilt-only sensitivity whose CI includes zero. */
  function vanderbiltNote(s) {
    if (!s || s.id !== "ipf") return null;
    var x = (s.sensitivities || []).filter(function (r) { return /vanderbilt/i.test(String(r.label || "")); })[0];
    if (!x || !isNum(x.ci_low) || !isNum(x.ci_high) || !(x.ci_low <= 0 && x.ci_high >= 0)) return null;
    return x;
  }

  /* Wording for the fixed IPF/AD family; later cases are named as outside it. */
  function holmFamilyText(pair, all) {
    var names = pair.map(function (s) { return s.short_title || s.title; }).join(" and ");
    var t = "Holm correction over the original two-case family (" + names + "), fixed before analysis when IPF and AD were added together. " +
      "Cases analysed earlier are not part of this family.";
    if ((all || []).some(function (s) { return s && s.id === "crc"; })) t += " CRC was added later and is outside the IPF/AD Holm family.";
    return t + " The effects are in different units, so the estimates are not compared or pooled, and no overall test is made. " +
      "Confidence intervals and direction labels elsewhere in this report are per-study nominal 95% and are not adjusted. " +
      "No multiplicity test is applied to sensitivity analyses.";
  }

  /* Leave-one-out wording: paired designs drop one patient (pair) per fit. */
  function looUnit(s) { return s && s.paired ? "patient" : "participant"; }
  function looText(s) {
    return fmtInt(s.loo.n) + " fits; " + (s.paired ? "each drops one patient's paired samples" : "each drops one participant");
  }

  function niceTicks(lo, hi, target) {
    if (!isNum(lo) || !isNum(hi)) return [];
    if (lo === hi) { lo -= 1; hi += 1; }
    var raw = (hi - lo) / (target || 5);
    var mag = Math.pow(10, Math.floor(Math.log10(raw)));
    var step = [1, 2, 5, 10].map(function (m) { return m * mag; }).filter(function (s) { return s >= raw; })[0];
    var out = [];
    for (var v = Math.floor(lo / step) * step; v <= Math.ceil(hi / step) * step + step / 2; v += step) out.push(+v.toFixed(10));
    return out;
  }
  function decimalsFor(t) { var s = t.length > 1 ? Math.abs(t[1] - t[0]) : 1; return Math.max(0, -Math.floor(Math.log10(s) + 1e-9)); }

  function csvCell(v) {
    if (v === null || v === undefined) return "";
    if (typeof v === "number") return isFinite(v) ? String(v) : "";
    if (typeof v === "boolean") return v ? "TRUE" : "FALSE";
    var s = String(v);
    if (/^[=+\-@\t\r]/.test(s)) s = "'" + s;
    return /[",\r\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
  }
  function toCSV(rows, cols) {
    return [cols.map(csvCell).join(",")].concat(rows.map(function (r) {
      return cols.map(function (c) { return csvCell(r[c]); }).join(",");
    })).join("\r\n") + "\r\n";
  }

  var STUDY_COLS = ["study_id", "row", "label", "unit", "expected", "estimate", "ci_low", "ci_high", "p_value",
    "n_case", "n_control", "paired", "verdict"];
  function studyRows(s) {
    var base = { study_id: s.id, unit: s.unit, expected: s.expected, paired: !!s.paired };
    var rows = [Object.assign({}, base, { row: "primary", label: s.contrast || "Primary estimate", estimate: s.estimate,
      ci_low: s.ci_low, ci_high: s.ci_high, p_value: s.p_value, n_case: s.n_case, n_control: s.n_control,
      verdict: VERDICT_TEXT[verdict(s.expected, s.ci_low, s.ci_high)] })];
    (s.sensitivities || []).forEach(function (x) {
      rows.push(Object.assign({}, base, { row: "sensitivity", label: x.label, estimate: x.estimate, ci_low: x.ci_low,
        ci_high: x.ci_high, p_value: null, n_case: x.n_case, n_control: x.n_control,
        verdict: VERDICT_TEXT[verdict(s.expected, x.ci_low, x.ci_high)] }));
    });
    if (s.loo && isNum(s.loo.min)) {
      rows.push(Object.assign({}, base, { row: "leave_one_out_range", label: "Leave-one-" + looUnit(s) + "-out point estimates (n=" + s.loo.n + ")",
        estimate: null, ci_low: s.loo.min, ci_high: s.loo.max, p_value: null, n_case: null, n_control: null, verdict: null }));
    }
    return rows;
  }
  var ALL_COLS = ["study_id", "title", "tissue", "cell_type", "endpoint", "contrast", "unit", "expected", "design", "paired",
    "n_case", "n_control", "estimate", "ci_low", "ci_high", "p_value", "verdict", "loo_n", "loo_min", "loo_max",
    "method", "source", "target", "protocol_sha256", "input_sha256"];
  function allRows(studies) {
    return studies.map(function (s) {
      var l = s.loo || {};
      return { study_id: s.id, title: s.title, tissue: s.tissue, cell_type: s.cell_type, endpoint: s.endpoint,
        contrast: s.contrast, unit: s.unit, expected: s.expected, design: s.design, paired: !!s.paired,
        n_case: s.n_case, n_control: s.n_control, estimate: s.estimate, ci_low: s.ci_low, ci_high: s.ci_high,
        p_value: s.p_value, verdict: VERDICT_TEXT[verdict(s.expected, s.ci_low, s.ci_high)],
        loo_n: l.n, loo_min: l.min, loo_max: l.max, method: s.method, source: s.source, target: s.target,
        protocol_sha256: s.protocol_sha256, input_sha256: s.input_sha256 };
    });
  }

  /* Links: external only https; detail only a plain relative path. */
  function safeHttps(u) { return typeof u === "string" && /^https:\/\/[^\s"<>]+$/i.test(u) ? u : null; }
  function safeRelative(u) {
    if (typeof u !== "string" || !u || /\s/.test(u)) return null;
    if (/^[a-z][a-z0-9+.\-]*:/i.test(u) || /^[\/\\]/.test(u)) return null;
    return u;
  }
  function validId(id) { return typeof id === "string" && /^[A-Za-z0-9][A-Za-z0-9_\-]{0,63}$/.test(id); }

  function parseHash(h) {
    var m = /^#?study\/([A-Za-z0-9_\-]+)$/.exec(h || "");
    return m ? m[1] : null;
  }

  function validate(d) {
    var p = [];
    if (!d || !Array.isArray(d.studies)) return ["studies list missing"];
    var seen = {};
    d.studies.forEach(function (s, i) {
      if (!s || !validId(s.id)) { p.push("study " + (i + 1) + " has an invalid id"); return; }
      if (seen[s.id]) p.push("duplicate id " + s.id);
      seen[s.id] = 1;
      if (s.expected !== "positive" && s.expected !== "negative") p.push(s.id + ": expected must be positive or negative");
      if (isNum(s.ci_low) && isNum(s.ci_high) && s.ci_low > s.ci_high) p.push(s.id + ": CI bounds reversed");
      if (s.loo && isNum(s.loo.min) && isNum(s.loo.max) && s.loo.min > s.loo.max) p.push(s.id + ": leave-one-out min exceeds max");
      if (s.paired && isNum(s.n_case) && isNum(s.n_control) && s.n_case !== s.n_control) p.push(s.id + ": paired design needs n_case = n_control");
    });
    return p;
  }

  var pure = { holmFamilyText: holmFamilyText, looUnit: looUnit, decimalsFor: decimalsFor, expectCue: expectCue, fmtPExact: fmtPExact, holmPair: holmPair, vanderbiltNote: vanderbiltNote, fmt: fmt, fmtP: fmtP, fmtCI: fmtCI, verdict: verdict, VERDICT_TEXT: VERDICT_TEXT, niceTicks: niceTicks,
    csvCell: csvCell, toCSV: toCSV, studyRows: studyRows, allRows: allRows, STUDY_COLS: STUDY_COLS, ALL_COLS: ALL_COLS,
    safeHttps: safeHttps, safeRelative: safeRelative, parseHash: parseHash, validate: validate, sampleText: sampleText,
    sampleSizeTotal: sampleSizeTotal };
  root.ReplicellStudies = pure;
  if (typeof document === "undefined") return;

  /* ---------- DOM helpers ---------- */

  function $(id) { return document.getElementById(id); }
  function attrs(n, a) {
    if (!a) return;
    Object.keys(a).forEach(function (k) {
      var v = a[k];
      if (v === null || v === undefined || v === false) return;
      if (k === "text") n.textContent = v; else n.setAttribute(k, v === true ? "" : String(v));
    });
  }
  function kids(n, c) {
    if (c === null || c === undefined) return;
    (Array.isArray(c) ? c : [c]).forEach(function (k) {
      if (k === null || k === undefined || k === false) return;
      n.appendChild(typeof k === "string" ? document.createTextNode(k) : k);
    });
  }
  function el(t, a, c) { var n = document.createElement(t); attrs(n, a); kids(n, c); return n; }
  function sv(t, a, c) { var n = document.createElementNS(SVGNS, t); attrs(n, a); kids(n, c); return n; }
  function clear(n) { while (n.firstChild) n.removeChild(n.firstChild); }
  function dlPair(dl, k, v) { dl.appendChild(el("dt", { text: k })); dl.appendChild(el("dd", null, v)); }

  function download(name, text) {
    var url = URL.createObjectURL(new Blob([text], { type: "text/csv;charset=utf-8" }));
    var a = el("a", { href: url, download: name });
    document.body.appendChild(a); a.click(); a.remove();
    setTimeout(function () { URL.revokeObjectURL(url); }, 2000);
  }

  function verdictBadge(v) {
    var icon = {
      support: sv("polyline", { points: "1,5 4,8 9,2", fill: "none", stroke: "currentColor", "stroke-width": 2 }),
      opposite: sv("path", { d: "M2 2 L8 8 M8 2 L2 8", stroke: "currentColor", "stroke-width": 2 }),
      inconclusive: sv("line", { x1: 1, x2: 9, y1: 5, y2: 5, stroke: "currentColor", "stroke-width": 2 }),
      na: sv("line", { x1: 1, x2: 9, y1: 5, y2: 5, stroke: "currentColor", "stroke-width": 2 })
    }[v];
    return el("span", { class: "verdict verdict--" + v }, [sv("svg", { viewBox: "0 0 10 10", "aria-hidden": "true", focusable: "false" }, icon), VERDICT_TEXT[v]]);
  }

  /* ---------- forest plot (one study, its own scale) ---------- */

  var plotSeq = 0;
  function forest(s, opts) {
    opts = opts || {};
    var compact = !!opts.compact, narrow = !!opts.narrow && !compact;
    var rows = [{ label: compact ? "Primary" : (s.contrast || "Primary estimate"), sub: sampleText(s), e: s.estimate, lo: s.ci_low, hi: s.ci_high, primary: true }];
    if (!compact) (s.sensitivities || []).forEach(function (x) {
      rows.push({ label: x.label, sub: sampleText({ paired: s.paired, n_case: x.n_case, n_control: x.n_control }), e: x.estimate, lo: x.ci_low, hi: x.ci_high });
    });
    var loo = s.loo && isNum(s.loo.min) && isNum(s.loo.max) ? s.loo : null;
    var vals = [0];
    rows.forEach(function (r) { [r.e, r.lo, r.hi].forEach(function (v) { if (isNum(v)) vals.push(v); }); });
    if (loo) vals.push(loo.min, loo.max);
    var ticks = niceTicks(Math.min.apply(null, vals), Math.max.apply(null, vals), compact ? 4 : 6);
    var W = compact ? 420 : narrow ? 360 : 820, L = compact ? 0 : narrow ? 8 : 250, R = compact ? 0 : narrow ? 8 : 200;
    var rowH = compact ? 26 : narrow ? 60 : 38, top = compact ? 20 : 24;
    var n = rows.length + (loo ? 1 : 0);
    var yA = top + n * rowH, H = yA + (compact ? 22 : 44);
    var x0 = ticks[0], x1 = ticks[ticks.length - 1];
    var sx = function (x) { return L + (x - x0) / (x1 - x0) * (W - L - R); };
    var id = "f" + (++plotSeq);
    var desc = rows.map(function (r) { return r.label + ": " + fmt(r.e) + " (95% CI " + fmtCI(r.lo, r.hi) + ")"; }).join("; ") +
      (loo ? "; leave-one-out point estimates from " + fmt(loo.min) + " to " + fmt(loo.max) : "") + ". Unit: " + (s.unit || "not stated") + ".";
    var g = sv("svg", { viewBox: "0 0 " + W + " " + H, role: "img", "aria-labelledby": id + "t " + id + "d" },
      [sv("title", { id: id + "t", text: (s.short_title || s.title) + ": estimate and 95% CI" }), sv("desc", { id: id + "d", text: desc })]);
    ticks.forEach(function (t) {
      g.appendChild(sv("line", { class: "grid", x1: sx(t), x2: sx(t), y1: top, y2: yA }));
      g.appendChild(sv("text", { class: "tick", x: sx(t), y: yA + 15, "text-anchor": t === x0 && (compact || narrow) ? "start" : t === x1 && (compact || narrow) ? "end" : "middle", text: fmt(t, decimalsFor(ticks)) }));
    });
    g.appendChild(sv("line", { class: "ax", x1: L, x2: W - R, y1: yA, y2: yA }));
    g.appendChild(sv("line", { class: "zero", x1: sx(0), x2: sx(0), y1: top - 6, y2: yA }));
    // expected-direction cue drawn next to zero
    // placed on whichever side of zero has room, so it never leaves the chart
    var cue = expectCue(s.expected, sx(0), L, W - R, compact ? 64 : 120);
    if (cue) g.appendChild(sv("text", { class: "expect", x: cue.x, y: top - 8, "text-anchor": cue.anchor, text: cue.text }));
    if (!compact) g.appendChild(sv("text", { class: "lab--sub", x: (L + W - R) / 2, y: yA + 34, "text-anchor": "middle", text: s.unit || "" }));
    if (!compact && !narrow) g.appendChild(sv("text", { class: "val", x: W - R + 12, y: top - 6, text: "Estimate [95% CI]" }));
    rows.forEach(function (r, i) {
      var y = narrow ? top + i * rowH + rowH - 14 : top + i * rowH + rowH / 2;
      if (narrow) {
        if (r.primary) g.appendChild(sv("rect", { class: "row-hl", x: 0, y: top + i * rowH, width: W, height: rowH }));
        g.appendChild(sv("text", { class: "lab", x: 4, y: y - 28, text: clip(r.label, 46) }));
        g.appendChild(sv("text", { class: "lab--sub", x: 4, y: y - 14, text: fmt(r.e) + " [" + fmtCI(r.lo, r.hi) + "] · " + r.sub }));
      } else if (r.primary && !compact) g.appendChild(sv("rect", { class: "row-hl", x: 0, y: y - rowH / 2, width: W, height: rowH }));
      if (!compact && !narrow) {
        g.appendChild(sv("text", { class: "lab", x: 4, y: y - 2, text: clip(r.label, 36) }));
        g.appendChild(sv("text", { class: "lab--sub", x: 4, y: y + 12, text: r.sub }));
        g.appendChild(sv("text", { class: "val", x: W - R + 12, y: y + 4, text: fmt(r.e) + " [" + fmtCI(r.lo, r.hi) + "]" }));
      }
      if (isNum(r.lo) && isNum(r.hi)) g.appendChild(sv("line", { class: "ci", x1: sx(r.lo), x2: sx(r.hi), y1: y, y2: y }));
      if (isNum(r.e)) g.appendChild(sv("rect", { class: r.primary ? "est est--primary" : "est", x: sx(r.e) - 5, y: y - 5, width: 10, height: 10 }));
      else g.appendChild(sv("text", { class: "val", x: sx(0) + 8, y: y + 4, text: "not estimable" }));
    });
    if (loo) {
      var y2 = narrow ? top + rows.length * rowH + rowH - 14 : top + rows.length * rowH + rowH / 2;
      if (narrow) {
        g.appendChild(sv("text", { class: "lab", x: 4, y: y2 - 28, text: "Leave-one-" + looUnit(s) + "-out range (" + fmtInt(loo.n) + " fits)" }));
        g.appendChild(sv("text", { class: "lab--sub", x: 4, y: y2 - 14, text: fmt(loo.min) + " to " + fmt(loo.max) + " (point estimates, not an interval)" }));
      }
      g.appendChild(sv("rect", { class: "loo", x: sx(loo.min), y: y2 - 5, width: Math.max(1.5, sx(loo.max) - sx(loo.min)), height: 10 }));
      if (!compact && !narrow) {
        g.appendChild(sv("text", { class: "lab", x: 4, y: y2 - 2, text: "Leave-one-" + looUnit(s) + "-out" }));
        g.appendChild(sv("text", { class: "lab--sub", x: 4, y: y2 + 12, text: "range of " + fmtInt(loo.n) + " point estimates" }));
        g.appendChild(sv("text", { class: "val", x: W - R + 12, y: y2 + 4, text: fmt(loo.min) + " to " + fmt(loo.max) }));
      }
    }
    return g;
  }
  function clip(t, n) { t = String(t || ""); return t.length > n ? t.slice(0, n - 1) + "\u2026" : t; }

  /* ---------- data ---------- */

  var D;
  try {
    var raw = $("replicell-data").textContent;
    if (raw.indexOf("{{DATA}}") >= 0) throw new Error("This page has not been assembled with data yet.");
    D = JSON.parse(raw);
  } catch (e) {
    var b = $("load-error"); b.hidden = false; b.textContent = "The results could not be loaded. " + (e && e.message ? e.message : "");
    return;
  }
  var problems = validate(D);
  var studies = (D.studies || []).filter(function (s) { return s && validId(s.id); });
  if (problems.length) {
    var pb = $("load-error"); pb.hidden = false;
    pb.textContent = "Some study records did not match the expected format: " + problems.slice(0, 6).join("; ") + ".";
  }
  $("report-date").textContent = typeof D.date === "string" ? "Results as of " + D.date : "";
  function byId(id) { return studies.filter(function (s) { return s.id === id; })[0] || null; }

  /* ---------- overview ---------- */

  function vanderbiltNoteEl(s) {
    var x = vanderbiltNote(s);
    if (!x) return null;
    return el("p", { class: "note", "data-vanderbilt-note": s.id, text: "Note: the \u201c" + x.label + "\u201d sensitivity (" +
      sampleText({ paired: s.paired, n_case: x.n_case, n_control: x.n_control }) + ") has a 95% CI of " + fmtCI(x.ci_low, x.ci_high) +
      ", which includes zero. Restricted to that single source, the direction is not resolved." });
  }

  function renderHolm() {
    var host = $("holm"); clear(host);
    var h = holmPair(studies);
    if (!h) { host.hidden = true; return; }
    host.hidden = false;
    host.appendChild(el("h2", { id: "h-holm", text: "Prespecified multiplicity correction" }));
    host.appendChild(el("p", { class: "intro", "data-holm-family": "", text: holmFamilyText(h.studies, studies) }));
    if (!h.rows) {
      host.appendChild(el("p", { class: "notice", text: "Adjusted p-values cannot be shown: a raw p-value for one of these cases is missing, zero or out of range." }));
      return;
    }
    var tb = el("tbody");
    h.rows.forEach(function (r) {
      var st = byId(r.id);
      tb.appendChild(el("tr", { "data-holm-row": r.id }, [
        el("th", { scope: "row", text: st.short_title || st.title }),
        el("td", { text: st.unit || "—" }),
        el("td", { class: "num", text: fmt(st.estimate) + " [" + fmtCI(st.ci_low, st.ci_high) + "]" }),
        el("td", { class: "num", text: fmtPExact(r.raw) }),
        el("td", { class: "num", text: fmtPExact(r.adjusted) })
      ]));
    });
    host.appendChild(el("div", { class: "table-wrap" }, el("table", { class: "data", id: "holm-table" }, [
      el("caption", { text: "Raw and Holm-adjusted p-values (family of two)" }),
      el("thead", null, el("tr", null, ["Case", "Effect unit", "Estimate [nominal 95% CI]", "Raw p", "Holm-adjusted p"].map(function (t, i) {
        return el("th", { scope: "col", class: i > 1 ? "num" : null, text: t });
      }))),
      tb
    ])));
    host.appendChild(el("p", { class: "muted small", text: "Holm for two tests: the smaller p is doubled (capped at 1); the larger is the maximum of its raw p and the first adjusted value (capped at 1)." }));
  }

  function renderOverview() {
    var ol = $("cards"); clear(ol);
    ol.setAttribute("data-count", String(studies.length));
    if (!studies.length) { ol.appendChild(el("li", { class: "notice", text: "No cases are included in this build." })); return; }
    studies.forEach(function (s) {
      var v = verdict(s.expected, s.ci_low, s.ci_high);
      ol.appendChild(el("li", { class: "card", "data-study-card": s.id }, [
        el("p", { class: "card__meta", text: [s.tissue, s.cell_type, s.endpoint].filter(Boolean).join(" · ") }),
        el("h3", null, el("a", { href: "#study/" + s.id, "data-study-link": s.id, text: s.short_title || s.title })),
        el("p", { class: "card__q", text: s.question || "" }),
        el("div", null, [
          verdictBadge(v),
          el("figure", { class: "card__fig" }, forest(s, { compact: true })),
          el("p", { class: "card__est", text: fmt(s.estimate) + " " + (s.unit || "") + " (95% CI " + fmtCI(s.ci_low, s.ci_high) + "), " + sampleText(s) +
            (s.loo && isNum(s.loo.min) ? ". Grey bar: leave-one-out range." : ".") })
        ])
      ]));
    });
  }

  /* ---------- study panel ---------- */

  function evidenceSentence(s, v) {
    var dir = s.expected === "positive" ? "above" : "below";
    var base = "The original finding predicts an estimate " + dir + " zero. ";
    if (v === "support") return base + "The 95% CI lies entirely " + dir + " zero, so this check supports the expected direction.";
    if (v === "opposite") return base + "The 95% CI lies entirely on the other side of zero, so this check points opposite to the expected direction.";
    if (v === "inconclusive") return base + "The 95% CI includes zero, so this check cannot tell the direction apart from no difference. This is not evidence of no effect.";
    return base + "No complete interval is available.";
  }

  function link(href, text) { return href ? el("a", { href: href, rel: "noopener noreferrer", target: "_blank", text: text }) : text; }

  function studyPanel(s, forPrint) {
    var v = verdict(s.expected, s.ci_low, s.ci_high);
    var hid = (forPrint ? "p-" : "") + "h-" + s.id;
    var sec = el("article", { class: "study", "aria-labelledby": hid, "data-study": s.id });
    var tools = forPrint ? null : el("div", { class: "study__tools", role: "group", "aria-label": "Case export" }, [
      el("button", { type: "button", class: "btn", id: "dl-study", text: "Download this case (CSV)" }),
      el("a", { class: "btn", href: "#overview", text: "Back to all cases" })
    ]);
    sec.appendChild(el("header", { class: "study__head" }, [
      el("p", { class: "card__meta", text: [s.tissue, s.cell_type, s.endpoint].filter(Boolean).join(" · ") }),
      el("h2", { id: hid, tabindex: "-1", text: s.title }),
      el("p", { class: "study__question", text: s.question || "" }),
      verdictBadge(v), tools
    ]));

    var left = el("div", null, [
      el("h3", { text: "Evidence" }),
      el("p", { class: "evidence", text: evidenceSentence(s, v) }),
      vanderbiltNoteEl(s),
      el("figure", { class: "plot" }, [
        el("figcaption", null, el("p", { text: "Squares: estimates; lines: 95% confidence intervals; dashed line: zero; grey bar: range of leave-one-out point estimates (not an interval). Scale specific to this case, in " + (s.unit || "reported units") + "." })),
        el("div", { class: "forest-wide" }, forest(s, {})),
        el("div", { class: "forest-narrow" }, forest(s, { narrow: true }))
      ]),
      el("h3", { text: "Interpretation" }),
      el("p", { class: "prose", text: s.interpretation || "—" }),
      el("h3", { text: "Limitations" }),
      (s.limitations && s.limitations.length) ? el("ul", { class: "limits" }, s.limitations.map(function (l) { return el("li", { text: String(l) }); })) : el("p", { class: "muted", text: "None recorded." }),
      el("h3", { text: "Methods" }),
      el("p", { class: "prose", text: s.method || "—" })
    ]);

    var facts = el("dl", { class: "facts" });
    dlPair(facts, "Contrast", s.contrast || "—");
    dlPair(facts, "Estimate", fmt(s.estimate) + " " + (s.unit || ""));
    dlPair(facts, "95% CI", fmtCI(s.ci_low, s.ci_high));
    dlPair(facts, "p", fmtP(s.p_value));
    dlPair(facts, "Expected sign", s.expected === "positive" ? "Positive" : s.expected === "negative" ? "Negative" : "—");
    dlPair(facts, "Sample", sampleText(s) + (s.paired ? " (paired)" : ""));
    dlPair(facts, "Design", s.design || "—");
    if (s.loo && isNum(s.loo.min)) dlPair(facts, "Leave-one-out", fmt(s.loo.min) + " to " + fmt(s.loo.max) + " (" + looText(s) + ")");

    var prov = el("dl", { class: "facts" });
    dlPair(prov, "Original finding", link(safeHttps(s.source_url), s.source || "—"));
    dlPair(prov, "Test dataset", link(safeHttps(s.target_url), s.target || "—"));
    dlPair(prov, "Protocol SHA-256", el("span", { class: "hash", text: s.protocol_sha256 || "—" }));
    dlPair(prov, "Input SHA-256", el("span", { class: "hash", text: s.input_sha256 || "—" }));
    var detail = safeRelative(s.detail_file);
    if (detail) dlPair(prov, "Full study detail", el("a", { href: detail, "data-detail-link": s.id, text: "Open local detail report" }));

    var right = el("div", null, [el("h3", { text: "Key figures" }), facts, el("h3", { text: "Sources and provenance" }), prov]);
    sec.appendChild(el("div", { class: "study__grid" }, [left, right]));
    return sec;
  }

  /* ---------- routing ---------- */

  var nav = $("case-nav");
  studies.forEach(function (s) {
    nav.appendChild(el("li", null, el("a", { href: "#study/" + s.id, "data-nav": s.id, text: s.short_title || s.title })));
  });

  function route(focus) {
    var id = parseHash(location.hash);
    var s = id ? byId(id) : null;
    var view = $("study-view");
    document.body.classList.toggle("mode-study", !!s);
    document.body.classList.toggle("mode-overview", !s);
    Array.prototype.forEach.call(nav.querySelectorAll("a"), function (a) {
      if (a.dataset.nav === (s ? s.id : "overview")) a.setAttribute("aria-current", "page"); else a.removeAttribute("aria-current");
    });
    $("overview").hidden = !!s;
    view.hidden = !s;
    clear(view);
    if (s) {
      view.appendChild(studyPanel(s, false));
      $("dl-study").addEventListener("click", function () { download("replicell-" + s.id + ".csv", toCSV(studyRows(s), STUDY_COLS)); });
      document.title = (s.short_title || s.title) + " · Replicell";
      if (focus) { var h = view.querySelector("h2"); if (h) h.focus(); }
    } else {
      document.title = "Replicell: independent checks of published single-cell findings";
      if (focus && id) $("h-overview").focus();
    }
  }
  window.addEventListener("hashchange", function () { route(true); window.scrollTo(0, 0); });

  $("btn-print").addEventListener("click", function () { window.print(); });
  $("dl-all").addEventListener("click", function () { download("replicell-all-cases.csv", toCSV(allRows(studies), ALL_COLS)); });

  function renderPrintAll() {
    var host = $("print-all"); clear(host);
    studies.forEach(function (s) { host.appendChild(studyPanel(s, true)); });
  }

  try { renderOverview(); renderHolm(); renderPrintAll(); } catch (e) {
    var eb = $("load-error"); eb.hidden = false; eb.textContent = "Part of the report could not be drawn.";
    if (root.console) root.console.error(e);
  }
  $("h-overview").setAttribute("tabindex", "-1");
  if (location.hash && location.hash !== "#overview" && !byId(parseHash(location.hash))) {
    var nb = $("load-error"); nb.hidden = false; nb.textContent = "That case link does not match any case in this report; showing all cases.";
  }
  route(false);
})(typeof window !== "undefined" ? window : globalThis);
