/* Replicell workbench. Vanilla JS, no network, no innerHTML for data. */
(function (root) {
  "use strict";

  var ALPHA = 0.05;
  var SVGNS = "http://www.w3.org/2000/svg";

  /* ---------- pure helpers (exported for smoke tests) ---------- */

  function isNum(x) { return typeof x === "number" && isFinite(x); }

  function fmt(x, d) {
    if (!isNum(x)) return "—";
    var s = x.toFixed(d === undefined ? 3 : d);
    if (/^-0\.?0*$/.test(s)) s = s.slice(1);
    return s.replace(/^-/, "\u2212");
  }

  function fmtP(p) {
    if (!isNum(p)) return "—";
    if (p === 0) return "0";
    if (p < 0.001) {
      var e = p.toExponential(1).split("e");
      return e[0] + " \u00d7 10" + supNum(e[1]);
    }
    return p < 0.01 ? p.toFixed(4) : p.toFixed(3);
  }

  function supNum(exp) {
    var map = { "-": "\u207b", "+": "", "0": "\u2070", "1": "\u00b9", "2": "\u00b2", "3": "\u00b3",
      "4": "\u2074", "5": "\u2075", "6": "\u2076", "7": "\u2077", "8": "\u2078", "9": "\u2079" };
    return String(exp).split("").map(function (c) { return map[c] !== undefined ? map[c] : c; }).join("");
  }

  function fmtInt(x) { return isNum(x) ? Math.round(x).toLocaleString("en-US") : "—"; }

  function fmtCI(lo, hi, d) {
    if (!isNum(lo) || !isNum(hi)) return "—";
    return fmt(lo, d) + " to " + fmt(hi, d);
  }

  function isSig(q) { return isNum(q) && q < ALPHA; }

  /* Ticks that always span the data, at 1/2/5 steps. */
  function niceTicks(lo, hi, target) {
    if (!isNum(lo) || !isNum(hi)) return [];
    if (lo === hi) { lo -= 1; hi += 1; }
    var span = hi - lo, raw = span / (target || 5);
    var mag = Math.pow(10, Math.floor(Math.log10(raw)));
    var step = [1, 2, 5, 10].map(function (m) { return m * mag; }).filter(function (s) { return s >= raw; })[0];
    var start = Math.floor(lo / step) * step, end = Math.ceil(hi / step) * step, out = [];
    for (var v = start; v <= end + step / 2; v += step) out.push(+v.toFixed(10));
    return out;
  }

  /* RFC 4180 cell; strings that a spreadsheet would evaluate are prefixed. */
  function csvCell(v) {
    if (v === null || v === undefined) return "";
    if (typeof v === "number") return isFinite(v) ? String(v) : "";
    if (typeof v === "boolean") return v ? "TRUE" : "FALSE";
    var s = String(v);
    if (/^[=+\-@\t\r]/.test(s)) s = "'" + s;
    return /[",\r\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
  }

  function toCSV(rows, cols) {
    var lines = [cols.map(csvCell).join(",")];
    rows.forEach(function (r) { lines.push(cols.map(function (c) { return csvCell(r[c]); }).join(",")); });
    return lines.join("\r\n") + "\r\n";
  }

  function geneMatches(g, filter, query) {
    if (filter === "concordant" && !(g.testable && g.concordant === true)) return false;
    if (filter === "discordant" && !(g.testable && g.concordant === false)) return false;
    if (filter === "significant" && !isSig(g.fdr)) return false;
    if (query) {
      var q = query.trim().toLowerCase();
      if (q && String(g.gene).toLowerCase().indexOf(q) < 0 &&
          String(g.stable_ensg || "").toLowerCase().indexOf(q) < 0) return false;
    }
    return true;
  }

  function sortRows(rows, key, dir) {
    var m = dir === "descending" ? -1 : 1;
    return rows.slice().sort(function (a, b) {
      var x = a[key], y = b[key];
      var xn = x === null || x === undefined, yn = y === null || y === undefined;
      if (xn || yn) return xn === yn ? 0 : xn ? 1 : -1; // missing always last
      if (typeof x === "boolean") { x = x ? 1 : 0; y = y ? 1 : 0; }
      if (typeof x === "number") return (x - y) * m;
      return String(x).localeCompare(String(y), "en", { numeric: true }) * m;
    });
  }

  var ANALYSIS_LABELS = {
    primary_check: "Primary check",
    exact66: "Exact symbol matches only",
    bmi_ev1: "Adjusted for BMI (EV1 table)",
    bmi_h5ad: "Adjusted for BMI (H5AD metadata)",
    common_centers: "Centres contributing both groups",
    up_only: "Up-gene arm mean",
    down_only: "Down-gene arm mean"
  };
  function analysisLabel(a) { return ANALYSIS_LABELS[a] || String(a).replace(/_/g, " "); }
  function isArm(a) { return /^(up|down)_only$|(^|_)arm(_|$)/i.test(String(a)); }

  function bridgeStages(rows) {
    var seen = [], set = {};
    rows.forEach(function (r) { if (!set[r.stage]) { set[r.stage] = 1; seen.push(r.stage); } });
    return seen;
  }

  /* Shape check of the data contract. Returns list of problems (strings). */
  function validateData(d) {
    var p = [];
    if (!d || typeof d !== "object") return ["data is not an object"];
    if (!d.primary || typeof d.primary !== "object") p.push("primary missing");
    ["sensitivities", "genes", "five", "bridge", "versions"].forEach(function (k) {
      if (d[k] !== undefined && !Array.isArray(d[k])) p.push(k + " is not a list");
    });
    (d.genes || []).forEach(function (g, i) {
      if (!g || typeof g.gene !== "string") p.push("genes[" + i + "] has no gene symbol");
      else if (g.direction !== "up" && g.direction !== "down") p.push("genes[" + i + "] direction invalid");
    });
    if (d.figure !== undefined && d.figure !== null && typeof d.figure === "string" &&
        d.figure.indexOf("data:image/png;base64,") !== 0) p.push("figure is not a PNG data URI");
    return p;
  }

  var pure = { fmt: fmt, fmtP: fmtP, fmtCI: fmtCI, fmtInt: fmtInt, niceTicks: niceTicks, csvCell: csvCell,
    toCSV: toCSV, geneMatches: geneMatches, sortRows: sortRows, analysisLabel: analysisLabel, isArm: isArm,
    bridgeStages: bridgeStages, validateData: validateData, isSig: isSig };
  root.Replicell = pure;

  if (typeof document === "undefined") return;

  /* ---------- DOM helpers (text only) ---------- */

  function $(id) { return document.getElementById(id); }
  function el(tag, attrs, kids) {
    var n = document.createElement(tag);
    setAttrs(n, attrs);
    append(n, kids);
    return n;
  }
  function svg(tag, attrs, kids) {
    var n = document.createElementNS(SVGNS, tag);
    setAttrs(n, attrs);
    append(n, kids);
    return n;
  }
  function setAttrs(n, attrs) {
    if (!attrs) return;
    Object.keys(attrs).forEach(function (k) {
      var v = attrs[k];
      if (v === null || v === undefined || v === false) return;
      if (k === "text") n.textContent = v;
      else if (k === "class") n.setAttribute("class", v);
      else n.setAttribute(k, v === true ? "" : String(v));
    });
  }
  function append(n, kids) {
    if (kids === null || kids === undefined) return;
    (Array.isArray(kids) ? kids : [kids]).forEach(function (k) {
      if (k === null || k === undefined || k === false) return;
      n.appendChild(typeof k === "string" ? document.createTextNode(k) : k);
    });
  }
  function clear(n) { while (n.firstChild) n.removeChild(n.firstChild); }
  function sub2(base, s, rest) { return [base, el("sub", { text: s }), rest || ""]; }

  function arrow(dir) {
    var pts = dir === "up" ? "5,0 10,9 0,9" : "0,1 10,1 5,10";
    return svg("svg", { viewBox: "0 0 10 10", "aria-hidden": "true", focusable: "false" },
      svg("polygon", { points: pts, fill: "currentColor" }));
  }
  function dirLabel(dir) {
    return el("span", { class: "dir dir--" + dir }, [arrow(dir), dir === "up" ? "Up (+)" : "Down (\u2212)"]);
  }

  function download(name, text, type) {
    var blob = new Blob([text], { type: type || "text/csv;charset=utf-8" });
    var url = URL.createObjectURL(blob);
    var a = el("a", { href: url, download: name });
    document.body.appendChild(a); a.click(); a.remove();
    setTimeout(function () { URL.revokeObjectURL(url); }, 2000);
  }

  /* ---------- data ---------- */

  var D;
  try {
    var raw = $("replicell-data").textContent;
    if (raw.indexOf("{{DATA}}") >= 0) throw new Error("This page has not been assembled with data yet.");
    D = JSON.parse(raw);
  } catch (e) {
    var box = $("load-error");
    box.hidden = false;
    box.textContent = "The results could not be loaded. " + (e && e.message ? e.message : "");
    return;
  }
  var problems = validateData(D);
  if (problems.length) {
    var pb = $("load-error");
    pb.hidden = false;
    pb.textContent = "Some data did not match the expected format and may be missing: " + problems.slice(0, 5).join("; ") + ".";
  }
  D.sensitivities = (D.sensitivities || []).filter(function (s) { return s && s.analysis !== "loo"; });
  D.genes = (D.genes || []).filter(function (g) { return g && typeof g.gene === "string"; });
  D.five = D.five || []; D.bridge = D.bridge || []; D.versions = D.versions || [];
  var P = D.primary || {};
  var cohort = D.cohort || {};
  var nGenes = D.genes.length;
  var nUp = D.genes.filter(function (g) { return g.direction === "up"; }).length;
  var nDown = nGenes - nUp;

  /* ---------- navigation / views ---------- */

  var views = Array.prototype.slice.call(document.querySelectorAll(".view"));
  var navLinks = Array.prototype.slice.call(document.querySelectorAll("#nav-list a"));
  var showAll = $("show-all");

  function showView(id, focus) {
    if (!views.some(function (v) { return v.id === id; })) id = "outcome";
    var all = showAll.checked;
    document.body.classList.toggle("show-all", all);
    views.forEach(function (v) { v.hidden = !all && v.id !== id; });
    navLinks.forEach(function (a) { a.setAttribute("aria-current", a.dataset.view === id ? "true" : "false"); });
    if (all) { var t = $(id); if (t && focus) t.scrollIntoView(); }
    if (focus) { var h = $(id).querySelector("h2"); h.setAttribute("tabindex", "-1"); h.focus({ preventScroll: all }); }
  }
  navLinks.forEach(function (a) {
    a.addEventListener("click", function (e) {
      e.preventDefault();
      try { history.replaceState(null, "", "#" + a.dataset.view); } catch (_) { /* file:// may refuse */ }
      showView(a.dataset.view, true);
    });
  });
  showAll.addEventListener("change", function () { showView(currentView(), false); });
  function currentView() { var h = (location.hash || "").slice(1); return h || "outcome"; }
  window.addEventListener("hashchange", function () { showView(currentView(), true); });

  var printState = null;
  window.addEventListener("beforeprint", function () {
    printState = views.map(function (v) { return v.hidden; });
    views.forEach(function (v) { v.hidden = false; });
  });
  window.addEventListener("afterprint", function () {
    if (printState) views.forEach(function (v, i) { v.hidden = printState[i]; });
    printState = null;
  });
  $("btn-print").addEventListener("click", function () { window.print(); });

  /* ---------- outcome ---------- */

  function renderOutcome() {
    var v = $("verdict");
    var est = P.estimate, lo = P.ci_low, hi = P.ci_high;
    var dirWord = isNum(est) ? (est > 0 ? "higher" : est < 0 ? "lower" : "no different") : null;
    var excl = isNum(lo) && isNum(hi) ? (lo > 0 || hi < 0) : null;
    var parts = [];
    if (dirWord) {
      parts.push("The partial signed score was " + dirWord + " in T2D than in ND donors (difference " + fmt(est) +
        ", 95% CI " + fmtCI(lo, hi) + ").");
      parts.push(excl === true ? " The interval excludes zero." : excl === false ? " The interval includes zero." : "");
    } else {
      parts.push("The primary estimate is not available in this build.");
    }
    if (P.conclusion) parts.push(" Recorded conclusion: " + P.conclusion + ".");
    v.textContent = parts.join("");

    var kf = $("keyfig"); clear(kf);
    var rows = [
      ["Estimate (T2D − ND)", fmt(est)],
      ["95% CI", fmtCI(lo, hi)],
      ["Standard error", fmt(P.se)],
      ["p (df " + fmtInt(P.df) + ")", fmtP(P.p_value)],
      ["Genes mapped", fmtInt(P.n_genes_mapped) + " of " + fmtInt(P.n_genes_source) + (P.partial_proxy ? " (partial proxy)" : "")],
      ["Donors ND / T2D", fmtInt(cohort.nd) + " / " + fmtInt(cohort.t2d)]
    ];
    var loo = D.loo;
    if (loo && isNum(loo.min)) rows.push(["Leave-one-out range", fmt(loo.min) + " to " + fmt(loo.max) +
      (isNum(loo.n) ? " (" + fmtInt(loo.positive) + "/" + fmtInt(loo.n) + " positive)" : "")]);
    rows.forEach(function (r) { kf.appendChild(el("dt", { text: r[0] })); kf.appendChild(el("dd", { text: r[1] })); });

    var main = [{ label: "Primary estimate", sub: "pre-specified", e: est, lo: lo, hi: hi, primary: true }];
    var arms = [];
    D.sensitivities.forEach(function (s) {
      var row = { label: analysisLabel(s.analysis), sub: "ND " + fmtInt(s.n_nd) + " / T2D " + fmtInt(s.n_t2d) +
        (s.status && s.status !== "ok" ? " · " + s.status : ""), e: s.estimate, lo: s.ci_low, hi: s.ci_high };
      (isArm(s.analysis) ? arms : main).push(row);
    });
    var looRow = loo && isNum(loo.min) && isNum(loo.max) ? { min: loo.min, max: loo.max, n: loo.n } : null;
    forest($("forest-main"), main, looRow, "Score contrast, T2D − ND");
    if (arms.length) forest($("forest-arms"), arms, null, "Arm mean difference, T2D − ND");
    else $("forest-arms").closest("figure").hidden = true;

    var tb = document.querySelector("#sens-table tbody"); clear(tb);
    D.sensitivities.forEach(function (s) {
      tb.appendChild(el("tr", null, [
        el("th", { scope: "row", text: analysisLabel(s.analysis) + (isArm(s.analysis) ? " (component)" : "") }),
        el("td", { text: s.status || "—" }),
        el("td", { class: "num", text: fmtInt(s.n_nd) + " / " + fmtInt(s.n_t2d) }),
        el("td", { class: "num", text: fmt(s.estimate) }),
        el("td", { class: "num", text: fmt(s.se) }),
        el("td", { class: "num", text: fmtCI(s.ci_low, s.ci_high) }),
        el("td", { class: "num", text: fmtInt(s.df) }),
        el("td", { class: "num", text: fmtP(s.p_value) }),
        el("td", { text: s.conclusion || "—" })
      ]));
    });
  }

  /* Forest plot: linear scale, always includes zero and every CI end. */
  function forest(host, rows, looRow, axisLabel) {
    clear(host);
    var vals = [0];
    rows.forEach(function (r) { [r.e, r.lo, r.hi].forEach(function (x) { if (isNum(x)) vals.push(x); }); });
    if (looRow) vals.push(looRow.min, looRow.max);
    var ticks = niceTicks(Math.min.apply(null, vals), Math.max.apply(null, vals), 6);
    var W = 760, L = 250, R = 150, rowH = 34, top = 10;
    var nRows = rows.length + (looRow ? 1 : 0);
    var H = top + nRows * rowH + 46;
    var x0 = ticks[0], x1 = ticks[ticks.length - 1];
    var sx = function (x) { return L + (x - x0) / (x1 - x0) * (W - L - R); };
    var titleId = host.id + "-t", descId = host.id + "-d";
    var desc = rows.map(function (r) { return r.label + ": " + fmt(r.e) + " (95% CI " + fmtCI(r.lo, r.hi) + ")"; }).join("; ") +
      (looRow ? "; leave-one-out point estimates " + fmt(looRow.min) + " to " + fmt(looRow.max) : "");
    var s = svg("svg", { viewBox: "0 0 " + W + " " + H, role: "img", "aria-labelledby": titleId + " " + descId },
      [svg("title", { id: titleId, text: axisLabel }), svg("desc", { id: descId, text: desc })]);
    var yAxis = top + nRows * rowH;
    ticks.forEach(function (t) {
      s.appendChild(svg("line", { class: "grid", x1: sx(t), x2: sx(t), y1: top, y2: yAxis }));
      s.appendChild(svg("line", { class: "ax", x1: sx(t), x2: sx(t), y1: yAxis, y2: yAxis + 4 }));
      s.appendChild(svg("text", { class: "tick", x: sx(t), y: yAxis + 17, "text-anchor": "middle", text: fmt(t, decimalsFor(ticks)) }));
    });
    s.appendChild(svg("line", { class: "ax", x1: L, x2: W - R, y1: yAxis, y2: yAxis }));
    s.appendChild(svg("text", { class: "lab--sub", x: (L + W - R) / 2, y: yAxis + 36, "text-anchor": "middle", text: axisLabel }));
    s.appendChild(svg("line", { class: "zero", x1: sx(0), x2: sx(0), y1: top - 4, y2: yAxis }));
    s.appendChild(svg("text", { class: "val", x: W - R + 12, y: top - 0, text: "Estimate [95% CI]" }));

    rows.forEach(function (r, i) {
      var y = top + i * rowH + rowH / 2 + 4;
      if (r.primary) s.appendChild(svg("rect", { class: "row-hl", x: 0, y: y - rowH / 2, width: W, height: rowH }));
      s.appendChild(svg("text", { class: "lab", x: 0, y: y - 2, text: r.label }));
      s.appendChild(svg("text", { class: "lab--sub", x: 0, y: y + 12, text: r.sub || "" }));
      if (isNum(r.lo) && isNum(r.hi)) s.appendChild(svg("line", { class: "ci", x1: sx(r.lo), x2: sx(r.hi), y1: y, y2: y }));
      if (isNum(r.e)) s.appendChild(svg("rect", { class: r.primary ? "est est--primary" : "est", x: sx(r.e) - 5, y: y - 5, width: 10, height: 10 }));
      else s.appendChild(svg("text", { class: "val", x: sx(0) + 8, y: y + 4, text: "not estimable" }));
      s.appendChild(svg("text", { class: "val", x: W - R + 12, y: y + 4, text: fmt(r.e) + " [" + fmtCI(r.lo, r.hi) + "]" }));
    });
    if (looRow) {
      var y2 = top + rows.length * rowH + rowH / 2 + 4;
      s.appendChild(svg("text", { class: "lab", x: 0, y: y2 - 2, text: "Leave-one-donor-out" }));
      s.appendChild(svg("text", { class: "lab--sub", x: 0, y: y2 + 12, text: "range of " + fmtInt(looRow.n) + " point estimates" }));
      s.appendChild(svg("rect", { class: "loo", x: sx(looRow.min), y: y2 - 6, width: Math.max(1, sx(looRow.max) - sx(looRow.min)), height: 12 }));
      s.appendChild(svg("text", { class: "val", x: W - R + 12, y: y2 + 4, text: fmt(looRow.min) + " to " + fmt(looRow.max) }));
    }
    host.appendChild(s);
  }
  function decimalsFor(ticks) {
    var step = ticks.length > 1 ? Math.abs(ticks[1] - ticks[0]) : 1;
    return step >= 1 ? 0 : step >= 0.1 ? 1 : 2;
  }

  /* ---------- cohort ---------- */

  function renderCohort() {
    var host = $("cohort-bars"); clear(host);
    var nd = cohort.nd, t2d = cohort.t2d, pd = cohort.pd;
    var maxN = Math.max(nd || 0, t2d || 0, pd || 0, 1);
    [["Non-diabetic (ND)", nd, false], ["Type 2 diabetes (T2D)", t2d, false], ["Prediabetes, excluded", pd, true]].forEach(function (r) {
      if (!isNum(r[1])) return;
      var bar = el("div", { class: "cohort__bar" + (r[2] ? " cohort__bar--excl" : ""), "aria-hidden": "true" }, el("span"));
      bar.firstChild.style.width = (r[1] / maxN * 100).toFixed(1) + "%";
      host.appendChild(el("div", { class: "cohort__row" }, [el("span", { text: r[0] }), bar, el("strong", { class: "num", text: fmtInt(r[1]) + " donors" })]));
    });
    var f = $("cohort-facts"); clear(f);
    var cellShare = isNum(cohort.cells) && isNum(cohort.total_cells) && cohort.total_cells > 0
      ? " (" + (cohort.cells / cohort.total_cells * 100).toFixed(1) + "% of " + fmtInt(cohort.total_cells) + ")" : "";
    [["β cells analysed", fmtInt(cohort.cells) + cellShare],
     ["Unit of analysis", "Donor (pseudobulk)"],
     ["Signature genes", fmtInt(nGenes) + " mapped (" + nUp + " up, " + nDown + " down) of " + fmtInt(P.n_genes_source)],
     ["Design", "Retrospective, observational"]].forEach(function (r) {
      f.appendChild(el("dt", { text: r[0] })); f.appendChild(el("dd", { text: r[1] }));
    });
    $("lim-proxy").textContent = "The score uses " + fmtInt(P.n_genes_mapped) + " of " + fmtInt(P.n_genes_source) +
      " source genes (" + nUp + " up, " + nDown + " down), so it approximates the published signature rather than reproducing it.";
    $("lim-pd").textContent = isNum(pd) ? pd + " prediabetic donors were excluded by design; results say nothing about prediabetes." :
      "Prediabetic donors were excluded by design.";
  }

  /* ---------- genes ---------- */

  var gState = { filter: "all", query: "", key: "fdr", dir: "ascending", selected: null };

  function renderGenesIntro() {
    var tested = D.genes.filter(function (g) { return g.testable; }).length;
    var same = D.genes.filter(function (g) { return g.testable && g.concordant === true; }).length;
    var sameSig = D.genes.filter(function (g) { return g.testable && g.concordant === true && isSig(g.fdr); }).length;
    $("genes-intro").textContent = "Secondary, gene-wise results. " + same + " of " + tested +
      " testable genes moved in the expected direction; " + sameSig + " of these also had FDR < 0.05. " +
      "FDR is Benjamini–Hochberg over the " + tested + " testable mapped genes only, not the whole transcriptome. " +
      "Non-significance is not evidence of no effect.";
  }

  function signTag(g) {
    if (!g.testable) return el("span", { class: "tag tag--na", text: "Not testable" });
    return g.concordant ? el("span", { class: "tag tag--ok", text: "As expected" }) :
      el("span", { class: "tag tag--bad", text: "Opposite" });
  }

  function geneRow(g, interactive) {
    var tr = el("tr", interactive ? { tabindex: "0", "aria-selected": gState.selected === g.gene ? "true" : "false", "data-gene": g.gene } : null, [
      el("th", { scope: "row", class: "gene", text: g.gene }),
      el("td", null, dirLabel(g.direction)),
      el("td", { class: "num", text: fmt(g.log2fc, 2) }),
      el("td", { class: "num", text: fmtP(g.p_value) }),
      el("td", { class: "num", text: fmtP(g.fdr) }),
      el("td", null, signTag(g))
    ]);
    return tr;
  }

  function renderGeneTable() {
    var rows = sortRows(D.genes.filter(function (g) { return geneMatches(g, gState.filter, gState.query); }), gState.key, gState.dir);
    var tb = document.querySelector("#gene-table tbody"); clear(tb);
    rows.forEach(function (g) { tb.appendChild(geneRow(g, true)); });
    $("gene-empty").hidden = rows.length > 0;
    $("gene-count").textContent = "Showing " + rows.length + " of " + nGenes + " genes.";
    document.querySelectorAll("#gene-table thead th").forEach(function (th) {
      var b = th.querySelector("button");
      th.setAttribute("aria-sort", b && b.dataset.sort === gState.key ? gState.dir : "none");
    });
  }

  function selectGene(name) {
    gState.selected = name;
    document.querySelectorAll("#gene-table tbody tr").forEach(function (tr) {
      tr.setAttribute("aria-selected", tr.dataset.gene === name ? "true" : "false");
    });
    var g = D.genes.filter(function (x) { return x.gene === name; })[0];
    var box = $("gene-detail"); clear(box);
    box.appendChild(el("h3", { id: "gene-detail-h", text: g ? g.gene : "Gene details" }));
    if (!g) return;
    var tested = D.genes.filter(function (x) { return x.testable; }).length;
    var exp = g.direction === "up" ? "Higher in T2D (positive log₂FC)" : "Lower in T2D (negative log₂FC)";
    var obsSign = isNum(g.log2fc) ? (g.log2fc > 0 ? "positive" : g.log2fc < 0 ? "negative" : "zero") : "not available";
    var dl = el("dl");
    [["Ensembl", g.stable_ensg || "—"],
     ["Expected", exp],
     ["Observed log₂FC", fmt(g.log2fc, 3) + " (" + obsSign + ")"],
     ["p", fmtP(g.p_value)],
     ["FDR", fmtP(g.fdr) + " (BH over " + tested + " genes)"],
     ["Agreement", !g.testable ? "Not testable" : g.concordant ? "Same sign as expected" : "Opposite sign"]
    ].forEach(function (r) { dl.appendChild(el("dt", { text: r[0] })); dl.appendChild(el("dd", { text: r[1] })); });
    box.appendChild(dl);
    var inFive = D.five.some(function (f) { return f.gene === g.gene; });
    if (inFive) box.appendChild(el("p", { text: "One of the five reversed genes; see that section for the source and refit values." }));
    var br = D.bridge.filter(function (b) { return b.gene === g.gene; });
    if (br.length) {
      var btn = el("button", { type: "button", class: "btn", text: "Show in bridge" });
      btn.addEventListener("click", function () { $("bridge-gene").value = g.gene; renderBridgePlot(); goTo("bridge"); });
      box.appendChild(btn);
    }
  }

  function goTo(id) {
    try { history.replaceState(null, "", "#" + id); } catch (_) { /* ignore */ }
    showView(id, true);
  }

  function bindGenes() {
    $("gene-search").addEventListener("input", function (e) { gState.query = e.target.value; renderGeneTable(); });
    radioGroup($("gene-filter"), "filter", function (v) { gState.filter = v; renderGeneTable(); });
    document.querySelectorAll("#gene-table thead button").forEach(function (b) {
      b.addEventListener("click", function () {
        var k = b.dataset.sort;
        gState.dir = gState.key === k && gState.dir === "ascending" ? "descending" : "ascending";
        gState.key = k; renderGeneTable();
      });
    });
    var tb = document.querySelector("#gene-table tbody");
    tb.addEventListener("click", function (e) { var tr = e.target.closest("tr"); if (tr) selectGene(tr.dataset.gene); });
    tb.addEventListener("keydown", function (e) {
      var tr = e.target.closest("tr"); if (!tr) return;
      if (e.key === "Enter" || e.key === " ") { e.preventDefault(); selectGene(tr.dataset.gene); }
      else if (e.key === "ArrowDown" && tr.nextElementSibling) { e.preventDefault(); tr.nextElementSibling.focus(); }
      else if (e.key === "ArrowUp" && tr.previousElementSibling) { e.preventDefault(); tr.previousElementSibling.focus(); }
    });
    $("dl-genes").addEventListener("click", function () {
      var rows = D.genes.map(function (g) {
        return { gene: g.gene, stable_ensg: g.stable_ensg, expected_direction: g.direction, expected_sign: g.direction === "up" ? 1 : -1,
          log2fc: g.log2fc, p_value: g.p_value, fdr_bh_78: g.fdr, concordant: g.concordant, testable: g.testable };
      });
      download("replicell-78-genes.csv", toCSV(rows, ["gene", "stable_ensg", "expected_direction", "expected_sign", "log2fc", "p_value", "fdr_bh_78", "concordant", "testable"]));
    });

    // Print: full table, FDR order, independent of filters.
    var t = el("table", { class: "data" }, [
      el("caption", { text: "All " + nGenes + " mapped genes, by FDR" }),
      el("thead", null, el("tr", null, ["Gene", "Expected", "log₂FC", "p", "FDR", "Sign"].map(function (h) { return el("th", { scope: "col", text: h }); }))),
      el("tbody", null, sortRows(D.genes, "fdr", "ascending").map(function (g) { return geneRow(g, false); }))
    ]);
    $("genes-print").appendChild(t);
  }

  function radioGroup(group, attr, onChange) {
    var btns = Array.prototype.slice.call(group.querySelectorAll("[role=radio]"));
    function set(b, focus) {
      btns.forEach(function (x) { x.setAttribute("aria-checked", x === b ? "true" : "false"); x.tabIndex = x === b ? 0 : -1; });
      if (focus) b.focus();
      onChange(b.dataset[attr]);
    }
    btns.forEach(function (b, i) {
      b.tabIndex = b.getAttribute("aria-checked") === "true" ? 0 : -1;
      b.addEventListener("click", function () { set(b, false); });
      b.addEventListener("keydown", function (e) {
        var d = e.key === "ArrowRight" || e.key === "ArrowDown" ? 1 : e.key === "ArrowLeft" || e.key === "ArrowUp" ? -1 : 0;
        if (d) { e.preventDefault(); set(btns[(i + d + btns.length) % btns.length], true); }
      });
    });
  }

  /* ---------- five genes ---------- */

  var FIVE_SERIES = [
    { key: "source_log2fc", q: null, label: "Source table", shape: "diamond", color: "#141b2d" },
    { key: "replicell_log2fc", q: "replicell_fdr", label: "Replicell (BH over mapped genes)", shape: "circle", color: "#8a3b12" },
    { key: "refit_log2fc", q: "refit_fdr", label: "Fig. 2A refit (BH over all tested)", shape: "square", color: "#1f6c9e" }
  ];

  function marker(shape, x, y, r, color, filled) {
    var a = { fill: filled ? color : "#fffdf8", stroke: color, "stroke-width": 1.6 };
    if (shape === "circle") return svg("circle", Object.assign({ cx: x, cy: y, r: r }, a));
    if (shape === "square") return svg("rect", Object.assign({ x: x - r, y: y - r, width: 2 * r, height: 2 * r }, a));
    return svg("polygon", Object.assign({ points: [x, y - r - 1, x + r + 1, y, x, y + r + 1, x - r - 1, y].join(" ") }, a));
  }

  function renderFive() {
    var refitTested = null; // refit family size is not part of the five-gene contract
    var tested = D.genes.filter(function (g) { return g.testable; }).length;
    $("five-fam-r").textContent = "BH over " + tested;
    $("five-fam-f").textContent = refitTested ? "BH over " + fmtInt(refitTested) : "BH over all tested";
    $("five-caption").textContent = "Points share one linear scale that includes zero. Filled marks: q < 0.05 within that column's BH family (" +
      tested + " mapped genes for Replicell" + (refitTested ? ", " + fmtInt(refitTested) + " tested genes for the refit" : "") +
      "). The source value has no q in this build. q values from different families are not directly comparable.";
    var lg = $("five-legend"); clear(lg);
    FIVE_SERIES.forEach(function (s) {
      lg.appendChild(el("span", null, [svg("svg", { viewBox: "0 0 14 14", "aria-hidden": "true" }, marker(s.shape, 7, 7, 4.5, s.color, true)), s.label]));
    });

    var host = $("five-plot"); clear(host);
    var rows = D.five;
    if (!rows.length) { host.appendChild(el("p", { class: "muted", text: "No five-gene comparison in this build." })); return; }
    var vals = [0];
    rows.forEach(function (r) { FIVE_SERIES.forEach(function (s) { if (isNum(r[s.key])) vals.push(r[s.key]); }); });
    var ticks = niceTicks(Math.min.apply(null, vals), Math.max.apply(null, vals), 6);
    var W = 760, L = 110, R = 30, rowH = 40, top = 8, H = top + rows.length * rowH + 44;
    var x0 = ticks[0], x1 = ticks[ticks.length - 1];
    var sx = function (x) { return L + (x - x0) / (x1 - x0) * (W - L - R); };
    var desc = rows.map(function (r) {
      return r.gene + ": " + FIVE_SERIES.map(function (s) { return s.label + " " + fmt(r[s.key], 2) + (s.q ? ", q " + fmtP(r[s.q]) : ""); }).join("; ");
    }).join(". ");
    var s = svg("svg", { viewBox: "0 0 " + W + " " + H, role: "img", "aria-labelledby": "five-t five-d" },
      [svg("title", { id: "five-t", text: "Signed log2 fold change for five reversed genes" }), svg("desc", { id: "five-d", text: desc })]);
    var yA = top + rows.length * rowH;
    ticks.forEach(function (t) {
      s.appendChild(svg("line", { class: "grid", x1: sx(t), x2: sx(t), y1: top, y2: yA }));
      s.appendChild(svg("text", { class: "tick", x: sx(t), y: yA + 17, "text-anchor": "middle", text: fmt(t, decimalsFor(ticks)) }));
    });
    s.appendChild(svg("line", { class: "ax", x1: L, x2: W - R, y1: yA, y2: yA }));
    s.appendChild(svg("line", { class: "zero", x1: sx(0), x2: sx(0), y1: top, y2: yA }));
    s.appendChild(svg("text", { class: "lab--sub", x: (L + W - R) / 2, y: yA + 36, "text-anchor": "middle", text: "log2 fold change, T2D vs ND (negative = lower in T2D)" }));
    rows.forEach(function (r, i) {
      var yc = top + i * rowH + rowH / 2;
      s.appendChild(svg("text", { class: "lab", x: 0, y: yc + 4, "font-weight": "600", text: r.gene }));
      FIVE_SERIES.forEach(function (ser, j) {
        var v = r[ser.key]; if (!isNum(v)) return;
        var y = yc + (j - 1) * 10;
        var filled = ser.q ? isSig(r[ser.q]) : true;
        s.appendChild(svg("line", { x1: sx(0), x2: sx(v), y1: y, y2: y, stroke: ser.color, "stroke-width": 1, opacity: 0.45 }));
        s.appendChild(marker(ser.shape, sx(v), y, 4, ser.color, filled));
      });
    });
    host.appendChild(s);

    var tb = document.querySelector("#five-table tbody"); clear(tb);
    rows.forEach(function (r) {
      tb.appendChild(el("tr", null, [
        el("th", { scope: "row", class: "gene", text: r.gene }),
        el("td", { class: "num", text: fmt(r.source_log2fc, 3) }),
        el("td", { class: "num", text: fmt(r.replicell_log2fc, 3) }),
        el("td", { class: "num", text: fmtP(r.replicell_fdr) }),
        el("td", { class: "num", text: fmt(r.refit_log2fc, 3) }),
        el("td", { class: "num", text: fmtP(r.refit_fdr) })
      ]));
    });
  }

  /* ---------- bridge ---------- */

  var stages = [];

  function renderBridge() {
    if (!D.bridge.length) { $("bridge-empty").hidden = false; $("bridge-body").hidden = true; return; }
    stages = bridgeStages(D.bridge);
    var genes = []; var seen = {};
    D.bridge.forEach(function (b) { if (!seen[b.gene]) { seen[b.gene] = 1; genes.push(b.gene); } });
    genes.sort(function (a, b) { return a.localeCompare(b, "en", { numeric: true }); });
    var gs = $("bridge-gene"), ss = $("bridge-stage");
    genes.forEach(function (g) { gs.appendChild(el("option", { value: g, text: g })); });
    stages.forEach(function (st, i) { ss.appendChild(el("option", { value: st, text: (i + 1) + ". " + st })); });
    var firstFive = D.five.length && seen[D.five[0].gene] ? D.five[0].gene : genes[0];
    gs.value = firstFive; ss.value = stages[stages.length - 1];
    gs.addEventListener("change", renderBridgePlot);
    ss.addEventListener("change", renderBridgeTable);
    $("dl-bridge").addEventListener("click", function () {
      download("replicell-bridge.csv", toCSV(D.bridge, ["stage", "gene", "log2fc", "p_value", "fdr_full", "fdr_78", "n_tested", "change"]));
    });
    renderBridgePlot(); renderBridgeTable(); renderBridgePrint();
  }

  function renderBridgePlot() {
    var gene = $("bridge-gene").value;
    var rows = stages.map(function (st) { return D.bridge.filter(function (b) { return b.stage === st && b.gene === gene; })[0] || null; });
    $("bridge-plot-h").textContent = gene + ": log₂FC across stages";
    var host = $("bridge-plot"); clear(host);
    var vals = [0];
    rows.forEach(function (r) { if (r && isNum(r.log2fc)) vals.push(r.log2fc); });
    var ticks = niceTicks(Math.min.apply(null, vals), Math.max.apply(null, vals), 5);
    var W = 760, L = 60, R = 20, top = 14, ph = 200, H = top + ph + 30 + stages.length * 0 + 60;
    var y0 = ticks[0], y1 = ticks[ticks.length - 1];
    var n = stages.length;
    var inset = Math.min(110, (W - L - R) / (2 * Math.max(n, 1)));
    var sx = function (i) { return L + inset + (n === 1 ? 0.5 : i / (n - 1)) * (W - L - R - 2 * inset); };
    var sy = function (v) { return top + ph - (v - y0) / (y1 - y0) * ph; };
    var desc = stages.map(function (st, i) {
      var r = rows[i]; return st + ": " + (r ? fmt(r.log2fc, 3) + ", FDR all " + fmtP(r.fdr_full) + ", FDR 78 " + fmtP(r.fdr_78) : "not tested");
    }).join("; ");
    var s = svg("svg", { viewBox: "0 0 " + W + " " + H, role: "img", "aria-labelledby": "br-t br-d" },
      [svg("title", { id: "br-t", text: gene + " log2 fold change by stage" }), svg("desc", { id: "br-d", text: desc })]);
    ticks.forEach(function (t) {
      s.appendChild(svg("line", { class: "grid", x1: L, x2: W - R, y1: sy(t), y2: sy(t) }));
      s.appendChild(svg("text", { class: "tick", x: L - 8, y: sy(t) + 4, "text-anchor": "end", text: fmt(t, decimalsFor(ticks)) }));
    });
    s.appendChild(svg("line", { class: "zero", x1: L, x2: W - R, y1: sy(0), y2: sy(0) }));
    s.appendChild(svg("line", { class: "ax", x1: L, x2: L, y1: top, y2: top + ph }));
    s.appendChild(svg("text", { class: "lab--sub", x: 14, y: top + ph / 2, transform: "rotate(-90 14 " + (top + ph / 2) + ")", "text-anchor": "middle", text: "log2FC" }));
    // connect only consecutive observed stages; gaps stay visible
    for (var i = 1; i < n; i++) {
      var a = rows[i - 1], b = rows[i];
      if (a && b && isNum(a.log2fc) && isNum(b.log2fc)) {
        s.appendChild(svg("line", { x1: sx(i - 1), y1: sy(a.log2fc), x2: sx(i), y2: sy(b.log2fc), stroke: "#5b6275", "stroke-width": 1.2 }));
      }
    }
    rows.forEach(function (r, k) {
      var x = sx(k);
      s.appendChild(svg("text", { class: "tick", x: x, y: top + ph + 18, "text-anchor": "middle", text: String(k + 1) }));
      wrapLabel(s, stages[k], x, top + ph + 34, W / Math.max(n, 1) - 8);
      if (!r || !isNum(r.log2fc)) {
        s.appendChild(svg("text", { class: "tick", x: x, y: sy(0) - 8, "text-anchor": "middle", text: "not tested" }));
        return;
      }
      var full = isSig(r.fdr_full), only78 = !full && isSig(r.fdr_78);
      var col = r.log2fc >= 0 ? "#6a2a7e" : "#1f6c9e";
      s.appendChild(svg("circle", { cx: x, cy: sy(r.log2fc), r: 6, fill: full ? col : "#fffdf8", stroke: col, "stroke-width": only78 ? 3.5 : 1.6 }));
      if (only78) s.appendChild(svg("circle", { cx: x, cy: sy(r.log2fc), r: 2, fill: col }));
    });
    host.appendChild(s);
  }

  function wrapLabel(s, text, x, y, maxW) {
    var words = String(text).split(/\s+/), line = "", lines = [], maxChars = Math.max(6, Math.floor(maxW / 6.2));
    words.forEach(function (w) {
      if ((line + " " + w).trim().length > maxChars && line) { lines.push(line); line = w; } else line = (line + " " + w).trim();
    });
    if (line) lines.push(line);
    lines.slice(0, 3).forEach(function (l, i) {
      s.appendChild(svg("text", { class: "lab--sub", x: x, y: y + i * 13, "text-anchor": "middle", text: l }));
    });
  }

  function bridgeRow(r) {
    return el("tr", null, [
      el("th", { scope: "row", class: "gene", text: r.gene }),
      el("td", { class: "num", text: fmt(r.log2fc, 3) }),
      el("td", { class: "num", text: fmtP(r.p_value) }),
      el("td", { class: "num", text: fmtP(r.fdr_full) }),
      el("td", { class: "num", text: fmtP(r.fdr_78) }),
      el("td", { class: "num", text: fmtInt(r.n_tested) }),
      el("td", { text: r.change === null || r.change === undefined ? "—" : String(r.change) })
    ]);
  }

  function renderBridgeTable() {
    var st = $("bridge-stage").value;
    $("bridge-table-cap").textContent = "Genes at stage: " + st;
    var tb = document.querySelector("#bridge-table tbody"); clear(tb);
    sortRows(D.bridge.filter(function (b) { return b.stage === st; }), "gene", "ascending").forEach(function (r) { tb.appendChild(bridgeRow(r)); });
  }

  function renderBridgePrint() {
    var wrap = el("div", { class: "print-only" });
    stages.forEach(function (st, i) {
      wrap.appendChild(el("table", { class: "data" }, [
        el("caption", { text: "Stage " + (i + 1) + ": " + st }),
        el("thead", null, el("tr", null, ["Gene", "log₂FC", "p", "FDR, all tested", "FDR, 78 only", "Genes tested", "Change"].map(function (h) { return el("th", { scope: "col", text: h }); }))),
        el("tbody", null, sortRows(D.bridge.filter(function (b) { return b.stage === st; }), "gene", "ascending").map(bridgeRow))
      ]));
    });
    $("bridge-body").appendChild(wrap);
  }

  /* ---------- figure ---------- */

  function renderFigure() {
    var img = $("fig-img"), frame = $("figframe"), dl = $("dl-figure");
    var ok = typeof D.figure === "string" && D.figure.indexOf("data:image/png;base64,") === 0;
    if (!ok) {
      frame.hidden = true; $("fig-missing").hidden = false;
      dl.setAttribute("aria-disabled", "true"); dl.removeAttribute("href");
      $("fig-zoom").hidden = true; return;
    }
    img.alt = "Volcano plot: log2 fold change (x) against −log10 FDR (y) for β-cell genes, T2D vs ND; up-regulated genes in purple, down-regulated in blue, dashed threshold lines, counts of selected genes in the upper left.";
    img.src = D.figure; dl.href = D.figure;
    frame.dataset.zoom = "fit";
    radioGroup($("fig-zoom"), "zoom", function (z) {
      frame.dataset.zoom = z;
      if (z === "fit") { img.style.width = ""; }
      else if (img.naturalWidth) { img.style.width = (img.naturalWidth / (window.devicePixelRatio || 1) * Number(z)) + "px"; }
    });
  }

  /* ---------- versions & provenance ---------- */

  function renderVersions() {
    var tb = document.querySelector("#versions-table tbody"); clear(tb);
    if (!D.versions.length) { tb.appendChild(el("tr", null, el("td", { colspan: "7", class: "empty", text: "No version comparison in this build." }))); return; }
    D.versions.forEach(function (v) {
      tb.appendChild(el("tr", null, [
        el("th", { scope: "row", text: String(v.version) }),
        el("td", { class: "num", text: fmtInt(v.tested) }), el("td", { class: "num", text: fmtInt(v.fdr_pass) }),
        el("td", { class: "num", text: fmtInt(v.selected) }), el("td", { class: "num", text: fmtInt(v.up) }),
        el("td", { class: "num", text: fmtInt(v.down) }), el("td", { class: "num", text: fmtInt(v.overlap) })
      ]));
    });
  }

  function renderProvenance() {
    var prov = D.provenance || {};
    var date = typeof prov.date === "string" ? prov.date : "date not recorded";
    $("prov-date").textContent = "Results as of " + date;
    $("foot-date").textContent = date;
    var tb = document.querySelector("#hash-table tbody"); clear(tb);
    var h = prov.hashes || {};
    var keys = Object.keys(h);
    if (!keys.length) tb.appendChild(el("tr", null, el("td", { colspan: "2", text: "No hashes recorded." })));
    keys.forEach(function (k) { tb.appendChild(el("tr", null, [el("td", { text: k }), el("td", { text: String(h[k]) })])); });
  }

  /* ---------- boot ---------- */

  function safe(fn, name) {
    try { fn(); } catch (e) {
      var box = $("load-error"); box.hidden = false;
      box.textContent = (box.textContent ? box.textContent + " " : "") + "The " + name + " section could not be drawn.";
      if (root.console) root.console.error(e);
    }
  }
  safe(renderOutcome, "outcome");
  safe(renderCohort, "cohort");
  safe(renderGenesIntro, "gene summary");
  safe(function () { bindGenes(); renderGeneTable(); }, "gene table");
  safe(renderFive, "five-gene");
  safe(renderBridge, "bridge");
  safe(renderFigure, "figure");
  safe(renderVersions, "versions");
  safe(renderProvenance, "provenance");
  showView(currentView(), false);
})(typeof window !== "undefined" ? window : globalThis);
