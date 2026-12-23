// Number formatting and safe aggregate exports.
import { checkRobustness, diagnostics, robustnessRows, ROBUSTNESS_CSV_COLUMNS } from "./robustness";
import type { Run } from "./types";

const MINUS = "\u2212";

export function fmt(x: number, digits = 3): string {
  if (!Number.isFinite(x)) return "—";
  let s = x !== 0 && Math.abs(x) < 0.01 ? String(Number(x.toPrecision(3))) : x.toFixed(digits);
  if (/^-0(\.0*)?$/.test(s)) s = s.slice(1);
  return s.replace(/^-/, MINUS);
}

/** p-values: never shown as zero; scientific notation below 0.001. */
export function fmtP(p: number): string {
  if (!Number.isFinite(p)) return "—";
  if (p === 0) return "< 1 × 10⁻³⁰⁰";
  if (p >= 0.001) return String(Number(p.toPrecision(3)));
  const [m, e] = p.toExponential(2).split("e");
  return `${m} × 10${toSup(e ?? "")}`;
}

function toSup(e: string): string {
  const map: Record<string, string> = { "-": "⁻", "+": "", "0": "⁰", "1": "¹", "2": "²", "3": "³", "4": "⁴", "5": "⁵", "6": "⁶", "7": "⁷", "8": "⁸", "9": "⁹" };
  return e.split("").map((c) => map[c] ?? c).join("");
}

export function fmtDate(utc: string): string {
  const d = new Date(utc);
  return Number.isNaN(d.getTime()) ? utc : d.toLocaleString("en-GB", { dateStyle: "medium", timeStyle: "short" });
}

/** RFC 4180 cell; text a spreadsheet would evaluate is prefixed with '. */
export function csvCell(v: unknown): string {
  if (v === null || v === undefined) return "";
  if (typeof v === "number") return Number.isFinite(v) ? String(v) : "";
  if (typeof v === "boolean") return v ? "TRUE" : "FALSE";
  let s = String(v);
  if (/^[=+\-@\t\r]/.test(s)) s = `'${s}`;
  return /[",\r\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
}

export const RUN_CSV_COLUMNS = [
  "id", "created_utc", "title", "cell_type", "expected", "verdict", "estimate", "se", "df",
  "ci_low", "ci_high", "p_value", "n_case", "n_control", "n_genes", "n_up", "n_down",
  "signature_total", "n_missing_genes", "covariates", "protocol_sha256", "r_version",
  "edger_version", "sandwich_version",
] as const;

export function runToCsv(run: Run): string {
  const row: Record<string, unknown> = {
    ...run,
    n_missing_genes: run.missing_genes.length,
    covariates: run.covariates.join(";"),
  };
  const head = RUN_CSV_COLUMNS.map(csvCell).join(",");
  const body = RUN_CSV_COLUMNS.map((c) => csvCell(row[c])).join(",");
  return `${head}\r\n${body}\r\n`;
}

/** Aggregate record only, fixed key order. */
export function runToJson(run: Run): string {
  const keys: (keyof Run)[] = [
    "id", "created_utc", "title", "cell_type", "expected", "verdict", "estimate", "se", "df", "ci_low",
    "ci_high", "p_value", "n_case", "n_control", "n_genes", "n_up", "n_down", "signature_total",
    "missing_genes", "covariates", "warnings", "protocol_sha256", "r_version", "edger_version", "sandwich_version",
  ];
  const out: Record<string, unknown> = {};
  for (const k of keys) out[k] = run[k];
  // Robustness only after validation; legacy runs carry no field.
  const rob = checkRobustness(run);
  if (rob.state === "valid") out.robustness = rob.value;
  if (rob.state === "invalid") out.robustness_note = "Robustness data present but failed validation; omitted.";
  // Legacy (v0.2) records export exactly as before: no derived notes.
  if (rob.state !== "absent") out.client_notes = diagnostics(run, rob).map((n) => ({ id: n.id, observation: n.observation, next_check: n.next }));
  return `${JSON.stringify(out, null, 2)}\n`;
}

/** Separate long-format CSV for robustness; null when not available. */
export function robustnessToCsv(run: Run): string | null {
  const rob = checkRobustness(run);
  if (rob.state !== "valid") return null;
  const rows = robustnessRows(run, rob.value, diagnostics(run, rob));
  const head = ROBUSTNESS_CSV_COLUMNS.map(csvCell).join(",");
  const body = rows.map((r) => ROBUSTNESS_CSV_COLUMNS.map((c) => csvCell(r[c])).join(","));
  return [head, ...body].join("\r\n") + "\r\n";
}

export function safeFileStem(title: string): string {
  const s = title.toLowerCase().replace(/[^a-z0-9]+/g, "-").replace(/^-+|-+$/g, "").slice(0, 48);
  return s || "replicell-run";
}

export function downloadText(name: string, text: string, type: string): void {
  const url = URL.createObjectURL(new Blob([text], { type }));
  const a = document.createElement("a");
  a.href = url;
  a.download = name;
  document.body.appendChild(a);
  a.click();
  a.remove();
  window.setTimeout(() => URL.revokeObjectURL(url), 2000);
}

export function niceTicks(lo: number, hi: number, target = 5): number[] {
  if (!Number.isFinite(lo) || !Number.isFinite(hi)) return [];
  if (lo === hi) { lo -= 1; hi += 1; }
  const raw = (hi - lo) / target;
  const mag = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 5, 10].map((m) => m * mag).find((s) => s >= raw) ?? raw;
  const out: number[] = [];
  for (let v = Math.floor(lo / step) * step; v <= Math.ceil(hi / step) * step + step / 2; v += step) {
    out.push(Number(v.toFixed(12)));
  }
  return out;
}

export function tickDecimals(ticks: number[]): number {
  const a = ticks[0], b = ticks[1];
  const s = a !== undefined && b !== undefined ? Math.abs(b - a) : 1;
  return Math.max(0, -Math.floor(Math.log10(s) + 1e-9));
}
