// H5AD studies (docs/h5ad-contract.md, v0.6). Responses are untrusted and
// checked at runtime before use. The browser never sends or sees file paths.
import { ApiError, postJson } from "./api";
import { parseDiagnostics, type Diagnostics } from "./diagnostics";
import type { Expected, Verdict } from "./types";

export type Mode = "single" | "multi" | "paired";
export type Design = "independent" | "paired";
export type Independence = "reviewed" | "unknown" | "overlap";
export type Comparability = "reviewed" | "unknown";

export interface CatalogFile { id: string; name: string; size: number }
export interface Catalog { enabled: boolean; available: boolean; files: CatalogFile[] }
export interface Layer { name: string; n_vars: number; var_keys: string[] }
export interface Inspection { n_obs: number; n_vars: number; obs_keys: string[]; layers: Layer[] }

export interface StudyRequest {
  id: string;
  label: string;
  layer: string;
  gene_key: string | null;
  donor: string;
  group: string;
  case: string;
  control: string;
  cell_type_key: string;
  covariates: string[];
}

export interface H5adRequest {
  title: string;
  contrast: string;
  expected: Expected;
  cell_type: string;
  design: Design;
  signature: string;
  independence: Independence;
  comparability: Comparability;
  studies: StudyRequest[];
}

export interface AuditStudy {
  label: string;
  n_case: number;
  n_control: number;
  n_up: number;
  n_down: number;
  signature_total: number;
  warnings: string[];
}
export interface H5adAudit { kind: Mode; protocol_sha256: string; blockers: string[]; studies: AuditStudy[] }

export interface CohortEstimate {
  label: string;
  n_case: number;
  n_control: number;
  estimate: number;
  ci_low: number;
  ci_high: number;
  /** Present only for multi-cohort runs. */
  diagnostics: Diagnostics | null;
}
export interface Pooled {
  estimate: number;
  ci_low: number;
  ci_high: number;
  i2_percent: number;
  tau2: number;
  pred_low: number | null;
  pred_high: number | null;
}
export interface Inference { estimate: number; se: number; ci_low: number; ci_high: number; df: number; p_value: number; verdict: Verdict }
export interface PairedExtra { n_pairs: number; sign_p_value: number; loo_min: number; loo_max: number; loo_flips: number }

export interface H5adRun {
  kind: Mode;
  protocol_sha256: string;
  studies: CohortEstimate[];
  pooled: Pooled | null;
  inference: Inference | null;
  paired: PairedExtra | null;
  /** Single and paired runs. */
  diagnostics: Diagnostics | null;
  files: { name: string; text: string }[];
}

// Contract limits and patterns.
export const LABEL = /^[a-z][a-z0-9-]{0,39}$/;
export const MAX_STUDIES = 30;
export const MAX_SIGNATURE_BYTES = 2 * 1024 * 1024;
export const MAX_SIGNATURE_LINES = 20_000;
const SAFE_NAME = /^[A-Za-z0-9][A-Za-z0-9._-]{0,99}$/;
const SAFE_EXT: Record<string, string> = {
  html: "text/html", svg: "image/svg+xml", json: "application/json", csv: "text/csv", tsv: "text/tab-separated-values", txt: "text/plain",
};
const MAX_FILES = 20;
const MAX_FILE_CHARS = 8 * 1024 * 1024;

const isStr = (x: unknown): x is string => typeof x === "string";
const isNum = (x: unknown): x is number => typeof x === "number" && Number.isFinite(x);
const isInt = (x: unknown): x is number => isNum(x) && Number.isInteger(x) && x >= 0;
const isStrArr = (x: unknown): x is string[] => Array.isArray(x) && x.every(isStr);
const rec = (x: unknown): x is Record<string, unknown> => typeof x === "object" && x !== null && !Array.isArray(x);
const isNumOrNull = (x: unknown): x is number | null => x === null || isNum(x);
const isSha = (x: unknown): x is string => isStr(x) && /^[0-9a-f]{64}$/.test(x);
const isKind = (x: unknown): x is Mode => x === "single" || x === "multi" || x === "paired";
const isVerdict = (x: unknown): x is Verdict => x === "supported" || x === "opposite" || x === "inconclusive";
const shapeError = () => new ApiError("The server returned an unexpected response.", 502);

function checkCatalog(x: unknown): Catalog {
  if (!rec(x) || typeof x.enabled !== "boolean" || typeof x.available !== "boolean" || !Array.isArray(x.files)) throw shapeError();
  const files = x.files.filter((f): f is CatalogFile => rec(f) && isStr(f.id) && f.id.length > 0 && f.id.length <= 200 && isStr(f.name) && isInt(f.size));
  if (files.length !== x.files.length) throw shapeError();
  return { enabled: x.enabled, available: x.available, files: files.map((f) => ({ id: f.id, name: f.name.slice(0, 200), size: f.size })) };
}

function checkInspection(x: unknown): Inspection {
  if (!rec(x) || !isInt(x.n_obs) || !isInt(x.n_vars) || !isStrArr(x.obs_keys) || !Array.isArray(x.layers)) throw shapeError();
  const layers = x.layers.filter((l): l is Layer => rec(l) && isStr(l.name) && isInt(l.n_vars) && isStrArr(l.var_keys));
  if (layers.length !== x.layers.length) throw shapeError();
  return { n_obs: x.n_obs, n_vars: x.n_vars, obs_keys: [...x.obs_keys], layers: layers.map((l) => ({ name: l.name, n_vars: l.n_vars, var_keys: [...l.var_keys] })) };
}

function checkAudit(x: unknown): H5adAudit {
  if (!rec(x) || !isKind(x.kind) || !isSha(x.protocol_sha256) || !isStrArr(x.blockers) || !Array.isArray(x.studies)) throw shapeError();
  const studies = x.studies.filter((s): s is AuditStudy =>
    rec(s) && isStr(s.label) && isInt(s.n_case) && isInt(s.n_control) && isInt(s.n_up) && isInt(s.n_down) && isInt(s.signature_total) && isStrArr(s.warnings));
  if (studies.length !== x.studies.length) throw shapeError();
  return { kind: x.kind, protocol_sha256: x.protocol_sha256, blockers: [...x.blockers], studies };
}

function checkRun(x: unknown): H5adRun {
  if (!rec(x) || !isKind(x.kind) || !isSha(x.protocol_sha256) || !rec(x.result) || !rec(x.files)) throw shapeError();
  const r = x.result;
  const rawStudies = Array.isArray(r.studies) ? r.studies : [];
  const studies: CohortEstimate[] = [];
  for (const s of rawStudies) {
    if (!(rec(s) && isStr(s.label) && isInt(s.n_case) && isInt(s.n_control) && isNum(s.estimate) && isNum(s.ci_low) && isNum(s.ci_high))) throw shapeError();
    let diagnostics: Diagnostics | null = null;
    if (x.kind === "multi") {
      diagnostics = parseDiagnostics(s.diagnostics);
      if (!diagnostics) throw shapeError();
    }
    studies.push({ label: s.label, n_case: s.n_case, n_control: s.n_control, estimate: s.estimate, ci_low: s.ci_low, ci_high: s.ci_high, diagnostics });
  }

  let pooled: Pooled | null = null;
  if (x.kind === "multi" && r.pooled != null) {
    const p = r.pooled;
    if (!rec(p) || !isNum(p.estimate) || !isNum(p.ci_low) || !isNum(p.ci_high) || !isNum(p.i2_percent) || !isNum(p.tau2) ||
      !isNumOrNull(p.pred_low ?? null) || !isNumOrNull(p.pred_high ?? null)) throw shapeError();
    pooled = { estimate: p.estimate, ci_low: p.ci_low, ci_high: p.ci_high, i2_percent: p.i2_percent, tau2: p.tau2,
      pred_low: (p.pred_low as number | null | undefined) ?? null, pred_high: (p.pred_high as number | null | undefined) ?? null };
  }

  let inference: Inference | null = null;
  if (x.kind !== "multi") {
    if (!isNum(r.estimate) || !isNum(r.se) || !isNum(r.ci_low) || !isNum(r.ci_high) || !isNum(r.df) ||
      !isNum(r.p_value) || r.p_value < 0 || r.p_value > 1 || !isVerdict(r.verdict)) throw shapeError();
    inference = { estimate: r.estimate, se: r.se, ci_low: r.ci_low, ci_high: r.ci_high, df: r.df, p_value: r.p_value, verdict: r.verdict };
  }
  let diagnostics: Diagnostics | null = null;
  if (x.kind !== "multi") {
    diagnostics = parseDiagnostics(r.diagnostics);
    if (!diagnostics) throw shapeError();
  }
  let paired: PairedExtra | null = null;
  if (x.kind === "paired") {
    if (!isInt(r.n_pairs) || !isNum(r.sign_p_value) || !isNum(r.loo_min) || !isNum(r.loo_max) || !isInt(r.loo_flips)) throw shapeError();
    paired = { n_pairs: r.n_pairs, sign_p_value: r.sign_p_value, loo_min: r.loo_min, loo_max: r.loo_max, loo_flips: r.loo_flips };
  }

  // Only plain-text files with safe names and known extensions are offered.
  const files: { name: string; text: string }[] = [];
  for (const [name, text] of Object.entries(x.files)) {
    if (files.length >= MAX_FILES) break;
    if (!SAFE_NAME.test(name) || !mimeFor(name) || !isStr(text) || text.length > MAX_FILE_CHARS) continue;
    files.push({ name, text });
  }
  files.sort((a, b) => a.name.localeCompare(b.name));
  return { kind: x.kind, protocol_sha256: x.protocol_sha256, studies, pooled, inference, paired, diagnostics, files };
}

export function mimeFor(name: string): string | null {
  const ext = name.toLowerCase().split(".").pop() ?? "";
  const m = SAFE_EXT[ext];
  return m ? `${m};charset=utf-8` : null;
}

export async function listH5ad(project: string | null, signal?: AbortSignal): Promise<Catalog> {
  return checkCatalog(await postJson("/api/h5ad/list", {}, signal, project));
}
export async function inspectH5ad(id: string, project: string | null, signal?: AbortSignal): Promise<Inspection> {
  return checkInspection(await postJson("/api/h5ad/inspect", { id }, signal, project));
}
export async function auditH5ad(req: H5adRequest, project: string | null, signal?: AbortSignal): Promise<H5adAudit> {
  return checkAudit(await postJson("/api/h5ad/audit", req, signal, project));
}
export async function runH5ad(req: H5adRequest, protocol_sha256: string, project: string | null, signal?: AbortSignal): Promise<H5adRun> {
  return checkRun(await postJson("/api/h5ad/run", { ...req, protocol_sha256, confirmed: true }, signal, project));
}
