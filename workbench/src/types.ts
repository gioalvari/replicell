// Wire types from docs/workbench-contract.md (v0.2). Responses are untrusted
// and checked at runtime before use.
import { optionalDiagnosticsOk } from "./diagnostics";

export type Expected = "positive" | "negative";
export type Verdict = "supported" | "opposite" | "inconclusive";

export interface Status {
  engine_ready: boolean;
  archive_ready: boolean;
}

export interface Inputs {
  counts: string;
  donors: string;
  signature: string;
  title: string;
  cell_type: string;
  expected: Expected;
}

export interface Audit {
  title: string;
  cell_type: string;
  expected: Expected;
  n_case: number;
  n_control: number;
  n_genes: number;
  n_up: number;
  n_down: number;
  signature_total: number;
  missing_genes: string[];
  covariates: string[];
  df: number;
  warnings: string[];
  protocol_sha256: string;
}

export interface Run extends Audit {
  id: string;
  created_utc: string;
  estimate: number;
  se: number;
  ci_low: number;
  ci_high: number;
  p_value: number;
  verdict: Verdict;
  r_version: string;
  edger_version: string;
  sandwich_version: string;
  /** v0.3 optional; validated separately by checkRobustness (robustness.ts). */
  robustness?: unknown;
  /** v0.7; absent only on older saved runs. Validated by parseDiagnostics. */
  diagnostics?: unknown;
}

const isStr = (x: unknown): x is string => typeof x === "string";
const isNum = (x: unknown): x is number => typeof x === "number" && Number.isFinite(x);
const isInt = (x: unknown): x is number => isNum(x) && Number.isInteger(x) && x >= 0;
const isStrArr = (x: unknown): x is string[] => Array.isArray(x) && x.every(isStr);
const rec = (x: unknown): x is Record<string, unknown> => typeof x === "object" && x !== null && !Array.isArray(x);

export function isStatus(x: unknown): x is Status {
  return rec(x) && typeof x.engine_ready === "boolean" && typeof x.archive_ready === "boolean";
}

export function isAudit(x: unknown): x is Audit {
  return (
    rec(x) &&
    isStr(x.title) && isStr(x.cell_type) && (x.expected === "positive" || x.expected === "negative") &&
    isInt(x.n_case) && isInt(x.n_control) && isInt(x.n_genes) && isInt(x.n_up) && isInt(x.n_down) &&
    isInt(x.signature_total) && isStrArr(x.missing_genes) && isStrArr(x.covariates) && isNum(x.df) &&
    isStrArr(x.warnings) && isStr(x.protocol_sha256) && /^[0-9a-f]{64}$/.test(x.protocol_sha256)
  );
}

export function isRun(x: unknown): x is Run {
  return (
    isAudit(x) && rec(x) &&
    isStr(x.id) && isStr(x.created_utc) &&
    isNum(x.estimate) && isNum(x.se) && isNum(x.ci_low) && isNum(x.ci_high) &&
    isNum(x.p_value) && x.p_value >= 0 && x.p_value <= 1 &&
    (x.verdict === "supported" || x.verdict === "opposite" || x.verdict === "inconclusive") &&
    isStr(x.r_version) && isStr(x.edger_version) && isStr(x.sandwich_version) &&
    optionalDiagnosticsOk(x.diagnostics)
  );
}
