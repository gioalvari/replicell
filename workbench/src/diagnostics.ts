// v0.7 specificity and balance diagnostics (docs/diagnostics-contract.md).
// Untrusted input: parseDiagnostics returns null for any malformed object.

export type SpecCall = "specific" | "not_specific" | "unavailable";
export type AdjStatus = "ok" | "unavailable" | "not_applicable";

export interface Specificity {
  status: "ok" | "unavailable";
  call: SpecCall;
  n_sets: number;
  p_value: number | null;
  null_mean: number | null;
  null_low: number | null;
  null_high: number | null;
  null_supported_rate: number | null;
}
export interface Adjusted { status: AdjStatus; estimate: number | null; ci_low: number | null; ci_high: number | null }
export interface BalanceItem {
  case_median: number | null;
  control_median: number | null;
  ratio: number | null;
  low_donors: number | null;
  flag: boolean;
  adjusted: Adjusted;
}
export interface Diagnostics {
  version: 1 | 2;
  specificity: Specificity;
  balance: { depth: BalanceItem | null; cells: BalanceItem | null };
}

const isNum = (x: unknown): x is number => typeof x === "number" && Number.isFinite(x);
const isNN = (x: unknown): x is number | null => x === null || (isNum(x) && x >= 0);
const isNumN = (x: unknown): x is number | null => x === null || isNum(x);
const isProbN = (x: unknown): x is number | null => x === null || (isNum(x) && x >= 0 && x <= 1);
const isInt = (x: unknown): x is number => isNum(x) && Number.isInteger(x) && x >= 0;
const rec = (x: unknown): x is Record<string, unknown> => typeof x === "object" && x !== null && !Array.isArray(x);

function spec(x: unknown): Specificity | null {
  if (!rec(x)) return null;
  const { status, call, n_sets, p_value, null_mean, null_low, null_high, null_supported_rate } = x;
  if (status !== "ok" && status !== "unavailable") return null;
  if (call !== "specific" && call !== "not_specific" && call !== "unavailable") return null;
  if ((status === "unavailable") !== (call === "unavailable")) return null;
  if (!isInt(n_sets) || !isProbN(p_value) || !isNumN(null_mean) || !isNumN(null_low) || !isNumN(null_high) || !isProbN(null_supported_rate)) return null;
  const nums = [p_value, null_mean, null_low, null_high, null_supported_rate];
  if (status === "ok") {
    if (nums.some((v) => v === null)) return null;
    if ((null_low as number) > (null_high as number)) return null;
  } else if (nums.some((v) => v !== null)) return null;
  return { status, call, n_sets, p_value, null_mean, null_low, null_high, null_supported_rate };
}

function adjusted(x: unknown): Adjusted | null {
  if (!rec(x)) return null;
  const { status, estimate, ci_low, ci_high } = x;
  if (status !== "ok" && status !== "unavailable" && status !== "not_applicable") return null;
  if (!isNumN(estimate) || !isNumN(ci_low) || !isNumN(ci_high)) return null;
  const all = [estimate, ci_low, ci_high];
  if (status === "ok" ? all.some((v) => v === null) : all.some((v) => v !== null)) return null;
  return { status, estimate, ci_low, ci_high };
}

function item(x: unknown): BalanceItem | null | undefined {
  if (x === null) return null;
  if (!rec(x) || typeof x.flag !== "boolean") return undefined;
  const { case_median, control_median, ratio, low_donors } = x;
  if (!isNN(case_median) || !isNN(control_median) || !isNN(ratio)) return undefined;
  if (low_donors !== null && !isInt(low_donors)) return undefined;
  const adj = adjusted(x.adjusted);
  if (!adj) return undefined;
  return { case_median, control_median, ratio, low_donors, flag: x.flag, adjusted: adj };
}

/** Strictly validated diagnostics, or null when malformed. */
export function parseDiagnostics(x: unknown): Diagnostics | null {
  if (!rec(x) || (x.version !== 1 && x.version !== 2) || !rec(x.balance)) return null;
  const s = spec(x.specificity);
  const depth = item(x.balance.depth);
  const cells = item(x.balance.cells);
  if (!s || depth === undefined || cells === undefined) return null;
  return { version: x.version, specificity: s, balance: { depth, cells } };
}

/** For saved runs: absent is fine (legacy), present must be valid. */
export function optionalDiagnosticsOk(x: unknown): boolean {
  return x === undefined || parseDiagnostics(x) !== null;
}
