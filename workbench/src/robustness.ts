// v0.3 robustness diagnostics (docs/robustness-contract.md): strict
// validation, labels and data-grounded notes. Pure; no DOM.
import type { Run } from "./types";

export type VariantKind = "unadjusted" | "omit";
export interface Variant {
  kind: VariantKind;
  index: number;
  status: "ok" | "unavailable";
  estimate: number | null;
  ci_low: number | null;
  ci_high: number | null;
}
export type LooStatus = "complete" | "partial" | "unavailable" | "budget";
export interface Loo {
  status: LooStatus;
  total: number;
  valid: number;
  flips: number;
  min: number | null;
  max: number | null;
}
export interface Planning {
  mde80: number;
  power_small: number;
  power_medium: number;
  power_large: number;
}
export interface Robustness {
  version: 1;
  variants: Variant[];
  loo: Loo;
  planning: Planning;
}

/** absent: legacy (v0.2) record; invalid: present but failed checks. */
export type RobustnessState =
  | { state: "absent" }
  | { state: "invalid"; reason: string }
  | { state: "valid"; value: Robustness };

/** LOO is skipped above this many gene × donor × donor operations. */
export const LOO_BUDGET = 60_000_000;

const isNum = (x: unknown): x is number => typeof x === "number" && Number.isFinite(x);
const isInt = (x: unknown): x is number => isNum(x) && Number.isInteger(x) && x >= 0;
const rec = (x: unknown): x is Record<string, unknown> => typeof x === "object" && x !== null && !Array.isArray(x);
const exactKeys = (o: Record<string, unknown>, keys: string[]) => {
  const k = Object.keys(o);
  return k.length === keys.length && keys.every((x) => Object.prototype.hasOwnProperty.call(o, x));
};
// Tolerance for interval ordering checks on serialized floats.
const EPS = 1e-9;
const ordered = (lo: number, mid: number, hi: number) => lo <= mid + EPS * (1 + Math.abs(mid)) && mid <= hi + EPS * (1 + Math.abs(mid));

/** Expected variant list (kind, index) for k adjustment terms. */
export function expectedVariants(k: number): { kind: VariantKind; index: number }[] {
  if (k <= 0) return [];
  const out: { kind: VariantKind; index: number }[] = [{ kind: "unadjusted", index: 0 }];
  if (k >= 2) for (let i = 1; i <= k; i++) out.push({ kind: "omit", index: i });
  return out;
}

function fail(reason: string): RobustnessState {
  return { state: "invalid", reason };
}

/** Strict structural and cross-field validation against the run it belongs to. */
export function checkRobustness(run: Run): RobustnessState {
  const raw = (run as unknown as Record<string, unknown>).robustness;
  if (raw === undefined) return { state: "absent" };
  if (!rec(raw)) return fail("not an object");
  if (!exactKeys(raw, ["version", "variants", "loo", "planning"])) return fail("unexpected keys");
  if (raw.version !== 1) return fail("unsupported version");

  // Variants
  if (!Array.isArray(raw.variants)) return fail("variants not a list");
  const want = expectedVariants(run.covariates.length);
  if (raw.variants.length !== want.length) return fail("variant count does not match adjustment terms");
  const variants: Variant[] = [];
  for (let i = 0; i < want.length; i++) {
    const v: unknown = raw.variants[i];
    const w = want[i];
    if (!rec(v) || !w) return fail("variant not an object");
    if (!exactKeys(v, ["kind", "index", "status", "estimate", "ci_low", "ci_high"])) return fail("variant keys");
    if (v.kind !== w.kind || v.index !== w.index) return fail("variant order");
    if (v.status === "ok") {
      if (!isNum(v.estimate) || !isNum(v.ci_low) || !isNum(v.ci_high)) return fail("variant numbers");
      if (!ordered(v.ci_low, v.estimate, v.ci_high)) return fail("variant interval order");
    } else if (v.status === "unavailable") {
      if (v.estimate !== null || v.ci_low !== null || v.ci_high !== null) return fail("unavailable variant has numbers");
    } else return fail("variant status");
    variants.push(v as unknown as Variant);
  }

  // Leave-one-out
  const l = raw.loo;
  if (!rec(l) || !exactKeys(l, ["status", "total", "valid", "flips", "min", "max"])) return fail("loo keys");
  if (!isInt(l.total) || !isInt(l.valid) || !isInt(l.flips)) return fail("loo counts");
  if (l.total !== run.n_case + run.n_control) return fail("loo total is not the donor count");
  if (l.valid > l.total || l.flips > l.valid) return fail("loo count order");
  const bounds = l.min === null && l.max === null ? "none" : isNum(l.min) && isNum(l.max) && l.min <= l.max ? "ok" : "bad";
  if (bounds === "bad") return fail("loo bounds");
  if ((l.valid === 0) !== (bounds === "none")) return fail("loo bounds vs valid count");
  switch (l.status) {
    case "complete": if (l.valid !== l.total || l.total === 0) return fail("loo complete"); break;
    case "partial": if (!(l.valid > 0 && l.valid < l.total)) return fail("loo partial"); break;
    case "unavailable": if (l.valid !== 0) return fail("loo unavailable"); break;
    case "budget": if (l.valid !== 0 || l.flips !== 0) return fail("loo budget"); break;
    default: return fail("loo status");
  }

  // Planning
  const p = raw.planning;
  if (!rec(p) || !exactKeys(p, ["mde80", "power_small", "power_medium", "power_large"])) return fail("planning keys");
  if (!isNum(p.mde80) || p.mde80 <= 0) return fail("mde80");
  const pw = [p.power_small, p.power_medium, p.power_large];
  if (!pw.every((x) => isNum(x) && x >= 0 && x <= 1)) return fail("power range");
  const [s, m, g] = pw as number[];
  if (!(s! <= m! + EPS && m! <= g! + EPS)) return fail("power not increasing with effect size");

  return {
    state: "valid",
    value: { version: 1, variants, loo: l as unknown as Loo, planning: p as unknown as Planning },
  };
}

export function variantLabel(v: { kind: VariantKind; index: number }, covariates: string[]): string {
  if (v.kind === "unadjusted") return "Group only (no adjustment)";
  return `Without ${covariates[v.index - 1] ?? `term ${v.index}`}`;
}

export function variantAdjustment(v: { kind: VariantKind; index: number }, covariates: string[]): string {
  if (v.kind === "unadjusted") return "None (group term only)";
  const kept = covariates.filter((_, i) => i !== v.index - 1);
  return kept.length ? kept.join(", ") : "None (group term only)";
}

export const LOO_STATUS_TEXT: Record<LooStatus, string> = {
  complete: "All leave-one-out fits were estimable.",
  partial: "Some leave-one-out fits could not be estimated; counts and range use only the estimable ones.",
  unavailable: "No leave-one-out fit could be estimated, so there is no range to show.",
  budget: "Skipped: this dataset exceeds the computation budget for leave-one-out (genes × donors² above 60 million). No subsampling is done.",
};

/**
 * Sign relation by comparison, never by product (no underflow). "zero" when
 * either estimate is exactly 0: neither the same nor the opposite sign.
 */
export type SignRelation = "same" | "opposite" | "zero";
export function signRelation(primary: number, alt: number): SignRelation {
  if (primary === 0 || alt === 0) return "zero";
  return (primary > 0) === (alt > 0) ? "same" : "opposite";
}
export const SIGN_RELATION_TEXT: Record<SignRelation, string> = {
  same: "Same",
  opposite: "Opposite",
  zero: "Neither (an estimate is exactly zero)",
};
const excludesZero = (lo: number, hi: number) => lo > 0 || hi < 0;
const pct = (x: number) => `${Math.round(x * 100)}%`;

export interface Note {
  id: string;
  observation: string;
  next: string;
}

/**
 * Observations tied to numbers in the run, each with a possible next check.
 * They never explain why a result occurred and never change the verdict.
 */
export function diagnostics(run: Run, rob: RobustnessState): Note[] {
  const notes: Note[] = [];
  const total = run.signature_total;
  const missing = run.missing_genes.length;

  if (run.verdict === "inconclusive") {
    let obs = "The primary 95% interval includes zero.";
    let next = "Treat the direction as unresolved in this dataset rather than as evidence of no difference.";
    if (rob.state === "valid") {
      const p = rob.value.planning;
      obs += ` Under the equal-variance planning model, estimated power is ${pct(p.power_medium)} for a 0.5 residual SD difference; 80% corresponds to ${p.mde80.toPrecision(3)} SD. Power with robust errors may differ.`;
      if (p.power_medium < 0.8) next = "Differences of moderate size may not be resolved with this design; take this into account before drawing conclusions.";
    }
    notes.push({ id: "unresolved", observation: obs, next });
  }

  if (missing > 0 && total > 0) {
    const frac = missing / total;
    notes.push({
      id: "coverage",
      observation: `${missing} of ${total} signature genes (${pct(frac)}) were not found in the counts.${frac >= 0.2 ? " That is a substantial share of the signature." : ""}`,
      next: "Check that gene identifiers use the same namespace and version in both files; nothing is imputed.",
    });
  }

  if (rob.state === "valid") {
    const r = rob.value;
    const ex0 = excludesZero(run.ci_low, run.ci_high);
    const ok = r.variants.filter((v) => v.status === "ok");
    // Flips are strictly opposite, nonzero signs only.
    const flipped = ok.filter((v) => signRelation(run.estimate, v.estimate!) === "opposite");
    const zeroSign = ok.filter((v) => signRelation(run.estimate, v.estimate!) === "zero");
    const zeroChange = ok.filter((v) => excludesZero(v.ci_low!, v.ci_high!) !== ex0);
    const unavailable = r.variants.filter((v) => v.status === "unavailable");
    if (flipped.length) {
      notes.push({
        id: "spec-sign",
        observation: `The point estimate changes sign in ${flipped.length} of ${ok.length} alternative specification${ok.length === 1 ? "" : "s"}: ${flipped.map((v) => variantLabel(v, run.covariates)).join("; ")}.`,
        next: "Review how these adjustment terms relate to group membership before relying on the direction.",
      });
    }
    if (zeroSign.length) {
      notes.push({
        id: "spec-sign-zero",
        observation: `${zeroSign.length} comparison${zeroSign.length === 1 ? "" : "s"} with the primary involve${zeroSign.length === 1 ? "s" : ""} an estimate of exactly zero, counted as neither the same nor the opposite sign: ${zeroSign.map((v) => variantLabel(v, run.covariates)).join("; ")}.`,
        next: "Read these alongside their intervals rather than as a direction.",
      });
    }
    if (zeroChange.length) {
      notes.push({
        id: "spec-zero",
        observation: `Whether the interval excludes zero differs from the primary in ${zeroChange.length} alternative specification${zeroChange.length === 1 ? "" : "s"}: ${zeroChange.map((v) => variantLabel(v, run.covariates)).join("; ")}.`,
        next: "Report the primary result as locked and describe this sensitivity alongside it.",
      });
    }
    if (unavailable.length) {
      notes.push({
        id: "spec-unavailable",
        observation: `${unavailable.length} alternative specification${unavailable.length === 1 ? " was" : "s were"} not estimable.`,
        next: "Check the design for collinear or near-constant adjustment terms.",
      });
    }
    if (r.loo.flips > 0) {
      notes.push({
        id: "loo-flips",
        observation: `Omitting a single donor gives the opposite sign in ${r.loo.flips} of ${r.loo.valid} estimable fits.`,
        next: "The direction leans on individual donors; review donor-level quality outside the workbench.",
      });
    }
    if (r.loo.status === "partial" || r.loo.status === "unavailable") {
      notes.push({
        id: "loo-incomplete",
        observation: `${r.loo.total - r.loo.valid} of ${r.loo.total} leave-one-out fits were not estimable.`,
        next: r.loo.valid > 0
          ? "Small groups or extreme libraries can make single omissions unfittable; the range covers only the estimable fits."
          : "Small groups or extreme libraries can make single omissions unfittable; donor-level stability could not be assessed.",
      });
    }
    if (r.loo.status === "budget") {
      notes.push({ id: "loo-budget", observation: "Leave-one-out was skipped for size.", next: "Donor-level stability was not assessed in this run." });
    }
  }

  if (run.df < 10) {
    notes.push({
      id: "small-df",
      observation: `Only ${run.df.toFixed(1)} degrees of freedom.`,
      next: "With few degrees of freedom, t intervals use heavier tails; read the interval width and the leave-one-out results together.",
    });
  }
  return notes;
}

/** Long-format robustness CSV columns. */
export const ROBUSTNESS_CSV_COLUMNS = [
  "run_id", "section", "kind", "index", "label", "status", "estimate", "ci_low", "ci_high",
  "total", "valid", "flips", "min", "max", "mde80", "power_small", "power_medium", "power_large",
  "observation", "next_check",
] as const;

export function robustnessRows(run: Run, rob: Robustness, notes: Note[]): Record<string, unknown>[] {
  const rows: Record<string, unknown>[] = [
    { run_id: run.id, section: "primary", kind: "primary", index: "", label: "Primary (prespecified)", status: "ok", estimate: run.estimate, ci_low: run.ci_low, ci_high: run.ci_high },
  ];
  for (const v of rob.variants) {
    rows.push({ run_id: run.id, section: "specification", kind: v.kind, index: v.index, label: variantLabel(v, run.covariates), status: v.status, estimate: v.estimate, ci_low: v.ci_low, ci_high: v.ci_high });
  }
  const l = rob.loo;
  rows.push({ run_id: run.id, section: "leave_one_out", label: "Range of point estimates (not an interval)", status: l.status, total: l.total, valid: l.valid, flips: l.flips, min: l.min, max: l.max });
  const p = rob.planning;
  rows.push({ run_id: run.id, section: "planning", label: "Design-based; alpha 0.05 two-sided; homoskedastic Gaussian errors", status: "ok", mde80: p.mde80, power_small: p.power_small, power_medium: p.power_medium, power_large: p.power_large });
  for (const n of notes) rows.push({ run_id: run.id, section: "diagnostic", kind: n.id, observation: n.observation, next_check: n.next });
  return rows;
}
