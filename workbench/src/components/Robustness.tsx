import { useId, useMemo, useRef, useState, type KeyboardEvent } from "react";
import { fmt, niceTicks, tickDecimals } from "../format";
import {
  LOO_STATUS_TEXT, LOO_BUDGET, SIGN_RELATION_TEXT, checkRobustness, signRelation, diagnostics, variantAdjustment, variantLabel,
  type Robustness, type RobustnessState,
} from "../robustness";
import type { Run } from "../types";

interface Row {
  key: string;
  label: string;
  adjustment: string;
  status: "ok" | "unavailable";
  estimate: number | null;
  lo: number | null;
  hi: number | null;
  primary: boolean;
}

/** Shared linear domain containing zero and every interval / range end. */
function domain(values: number[]) {
  const lo = Math.min(0, ...values);
  const hi = Math.max(0, ...values);
  const pad = (hi - lo || 1) * 0.06;
  const ticks = niceTicks(lo - pad, hi + pad, 5);
  const t0 = ticks[0] ?? lo - pad;
  const t1 = ticks[ticks.length - 1] ?? hi + pad;
  return { ticks, d: tickDecimals(ticks), pos: (x: number) => `${(((x - t0) / (t1 - t0)) * 100).toFixed(3)}%` };
}
type Dom = ReturnType<typeof domain>;

function Axis({ dom, label }: { dom: Dom; label: string }) {
  return (
    <div className="rb-axis" aria-hidden="true">
      <div className="rb-axis__line">
        {dom.ticks.map((t, i) => (
          <span key={t} className={`rb-axis__tick${i === 0 ? " rb-axis__tick--first" : i === dom.ticks.length - 1 ? " rb-axis__tick--last" : ""}`} style={{ left: dom.pos(t) }}>{fmt(t, dom.d)}</span>
        ))}
      </div>
      <p className="rb-axis__label">{label}</p>
    </div>
  );
}

function Strip({ dom, row }: { dom: Dom; row: { estimate: number | null; lo: number | null; hi: number | null; primary?: boolean } }) {
  return (
    <span className="rb-strip" aria-hidden="true">
      {dom.ticks.map((t) => <span key={t} className="rb-strip__grid" style={{ left: dom.pos(t) }} />)}
      <span className="rb-strip__zero" style={{ left: dom.pos(0) }} />
      {row.lo !== null && row.hi !== null && (
        <span className="rb-strip__ci" style={{ left: dom.pos(row.lo), width: `calc(${dom.pos(row.hi)} - ${dom.pos(row.lo)})` }} />
      )}
      {row.estimate !== null && <span className={`rb-strip__est ${row.primary ? "rb-strip__est--primary" : ""}`} style={{ left: dom.pos(row.estimate) }} />}
    </span>
  );
}

function SpecificationForest({ run, rob }: { run: Run; rob: Robustness }) {
  const rows: Row[] = useMemo(() => [
    {
      key: "primary", label: "Primary (prespecified)",
      adjustment: run.covariates.length ? run.covariates.join(", ") : "None (group term only)",
      status: "ok", estimate: run.estimate, lo: run.ci_low, hi: run.ci_high, primary: true,
    },
    ...rob.variants.map((v) => ({
      key: `${v.kind}-${v.index}`, label: variantLabel(v, run.covariates), adjustment: variantAdjustment(v, run.covariates),
      status: v.status, estimate: v.estimate, lo: v.ci_low, hi: v.ci_high, primary: false,
    })),
  ], [run, rob]);
  const vals = rows.flatMap((r) => [r.estimate, r.lo, r.hi]).filter((x): x is number => x !== null);
  const dom = domain(vals);
  const [sel, setSel] = useState(0);
  const refs = useRef<(HTMLButtonElement | null)[]>([]);
  const detailId = useId();
  const cur = rows[sel] ?? rows[0]!;

  function onKey(e: KeyboardEvent<HTMLButtonElement>, i: number) {
    const next = e.key === "ArrowDown" ? i + 1 : e.key === "ArrowUp" ? i - 1 : e.key === "Home" ? 0 : e.key === "End" ? rows.length - 1 : null;
    if (next === null) return;
    e.preventDefault();
    const j = Math.max(0, Math.min(rows.length - 1, next));
    setSel(j);
    refs.current[j]?.focus();
  }

  return (
    <div className="rb-block" data-testid="rb-spec">
      <h4>Alternative specifications</h4>
      <p className="small">Same donors, normalisation, robust errors and t intervals as the primary. These show how much the estimate depends on the adjustment terms. They do not replace the primary result and carry no verdict.</p>
      <ul className="rb-forest" aria-label="Specification estimates; use arrow keys to move, select for details">
        {rows.map((r, i) => (
          <li key={r.key}>
            <button
              type="button"
              ref={(el) => { refs.current[i] = el; }}
              className={`rb-row ${r.primary ? "rb-row--primary" : ""}`}
              aria-pressed={i === sel}
              aria-controls={detailId}
              tabIndex={i === sel ? 0 : -1}
              onClick={() => setSel(i)}
              onKeyDown={(e) => onKey(e, i)}
              data-testid="rb-spec-row"
              data-kind={r.primary ? "primary" : r.key.split("-")[0]}
              data-status={r.status}
            >
              <span className="rb-row__label">{r.label}</span>
              {r.status === "ok" ? <Strip dom={dom} row={r} /> : <span className="rb-strip rb-strip--na">not estimable</span>}
              <span className="rb-row__val">
                {r.status === "ok" ? `${fmt(r.estimate!)} [${fmt(r.lo!)}, ${fmt(r.hi!)}]` : "—"}
              </span>
            </button>
          </li>
        ))}
      </ul>
      <Axis dom={dom} label="Score difference, case − control (log₂ CPM units); bars are 95% CIs, dashed line is zero" />
      <div id={detailId} className="rb-detail" aria-live="polite" data-testid="rb-spec-detail">
        <p className="rb-detail__title">{cur.label}</p>
        <dl className="facts facts--compact">
          <dt>Adjusted for</dt><dd>{cur.adjustment}</dd>
          {cur.status === "ok" ? (
            <>
              <dt>Estimate [95% CI]</dt><dd>{fmt(cur.estimate!)} [{fmt(cur.lo!)} to {fmt(cur.hi!)}]</dd>
              {!cur.primary && <><dt>Sign vs primary</dt><dd>{SIGN_RELATION_TEXT[signRelation(run.estimate, cur.estimate!)]}</dd></>}
              <dt>Interval includes zero</dt><dd>{cur.lo! <= 0 && cur.hi! >= 0 ? "Yes" : "No"}</dd>
            </>
          ) : (
            <><dt>Status</dt><dd>Not estimable with this design</dd></>
          )}
        </dl>
      </div>
    </div>
  );
}

function LeaveOneOut({ run, rob }: { run: Run; rob: Robustness }) {
  const l = rob.loo;
  const has = l.min !== null && l.max !== null;
  const dom = domain([run.estimate, ...(has ? [l.min!, l.max!] : [])]);
  return (
    <div className="rb-block" data-testid="rb-loo" data-status={l.status}>
      <h4>Leave-one-donor-out</h4>
      <dl className="rb-counts">
        <div><dt>Estimable fits</dt><dd data-testid="rb-loo-valid">{l.valid} of {l.total}</dd></div>
        <div><dt>Opposite sign to primary</dt><dd data-testid="rb-loo-flips">{l.status === "budget" ? "—" : l.flips}</dd></div>
        <div><dt>Point-estimate range</dt><dd data-testid="rb-loo-range">{has ? `${fmt(l.min!)} to ${fmt(l.max!)}` : "—"}</dd></div>
      </dl>
      <p className="small" data-testid="rb-loo-status">{LOO_STATUS_TEXT[l.status]}</p>
      {has && (
        <figure className="rb-loo-fig">
          <div className="rb-loo-plot" aria-hidden="true">
            <span className="rb-strip">
              {dom.ticks.map((t) => <span key={t} className="rb-strip__grid" style={{ left: dom.pos(t) }} />)}
              <span className="rb-strip__zero" style={{ left: dom.pos(0) }} />
              <span className="rb-strip__range" style={{ left: dom.pos(l.min!), width: `calc(${dom.pos(l.max!)} - ${dom.pos(l.min!)})` }} />
              <span className="rb-strip__est rb-strip__est--primary" style={{ left: dom.pos(run.estimate) }} />
            </span>
          </div>
          <Axis dom={dom} label="Hatched band: range of the leave-one-out point estimates, not a confidence interval. Diamond: primary estimate." />
          <figcaption className="sr-only">
            Leave-one-out point estimates range from {fmt(l.min!)} to {fmt(l.max!)}; primary estimate {fmt(run.estimate)}.
          </figcaption>
        </figure>
      )}
    </div>
  );
}

function PlanningView({ rob }: { rob: Robustness }) {
  const p = rob.planning;
  const items: [string, number][] = [["0.2 SD (small)", p.power_small], ["0.5 SD (medium)", p.power_medium], ["0.8 SD (large)", p.power_large]];
  return (
    <div className="rb-block" data-testid="rb-planning">
      <h4>What this design could detect</h4>
      <p className="rb-mde" data-testid="rb-mde80">
        80% power from a difference of <strong>{p.mde80.toPrecision(3)}</strong> residual SD.
      </p>
      <ul className="rb-power" aria-label="Power by standardized difference">
        {items.map(([label, v]) => (
          <li key={label} data-testid="rb-power">
            <span className="rb-power__label">{label}</span>
            <span className="rb-power__bar" aria-hidden="true">
              <span style={{ width: `${(v * 100).toFixed(1)}%` }} />
              <span className="rb-power__ref" />
            </span>
            <span className="rb-power__val">{Math.round(v * 100)}%</span>
          </li>
        ))}
      </ul>
      <p className="small">
        Planning values from the design only (group sizes and adjustment terms), not from the observed effect. Two-sided α = 0.05, noncentral t with the df of the analysis, homoskedastic Gaussian errors. HC3 intervals are not covered by this calculation. The 80% reference is marked on each bar.
      </p>
    </div>
  );
}

function Notes({ run, rob }: { run: Run; rob: RobustnessState }) {
  const notes = diagnostics(run, rob);
  return (
    <div className="rb-block" data-testid="rb-notes">
      <h4>Observations and possible next checks</h4>
      {notes.length === 0 ? (
        <p className="small" data-testid="rb-notes-empty">No flags from the available checks.</p>
      ) : (
        <ul className="rb-notes">
          {notes.map((n) => (
            <li key={n.id} data-testid="rb-note" data-note={n.id}>
              <p>{n.observation}</p>
              <p className="rb-notes__next"><span>Next check:</span> {n.next}</p>
            </li>
          ))}
        </ul>
      )}
      <p className="small">These notes describe the numbers above. They do not explain why a result occurred and never change the primary verdict.</p>
    </div>
  );
}

export function RobustnessPanel({ run }: { run: Run }) {
  const rob = checkRobustness(run);
  return (
    <section className="robustness" aria-label="Robustness and design checks" data-testid="robustness" data-state={rob.state}>
      <h3 className="robustness__title">Robustness and design checks</h3>
      {rob.state === "absent" && (
        <p className="notice" data-testid="rb-absent">This run was made with an earlier workbench version that did not compute robustness checks. None are shown for it.</p>
      )}
      {rob.state === "invalid" && (
        <p className="notice notice--error" data-testid="rb-invalid">Robustness data for this run did not pass validation ({rob.reason}) and is not shown.</p>
      )}
      {rob.state === "valid" && (
        <>
          {rob.value.variants.length > 0 ? <SpecificationForest run={run} rob={rob.value} /> : (
            <div className="rb-block" data-testid="rb-spec-none"><h4>Alternative specifications</h4><p className="small">No adjustment terms, so there are no alternative specifications.</p></div>
          )}
          <div className="rb-pair">
            <LeaveOneOut run={run} rob={rob.value} />
            <PlanningView rob={rob.value} />
          </div>
        </>
      )}
      {rob.state !== "absent" && <Notes run={run} rob={rob} />}
    </section>
  );
}

/** Pre-lock summary of what the run will compute, from the audit alone. */
export function PlannedChecks({ covariates, nDonors, nGenes }: { covariates: string[]; nDonors: number; nGenes: number }) {
  const k = covariates.length;
  const overBudget = nGenes * nDonors * nDonors > LOO_BUDGET;
  return (
    <div className="planned" data-testid="planned-checks">
      <p className="planned__title">Sensitivity checks that will run with the primary</p>
      <ul>
        <li>
          {k === 0 && "No adjustment terms, so no alternative specifications."}
          {k === 1 && `Group-only model without ${covariates[0]}.`}
          {k >= 2 && `Group-only model, then the primary model omitting each term in turn (${covariates.join(", ")}).`}
        </li>
        <li>
          {overBudget
            ? "Leave-one-donor-out will be skipped: genes × donors² exceeds 60 million. No subsampling."
            : `Leave-one-donor-out: ${nDonors} refits, each with renormalisation. Only counts of sign changes and the range of estimates are reported.`}
        </li>
        <li>Design-based power and the smallest difference detectable with 80% power.</li>
      </ul>
      <p className="small">These are descriptive. The primary model and its verdict are fixed by the lock and cannot be replaced by an alternative.</p>
    </div>
  );
}
