import { useId } from "react";
import { downloadText, fmt, fmtP, niceTicks, tickDecimals } from "../format";
import { mimeFor, type CohortEstimate, type H5adAudit, type H5adRun, type Mode, type Pooled } from "../h5ad";
import type { Expected, Verdict } from "../types";
import { EffectPlot } from "./EffectPlot";
import { VerdictBadge } from "./ResultView";
import { BadgeRow, CohortDiagnostics, DiagnosticsPanel, SpecificityWarning } from "./Diagnostics";

const KIND_LABEL: Record<Mode, string> = { single: "One study", multi: "Several cohorts", paired: "Paired, one study" };

export function H5adAuditView({ audit }: { audit: H5adAudit }) {
  const paired = audit.kind === "paired";
  return (
    <div className="audit" data-testid="h5ad-audit">
      <p className="meta">Design: <strong data-testid="h5ad-audit-kind">{KIND_LABEL[audit.kind]}</strong></p>
      {audit.blockers.length > 0 ? (
        <div className="notice notice--error" role="alert" data-testid="h5ad-blockers">
          <p><strong>{audit.blockers.length === 1 ? "1 problem stops" : `${audit.blockers.length} problems stop`} this run:</strong></p>
          <ul className="blockers">{audit.blockers.map((b, i) => <li key={i}>{b}</li>)}</ul>
        </div>
      ) : (
        <p className="ok" data-testid="h5ad-audit-ok">No blockers found. Review the coverage and warnings, then confirm below.</p>
      )}
      <div className="table-wrap">
        <table className="table" data-testid="h5ad-audit-table">
          <caption className="sr-only">Audit summary per study</caption>
          <thead>
            <tr>
              <th scope="col">Study</th>
              <th scope="col" className="num">{paired ? "Complete pairs" : "Case donors"}</th>
              {!paired && <th scope="col" className="num">Control donors</th>}
              <th scope="col" className="num">Signature genes found</th>
              <th scope="col">Warnings</th>
            </tr>
          </thead>
          <tbody>
            {audit.studies.map((s) => {
              const found = s.n_up + s.n_down;
              const partial = found < s.signature_total;
              return (
                <tr key={s.label}>
                  <th scope="row" className="mono">{s.label}</th>
                  <td className="num">{s.n_case}</td>
                  {!paired && <td className="num">{s.n_control}</td>}
                  <td className="num">
                    <span className={partial ? "partial" : undefined}>{found} / {s.signature_total}</span>
                    <span className="small"> ({s.n_up} up, {s.n_down} down)</span>
                  </td>
                  <td>{s.warnings.length === 0 ? <span className="small">None</span> : <ul className="warnings warnings--cell">{s.warnings.map((w, i) => <li key={i}>{w}</li>)}</ul>}</td>
                </tr>
              );
            })}
          </tbody>
        </table>
      </div>
      {paired && <p className="small">For paired designs, case and control counts both equal the number of complete pairs; they are not independent observations.</p>}
      <p className="small">Protocol lock: <span className="mono" data-testid="h5ad-audit-sha">{audit.protocol_sha256}</span></p>
    </div>
  );
}

/** Direction call for the combined estimate, from its 95% CI only. */
function pooledCall(p: Pooled | null, expected: Expected): Verdict {
  if (!p) return "inconclusive";
  const s = expected === "positive" ? 1 : -1;
  if (p.ci_low * s > 0 && p.ci_high * s > 0) return "supported";
  if (p.ci_low * s < 0 && p.ci_high * s < 0) return "opposite";
  return "inconclusive";
}

function Forest({ studies, pooled, expected }: { studies: CohortEstimate[]; pooled: Pooled | null; expected: Expected }) {
  const uid = useId();
  const vals = [0, ...studies.flatMap((s) => [s.ci_low, s.ci_high])];
  if (pooled) vals.push(pooled.ci_low, pooled.ci_high, ...[pooled.pred_low, pooled.pred_high].filter((v): v is number => v !== null));
  const lo = Math.min(...vals), hi = Math.max(...vals);
  const pad = (hi - lo || 1) * 0.06;
  const ticks = niceTicks(lo - pad, hi + pad, 6);
  const t0 = ticks[0] ?? lo, t1 = ticks[ticks.length - 1] ?? hi;
  const d = tickDecimals(ticks);
  const row = 28, top = 26, L = 16, R = 16, W = 640;
  const rows = studies.length + (pooled ? 1 : 0);
  const yAxis = top + rows * row + 6;
  const H = yAxis + 30;
  const sx = (x: number) => L + ((x - t0) / (t1 - t0 || 1)) * (W - L - R);
  const z = sx(0);
  const shadeX = expected === "positive" ? z : L;
  const shadeW = expected === "positive" ? W - R - z : z - L;
  const desc = `Per-cohort estimates with 95% confidence intervals${pooled ? " and the combined estimate" : ""}. Zero marks no difference; the expected direction is ${expected === "positive" ? "above" : "below"} zero. The same numbers are in the table.`;

  return (
    <figure className="effect forest" data-testid="h5ad-forest">
      <svg viewBox={`0 0 ${W} ${H}`} role="img" aria-labelledby={`${uid}-t ${uid}-d`}>
        <title id={`${uid}-t`}>Cohort estimates</title>
        <desc id={`${uid}-d`}>{desc}</desc>
        <rect className="effect__shade" x={shadeX} y={top - 16} width={Math.max(0, shadeW)} height={yAxis - top + 16} />
        <text className="effect__cue" x={expected === "positive" ? z + 6 : z - 6} y={top - 4} textAnchor={expected === "positive" ? "start" : "end"}>
          {expected === "positive" ? "expected direction →" : "← expected direction"}
        </text>
        {ticks.map((t) => (
          <g key={t}>
            <line className="effect__grid" x1={sx(t)} x2={sx(t)} y1={top} y2={yAxis} />
            <text className="effect__tick" x={sx(t)} y={yAxis + 18} textAnchor="middle">{fmt(t, d)}</text>
          </g>
        ))}
        <line className="effect__axis" x1={L} x2={W - R} y1={yAxis} y2={yAxis} />
        <line className="effect__zero" x1={z} x2={z} y1={top - 16} y2={yAxis} />
        {studies.map((s, i) => {
          const y = top + i * row + row / 2;
          return (
            <g key={s.label}>
              <line className="effect__ci" x1={sx(s.ci_low)} x2={sx(s.ci_high)} y1={y} y2={y} />
              <rect className="forest__est" x={sx(s.estimate) - 5} y={y - 5} width={10} height={10} />
              <text className="forest__lab" x={sx(s.ci_high) + 6 > W - 120 ? sx(s.ci_low) - 6 : sx(s.ci_high) + 6} y={y + 4}
                textAnchor={sx(s.ci_high) + 6 > W - 120 ? "end" : "start"}>{s.label}</text>
            </g>
          );
        })}
        {pooled && (() => {
          const y = top + studies.length * row + row / 2;
          return (
            <g>
              {pooled.pred_low !== null && pooled.pred_high !== null && (
                <line className="forest__pi" x1={sx(pooled.pred_low)} x2={sx(pooled.pred_high)} y1={y} y2={y} />
              )}
              <polygon className="effect__est" points={`${sx(pooled.ci_low)},${y} ${sx(pooled.estimate)},${y - 8} ${sx(pooled.ci_high)},${y} ${sx(pooled.estimate)},${y + 8}`} />
            </g>
          );
        })()}
      </svg>
      <figcaption>
        Squares: cohort estimates with robust 95% confidence intervals.{pooled ? " Diamond: combined random-effects estimate and its 95% interval." : ""}
        {pooled && pooled.pred_low !== null ? " Dashed line: approximate 95% prediction interval for a new comparable cohort." : ""} Dashed vertical line: zero.
      </figcaption>
    </figure>
  );
}

export function H5adResultView({ run, title, expected }: { run: H5adRun; title: string; expected: Expected }) {
  const inf = run.inference;
  const call = run.kind === "multi" ? pooledCall(run.pooled, expected) : inf?.verdict ?? "inconclusive";
  return (
    <article className="result" aria-labelledby="h5ad-result-title" data-testid="h5ad-result" data-kind={run.kind}>
      <header className="result__head">
        <p className="tag">{KIND_LABEL[run.kind]} · not saved to history</p>
        <h2 id="h5ad-result-title" className="result__title">{title}</h2>
        <BadgeRow verdictBadge={<span data-testid="h5ad-verdict" data-verdict={call}><VerdictBadge verdict={call} /></span>} diag={run.diagnostics} />
        {run.diagnostics && <SpecificityWarning spec={run.diagnostics.specificity} verdict={call} />}
        {run.kind === "multi" && (
          <p className="result__sentence" data-testid="h5ad-combined">
            {run.pooled
              ? <>Combined estimate {fmt(run.pooled.estimate)} (95% CI {fmt(run.pooled.ci_low)} to {fmt(run.pooled.ci_high)}). I² {fmt(run.pooled.i2_percent, 0)}%, τ² {fmt(run.pooled.tau2)}.{" "}
                  {run.pooled.pred_low !== null && run.pooled.pred_high !== null
                    ? <>Prediction interval {fmt(run.pooled.pred_low)} to {fmt(run.pooled.pred_high)}.</>
                    : <>No prediction interval with fewer than five cohorts.</>}</>
              : <>No combined estimate: with two cohorts the estimates are shown side by side only. Read the result as inconclusive.</>}
          </p>
        )}
      </header>

      {inf && (
        <>
          <EffectPlot estimate={inf.estimate} ciLow={inf.ci_low} ciHigh={inf.ci_high} expected={expected}
            method={run.kind === "paired" ? "paired t" : "robust"} label={run.kind === "paired" ? "Within-person signed score difference" : "Adjusted signed score difference (case − control)"} />
          <dl className="facts" data-testid="h5ad-inference">
            <dt>Estimate</dt><dd>{fmt(inf.estimate)}</dd>
            <dt>95% CI</dt><dd>{fmt(inf.ci_low)} to {fmt(inf.ci_high)}</dd>
            <dt>SE</dt><dd>{fmt(inf.se)}</dd>
            <dt>Degrees of freedom</dt><dd>{fmt(inf.df, 1)}</dd>
            <dt>p-value (two-sided)</dt><dd>{fmtP(inf.p_value)}</dd>
          </dl>
        </>
      )}

      {run.paired && (
        <section className="planned pairdiag" aria-labelledby="h5ad-pairs" data-testid="h5ad-pair-diagnostics">
          <h3 id="h5ad-pairs" className="planned__title">Pair diagnostics (descriptive)</h3>
          <dl className="facts facts--compact">
            <dt>Complete pairs</dt><dd data-testid="h5ad-n-pairs">{run.paired.n_pairs}</dd>
            <dt>Sign test p-value</dt><dd>{fmtP(run.paired.sign_p_value)}</dd>
            <dt>Leave-one-pair-out range</dt><dd>{fmt(run.paired.loo_min)} to {fmt(run.paired.loo_max)}</dd>
            <dt>Omissions that flip the sign</dt><dd data-testid="h5ad-loo-flips">{run.paired.loo_flips}</dd>
          </dl>
          <p className="small">Inference is a two-sided one-sample t test on paired score differences. The sign test and omissions are descriptive checks.</p>
        </section>
      )}

      {run.studies.length > 0 && (
        <section aria-labelledby="h5ad-cohorts" className="provenance">
          <h3 id="h5ad-cohorts">{run.kind === "multi" ? "Cohort estimates" : "Study estimate"}</h3>
          {run.kind === "multi" && <Forest studies={run.studies} pooled={run.pooled} expected={expected} />}
          <div className="table-wrap">
            <table className="table h5-estimates" data-testid="h5ad-estimates">
              <thead>
                <tr>
                  <th scope="col">Study</th>
                  <th scope="col" className="num">{run.kind === "paired" ? "Pairs" : "Case / control"}</th>
                  <th scope="col" className="num">Estimate</th>
                  <th scope="col" className="num">95% CI</th>
                </tr>
              </thead>
              <tbody>
                {run.studies.map((s) => (
                  <tr key={s.label}>
                    <th scope="row" className="mono">{s.label}</th>
                    <td className="num">{run.kind === "paired" ? s.n_case : `${s.n_case} / ${s.n_control}`}</td>
                    <td className="num">{fmt(s.estimate)}</td>
                    <td className="num">{fmt(s.ci_low)} to {fmt(s.ci_high)}</td>
                  </tr>
                ))}
                {run.pooled && (
                  <tr className="row--pooled">
                    <th scope="row">Combined</th>
                    <td className="num">—</td>
                    <td className="num">{fmt(run.pooled.estimate)}</td>
                    <td className="num">{fmt(run.pooled.ci_low)} to {fmt(run.pooled.ci_high)}</td>
                  </tr>
                )}
              </tbody>
            </table>
          </div>
        </section>
      )}

      {run.kind !== "multi" && run.diagnostics && (
        <DiagnosticsPanel diag={run.diagnostics} estimate={inf?.estimate ?? null} expected={expected} paired={run.kind === "paired"} />
      )}
      {run.kind === "multi" && run.studies.length > 0 && <CohortDiagnostics studies={run.studies} expected={expected} />}

      <section className="provenance" aria-labelledby="h5ad-files">
        <h3 id="h5ad-files">Downloads</h3>
        <p className="small">This result is not kept. Download what you need before you leave this page or switch project.</p>
        {run.files.length === 0 ? <p className="empty" data-testid="h5ad-no-files">The server returned no downloadable files.</p> : (
          <ul className="downloads" data-testid="h5ad-downloads">
            {run.files.map((f) => (
              <li key={f.name}>
                <button type="button" className="btn btn--quiet" data-testid={`h5ad-download-${f.name}`}
                  onClick={() => downloadText(f.name, f.text, mimeFor(f.name) ?? "text/plain;charset=utf-8")}>
                  {f.name} <span className="small">({Math.max(1, Math.round(new Blob([f.text]).size / 1024))} KiB)</span>
                </button>
              </li>
            ))}
          </ul>
        )}
        <p className="small">Protocol lock: <span className="mono" data-testid="h5ad-result-sha">{run.protocol_sha256}</span>. The lock binds these selections and the signature; it does not certify raw counts, independence or eligibility.</p>
      </section>
    </article>
  );
}
