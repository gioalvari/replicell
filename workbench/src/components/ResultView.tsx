import { useId } from "react";
import { downloadText, fmt, fmtDate, fmtP, robustnessToCsv, runToCsv, runToJson, safeFileStem } from "../format";
import { RobustnessPanel } from "./Robustness";
import type { Run, Verdict } from "../types";
import { EffectPlot } from "./EffectPlot";
import { parseDiagnostics } from "../diagnostics";
import { BadgeRow, DiagnosticsPanel, SpecificityWarning } from "./Diagnostics";

const VERDICT: Record<Verdict, { label: string; tone: string }> = {
  supported: { label: "Supported direction", tone: "support" },
  opposite: { label: "Opposite direction", tone: "opposite" },
  inconclusive: { label: "Inconclusive", tone: "inconclusive" },
};

export function VerdictBadge({ verdict }: { verdict: Verdict }) {
  const v = VERDICT[verdict];
  return (
    <span className={`badge badge--${v.tone}`} data-testid="verdict-badge" data-verdict={verdict}>
      <svg viewBox="0 0 10 10" aria-hidden="true" focusable="false">
        {verdict === "supported" && <polyline points="1.5,5.2 4,7.6 8.6,2.4" />}
        {verdict === "opposite" && <path d="M2 2 L8 8 M8 2 L2 8" />}
        {verdict === "inconclusive" && <line x1="1.5" x2="8.5" y1="5" y2="5" />}
      </svg>
      {v.label}
    </span>
  );
}

function sentence(run: Run): string {
  const side = run.expected === "positive" ? "above" : "below";
  const head = `The signature predicts a case − control difference ${side} zero. `;
  if (run.verdict === "supported") return `${head}The 95% confidence interval lies entirely ${side} zero.`;
  if (run.verdict === "opposite") return `${head}The 95% confidence interval lies entirely on the other side of zero.`;
  return `${head}The 95% confidence interval includes zero, so the direction is not resolved by these data. This is not evidence of no difference.`;
}

export function ResultView({ run, headingLevel = 2, projectLabel }: { run: Run; headingLevel?: 2 | 3; projectLabel?: string }) {
  const H = headingLevel === 2 ? "h2" : "h3";
  const hid = useId();
  const mapped = run.n_up + run.n_down;
  const partial = run.missing_genes.length > 0;
  const robCsv = robustnessToCsv(run);
  const diag = run.diagnostics === undefined ? null : parseDiagnostics(run.diagnostics);
  const stem = `${safeFileStem(run.title)}-${run.id.replace(/[^A-Za-z0-9_-]/g, "").slice(0, 16)}`;

  return (
    <article className="result print-area" data-testid="result" data-run-id={run.id} aria-labelledby={hid}>
      <header className="result__head">
        <p className="meta">{run.cell_type} · {fmtDate(run.created_utc)} · exploratory run{projectLabel ? <> · <span data-testid="result-project">{projectLabel}</span></> : null}</p>
        <H id={hid} className="result__title">{run.title}</H>
        <BadgeRow verdictBadge={<VerdictBadge verdict={run.verdict} />} diag={diag} />
        <p className="result__sentence" data-testid="result-sentence">{sentence(run)}</p>
        {diag && <SpecificityWarning spec={diag.specificity} verdict={run.verdict} />}
      </header>

      <EffectPlot
        estimate={run.estimate}
        ciLow={run.ci_low}
        ciHigh={run.ci_high}
        expected={run.expected}
        label="Signature score difference, case − control (log₂ CPM units)"
      />

      <div className="result__grid">
        <dl className="facts" data-testid="result-figures">
          <dt>Estimate</dt><dd>{fmt(run.estimate)}</dd>
          <dt>95% CI</dt><dd>{fmt(run.ci_low)} to {fmt(run.ci_high)}</dd>
          <dt>Standard error (robust)</dt><dd>{fmt(run.se)}</dd>
          <dt>p (two-sided, df {fmt(run.df, 1)})</dt><dd>{fmtP(run.p_value)}</dd>
          <dt>Donors</dt><dd>{run.n_case} case / {run.n_control} control</dd>
          <dt>Signature genes used</dt><dd>{mapped} of {run.signature_total} ({run.n_up} up, {run.n_down} down)</dd>
          <dt>Adjustment</dt><dd>{run.covariates.length ? run.covariates.join(", ") : "None"}</dd>
        </dl>
        <div className="context">
          <h4>How to read this</h4>
          <ul>
            <li>Exploratory, single-dataset run. It is not a preregistration and makes no causal claim.</li>
            {partial && (
              <li data-testid="result-partial"><strong>Incomplete signature.</strong> {run.missing_genes.length} of {run.signature_total} signature genes were not found and the score uses the rest.</li>
            )}
            {run.verdict === "inconclusive" && <li>An interval that includes zero cannot separate a small effect from none.</li>}
            <li>The interval is nominal 95% for this run only; no correction across runs.</li>
            {run.warnings.map((w, i) => <li key={i}>{w}</li>)}
          </ul>
        </div>
      </div>

      <DiagnosticsPanel diag={diag} estimate={run.estimate} expected={run.expected} />

      <RobustnessPanel run={run} />

      <section className="provenance" aria-label="Method and provenance">
        <h4>Method and provenance</h4>
        <dl className="facts facts--compact">
          <dt>Method</dt><dd>TMM log₂ CPM (prior 2); score = mean(up) − mean(down), minus the same difference in background genes of similar expression; linear model with group and adjustment terms; HC2 standard errors with Satterthwaite df. Runs saved before v0.9 did not subtract background genes and used HC3.</dd>
          <dt>Protocol SHA-256</dt><dd className="mono">{run.protocol_sha256}</dd>
          <dt>Run ID</dt><dd className="mono">{run.id}</dd>
          <dt>Software</dt><dd>R {run.r_version} · edgeR {run.edger_version} · sandwich {run.sandwich_version}</dd>
        </dl>
      </section>

      <div className="actions no-print" role="group" aria-label="Export this run">
        <button type="button" className="btn" data-testid="export-json" onClick={() => downloadText(`${stem}.json`, runToJson(run), "application/json")}>Download JSON</button>
        <button type="button" className="btn" data-testid="export-csv" onClick={() => downloadText(`${stem}.csv`, runToCsv(run), "text/csv;charset=utf-8")}>Download CSV</button>
        {robCsv && (
          <button type="button" className="btn" data-testid="export-robustness-csv" onClick={() => downloadText(`${stem}-robustness.csv`, robCsv, "text/csv;charset=utf-8")}>Download robustness CSV</button>
        )}
        <button type="button" className="btn" data-testid="export-print" onClick={() => window.print()}>Print or save as PDF</button>
      </div>
    </article>
  );
}
