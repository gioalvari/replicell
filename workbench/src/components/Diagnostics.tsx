import { useId, type ReactNode } from "react";
import { fmt, fmtP, niceTicks, tickDecimals } from "../format";
import type { Adjusted, BalanceItem, Diagnostics as Diag, Specificity } from "../diagnostics";
import type { Expected, Verdict } from "../types";

const CALL_TEXT: Record<Specificity["call"], string> = {
  specific: "Beyond random gene sets",
  not_specific: "Not beyond random gene sets",
  unavailable: "Random-set check unavailable",
};

const pct = (x: number) => `${Math.round(x * 100)}%`;
const count = (x: number | null) => (x === null ? "—" : Math.round(x).toLocaleString("en-GB"));

/** Second badge, shown beside (never instead of) the verdict badge. */
export function SpecificityBadge({ spec }: { spec: Specificity }) {
  return (
    <span className={`badge badge--spec badge--spec-${spec.call}`} data-testid="specificity-badge" data-call={spec.call}>
      <svg viewBox="0 0 10 10" aria-hidden="true" focusable="false">
        {spec.call === "specific" && <><circle cx="5" cy="5" r="3.6" /><circle cx="5" cy="5" r="1.2" /></>}
        {spec.call === "not_specific" && <><circle cx="5" cy="5" r="3.6" /><line x1="2.4" y1="7.6" x2="7.6" y2="2.4" /></>}
        {spec.call === "unavailable" && <circle cx="5" cy="5" r="3.6" strokeDasharray="1.6 1.4" />}
      </svg>
      <span className="sr-only">Random-set check: </span>{CALL_TEXT[spec.call]}
    </span>
  );
}

/** Plain warning when a supported verdict is not beyond random gene sets. */
export function SpecificityWarning({ spec, verdict, who = "" }: { spec: Specificity; verdict: Verdict; who?: string }) {
  if (verdict !== "supported" || spec.call !== "not_specific") return null;
  return (
    <p className="notice notice--warn spec-warning" role="note" data-testid="specificity-warning">
      <strong>Read the “supported” result with care{who}.</strong> Random gene sets of the same size and expression level
      move about as much as this signature{spec.null_supported_rate !== null ? <> ({pct(spec.null_supported_rate)} of them would also be called “supported”)</> : null}.
      The direction may reflect a broad shift between the groups rather than this signature in particular.
    </p>
  );
}

/** Header badges: verdict first, unchanged, then the random-set check. */
export function BadgeRow({ verdictBadge, diag }: { verdictBadge: ReactNode; diag: Diag | null }) {
  return (
    <div className="badges">
      {verdictBadge}
      {diag && <SpecificityBadge spec={diag.specificity} />}
    </div>
  );
}

function NullPlot({ spec, estimate, expected }: { spec: Specificity; estimate: number; expected: Expected }) {
  const uid = useId();
  if (spec.null_low === null || spec.null_high === null) return null;
  const vals = [0, estimate, spec.null_low, spec.null_high, ...(spec.null_mean !== null ? [spec.null_mean] : [])];
  const lo = Math.min(...vals), hi = Math.max(...vals);
  const pad = (hi - lo || 1) * 0.08;
  const ticks = niceTicks(lo - pad, hi + pad, 4);
  const t0 = ticks[0] ?? lo, t1 = ticks[ticks.length - 1] ?? hi;
  const d = tickDecimals(ticks);
  const W = 360, L = 14, R = 14, y = 30, yAxis = 52, H = 74;
  const sx = (x: number) => L + ((x - t0) / (t1 - t0 || 1)) * (W - L - R);
  const desc = `Middle 95% of random gene-set estimates runs from ${fmt(spec.null_low)} to ${fmt(spec.null_high)}${spec.null_mean !== null ? `, average ${fmt(spec.null_mean)}` : ""}. The signature estimate is ${fmt(estimate)}. Expected direction is ${expected === "positive" ? "above" : "below"} zero.`;
  return (
    <figure className="nullplot" data-testid="specificity-plot">
      <svg viewBox={`0 0 ${W} ${H}`} role="img" aria-labelledby={`${uid}-t ${uid}-d`}>
        <title id={`${uid}-t`}>Signature estimate compared with random gene sets</title>
        <desc id={`${uid}-d`}>{desc}</desc>
        {ticks.map((t) => (
          <g key={t}>
            <line className="effect__grid" x1={sx(t)} x2={sx(t)} y1={10} y2={yAxis} />
            <text className="nullplot__tick" x={sx(t)} y={yAxis + 16} textAnchor={t === t0 ? "start" : t === t1 ? "end" : "middle"}>{fmt(t, d)}</text>
          </g>
        ))}
        <line className="effect__axis" x1={L} x2={W - R} y1={yAxis} y2={yAxis} />
        <rect className="nullplot__band" x={sx(spec.null_low)} y={y - 9} width={Math.max(2, sx(spec.null_high) - sx(spec.null_low))} height={18} />
        {spec.null_mean !== null && <line className="nullplot__mean" x1={sx(spec.null_mean)} x2={sx(spec.null_mean)} y1={y - 9} y2={y + 9} />}
        <line className="effect__zero" x1={sx(0)} x2={sx(0)} y1={6} y2={yAxis} />
        <polygon className="effect__est" points={`${sx(estimate)},${y - 9} ${sx(estimate) + 7},${y} ${sx(estimate)},${y + 9} ${sx(estimate) - 7},${y}`} />
      </svg>
      <figcaption className="nullplot__key">
        <span><i className="key key--band" aria-hidden="true" />Middle 95% of random sets</span>
        <span><i className="key key--est" aria-hidden="true" />Signature estimate</span>
        <span><i className="key key--zero" aria-hidden="true" />Zero</span>
      </figcaption>
    </figure>
  );
}

function SpecSection({ diag, estimate, expected, paired = false }: { diag: Diag; paired?: boolean; estimate: number | null; expected: Expected }) {
  const spec = diag.specificity;
  const uneven = diag.balance.depth?.flag || diag.balance.cells?.flag;
  return (
    <div className="diag__block" data-testid="specificity">
      <h4>Compared with random gene sets</h4>
      {diag.version === 1 && uneven && spec.status === "ok" && (
        <p className="notice notice--warn" role="note" data-testid="specificity-old">
          <strong>Do not rely on this check{paired ? " or on the verdict" : ""}.</strong> This run was made with version 0.7, which gives
          false alarms when cells or reads are uneven. Run the analysis again with this version.
        </p>
      )}
      {spec.status === "unavailable" ? (
        <p className="small">{paired && uneven ? "Not run: in paired designs this check is not reliable when cells or reads differ this much." : "Not enough measured genes outside the signature at matching expression levels to draw fair random sets, so this check was not run."}</p>
      ) : (
        <>
          {estimate !== null && <NullPlot spec={spec} estimate={estimate} expected={expected} />}
          <dl className="facts facts--compact diag__facts">
            <dt>Random sets drawn</dt><dd>{spec.n_sets.toLocaleString("en-GB")}</dd>
            <dt>Share at least as extreme</dt><dd data-testid="specificity-p">p = {fmtP(spec.p_value ?? NaN)}</dd>
            <dt>Random sets also “supported”</dt><dd>{spec.null_supported_rate !== null ? pct(spec.null_supported_rate) : "—"}</dd>
            <dt>Middle 95% of random estimates</dt><dd>{fmt(spec.null_low ?? NaN)} to {fmt(spec.null_high ?? NaN)}</dd>
          </dl>
        </>
      )}
      <p className="small diag__caveat">
        Each random set has the same number of up and down genes, matched on average expression, and goes through the same model.
        {diag.version === 2 && " The average shift of the random sets is subtracted before comparing."}
        This resamples genes, not people: random genes move together less than a real gene programme, so the p-value can be too small.
        Read it as a descriptive check, not a second test.
      </p>
    </div>
  );
}

function adjustedText(a: Adjusted, what: string): ReactNode {
  if (a.status === "not_applicable") return "Not applicable: in a paired design each person is compared with themselves.";
  if (a.status === "unavailable") return `The model with log(${what}) added could not be fitted.`;
  return <>{fmt(a.estimate ?? NaN)} (95% CI {fmt(a.ci_low ?? NaN)} to {fmt(a.ci_high ?? NaN)}). A sensitivity check, not a better estimate.</>;
}

function flagText(item: BalanceItem, kind: "cells" | "depth", paired: boolean): string {
  const unit = paired ? "sample" : "donor";
  const parts: string[] = [];
  const r = item.ratio;
  if (r !== null && (r >= 1.5 || r <= 1 / 1.5)) {
    parts.push(`The median ${kind === "cells" ? "number of cells" : "sequencing depth"} per ${unit} differs between the ${paired ? "conditions" : "groups"} (ratio ${fmt(r, 2)}).`);
  }
  if ((item.low_donors ?? 0) > 0) parts.push(`${item.low_donors} ${unit}${item.low_donors === 1 ? " has" : "s have"} fewer than 50 cells.`);
  if (parts.length === 0) parts.push(`${kind === "cells" ? "Cell numbers" : "Sequencing depth"} are flagged as unbalanced.`);
  return parts.join(" ");
}

function BalanceRow({ item, kind, paired }: { item: BalanceItem | null; kind: "cells" | "depth"; paired: boolean }) {
  const unit = paired ? "sample" : "donor";
  const title = kind === "cells" ? `Cells per ${unit}` : `Sequencing depth per ${unit} (counts)`;
  const [a, b] = paired ? ["Condition", "Reference"] : ["Case", "Control"];
  return (
    <div className="diag__bal" data-testid={`balance-${kind}`}>
      <h5>{title}</h5>
      {item === null ? (
        <p className="small">{kind === "cells" ? "Not known for count-table input." : "Not available for this run."}</p>
      ) : (
        <>
          <dl className="facts facts--compact diag__facts">
            <dt>{a} median</dt><dd>{count(item.case_median)}</dd>
            <dt>{b} median</dt><dd>{count(item.control_median)}</dd>
            <dt>Ratio ({a.toLowerCase()} ÷ {b.toLowerCase()})</dt><dd>{item.ratio === null ? "—" : fmt(item.ratio, 2)}</dd>
            {kind === "cells" && <><dt>{paired ? "Samples" : "Donors"} under 50 cells</dt><dd>{item.low_donors ?? "—"}</dd></>}
            <dt>Adjusted for log({kind === "cells" ? "cells" : "depth"})</dt>
            <dd data-testid={`balance-adjusted-${kind}`} data-status={item.adjusted.status}>{adjustedText(item.adjusted, kind === "cells" ? "cells" : "depth")}</dd>
          </dl>
          {item.flag && (
            <p className="notice notice--warn" role="note" data-testid="balance-flag">
              {flagText(item, kind, paired)} This alone can move the score.{paired ? " Replicell removes reads from the deeper sample of each pair to limit this." : ""}{item.adjusted.status === "ok" ? " Compare the adjusted value above: a large change means the result leans on this difference." : ""}
            </p>
          )}
        </>
      )}
    </div>
  );
}

interface Props {
  diag: Diag | null | undefined;
  estimate: number | null;
  expected: Expected;
  paired?: boolean;
  headingLevel?: 3 | 4;
}

/** Full diagnostics panel; for older saved runs without diagnostics, a short note. */
export function DiagnosticsPanel({ diag, estimate, expected, paired = false, headingLevel = 3 }: Props) {
  const H = headingLevel === 3 ? "h3" : "h4";
  if (!diag) {
    return <p className="small diag__legacy" data-testid="diagnostics-absent">Random-set and cell/depth checks are not available for this older run.</p>;
  }
  return (
    <section className="diag" data-testid="diagnostics" aria-label="Specificity and balance checks">
      <H className="diag__title">Specificity and balance checks</H>
      <p className="small diag__lede">These checks do not change the estimate, interval or verdict above.</p>
      <div className="diag__grid">
        <SpecSection diag={diag} estimate={estimate} expected={expected} paired={paired} />
        <div className="diag__block">
          <h4>Cells and depth per {paired ? "sample" : "donor"}</h4>
          <BalanceRow item={diag.balance.cells} kind="cells" paired={paired} />
          <BalanceRow item={diag.balance.depth} kind="depth" paired={paired} />
          <p className="small diag__caveat">The cut-offs (ratio beyond 1.5 either way, or fewer than 50 cells) are product rules, not statistical tests. Fewer cells can be part of the disease itself.</p>
        </div>
      </div>
    </section>
  );
}

function cohortCall(lo: number, hi: number, expected: Expected): Verdict {
  const s = expected === "positive" ? 1 : -1;
  if (lo * s > 0 && hi * s > 0) return "supported";
  if (lo * s < 0 && hi * s < 0) return "opposite";
  return "inconclusive";
}

function flagCell(item: BalanceItem | null, none: string) {
  if (item === null) return <span className="small">{none}</span>;
  return item.flag
    ? <span className="diag__flag">Imbalance{item.ratio !== null ? ` · ratio ${fmt(item.ratio, 2)}` : ""}</span>
    : <span className="small">No flag{item.ratio !== null ? ` · ratio ${fmt(item.ratio, 2)}` : ""}</span>;
}

export interface CohortDiagRow { label: string; estimate: number; ci_low: number; ci_high: number; diagnostics: Diag | null }

/** Multi-cohort: one compact row per cohort, full details in a disclosure. */
export function CohortDiagnostics({ studies, expected }: { studies: CohortDiagRow[]; expected: Expected }) {
  return (
    <section className="diag" aria-labelledby="h5ad-diag-title">
      <h3 id="h5ad-diag-title" className="diag__title">Specificity and balance per cohort</h3>
      <p className="small diag__lede">These checks do not change any estimate or the combined result. Open a cohort for details.</p>
      <ul className="diag__cohorts">
        {studies.map((s) => {
          const d = s.diagnostics;
          const v = cohortCall(s.ci_low, s.ci_high, expected);
          return (
            <li key={s.label} className="diag__cohort" data-testid={`h5ad-cohort-diag-${s.label}`}>
              <div className="diag__row">
                <span className="diag__label mono">{s.label}</span>
                {d ? <SpecificityBadge spec={d.specificity} /> : <span className="small">No checks</span>}
                <span className="diag__cellcol"><span className="diag__k">Cells</span>{flagCell(d?.balance.cells ?? null, "Not known")}</span>
                <span className="diag__cellcol"><span className="diag__k">Depth</span>{flagCell(d?.balance.depth ?? null, "Not available")}</span>
              </div>
              {d && <SpecificityWarning spec={d.specificity} verdict={v} who={` for ${s.label}`} />}
              {d && (
                <details className="diag__more">
                  <summary>Details for {s.label}</summary>
                  <div className="diag__grid">
                    <SpecSection diag={d} estimate={s.estimate} expected={expected} />
                    <div className="diag__block">
                      <h4>Cells and depth per donor</h4>
                      <BalanceRow item={d.balance.cells} kind="cells" paired={false} />
                      <BalanceRow item={d.balance.depth} kind="depth" paired={false} />
                    </div>
                  </div>
                </details>
              )}
            </li>
          );
        })}
      </ul>
    </section>
  );
}
