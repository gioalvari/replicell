import { fmt, fmtDate } from "../format";
import type { Run } from "../types";
import { ResultView, VerdictBadge } from "./ResultView";

interface Props {
  projectLabel: string;
  runs: Run[];
  loading: boolean;
  error: string | null;
  selectedId: string | null;
  onSelect: (id: string) => void;
  onReload: () => void;
}

export function History({ projectLabel, runs, loading, error, selectedId, onSelect, onReload }: Props) {
  const selected = runs.find((r) => r.id === selectedId) ?? null;
  return (
    <section className="panel" aria-labelledby="h-history" data-testid="history">
      <div className="panel__head">
        <h2 id="h-history">Run history</h2>
        <button type="button" className="btn btn--quiet no-print" onClick={onReload} data-testid="history-reload" disabled={loading}>
          Refresh
        </button>
      </div>
      <p className="lede no-print">Aggregate results of the latest 50 runs in the <strong data-testid="history-project">{projectLabel}</strong> history on this machine. Input files are not stored.</p>
      {error && <p className="notice notice--error" role="alert" data-testid="history-error">{error}</p>}
      {loading && runs.length === 0 && <p className="state" role="status">Loading run history…</p>}
      {!loading && !error && runs.length === 0 && (
        <p className="empty" data-testid="history-empty">No runs yet. Completed analyses appear here.</p>
      )}
      {runs.length > 0 && (
        <div className="history">
          <ul className="history__list no-print" aria-label="Previous runs" data-testid="history-list">
            {runs.map((r) => (
              <li key={r.id}>
                <button
                  type="button"
                  className="history__item"
                  aria-current={r.id === selectedId ? "true" : undefined}
                  onClick={() => onSelect(r.id)}
                  data-testid="history-item"
                  data-run-id={r.id}
                >
                  <span className="history__title">{r.title}</span>
                  <span className="history__meta">{r.cell_type} · {fmtDate(r.created_utc)}</span>
                  <span className="history__row">
                    <VerdictBadge verdict={r.verdict} />
                    <span className="history__est">{fmt(r.estimate)} [{fmt(r.ci_low)}, {fmt(r.ci_high)}]</span>
                  </span>
                </button>
              </li>
            ))}
          </ul>
          <div className="history__detail">
            {selected ? (
              <ResultView run={selected} headingLevel={3} projectLabel={projectLabel} />
            ) : (
              <p className="empty no-print">Select a run to see its result.</p>
            )}
          </div>
        </div>
      )}
    </section>
  );
}
