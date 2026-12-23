import { fmt } from "../format";
import type { Audit } from "../types";

const SHOW_MISSING = 40;

export function AuditView({ audit }: { audit: Audit }) {
  const mapped = audit.n_up + audit.n_down;
  const missing = audit.missing_genes;
  return (
    <div className="audit" data-testid="audit">
      <dl className="stats">
        <div><dt>Donors</dt><dd data-testid="audit-donors">{audit.n_case} case · {audit.n_control} control</dd></div>
        <div><dt>Measured genes</dt><dd data-testid="audit-genes">{audit.n_genes.toLocaleString("en-US")}</dd></div>
        <div><dt>Signature mapped</dt><dd data-testid="audit-mapped">{mapped} of {audit.signature_total}<span className="stats__sub">{audit.n_up} up · {audit.n_down} down</span></dd></div>
        <div><dt>Residual df</dt><dd data-testid="audit-df">{fmt(audit.df, 0)}</dd></div>
      </dl>

      <p className="audit__cov" data-testid="audit-covariates">
        <strong>Adjustment terms:</strong>{" "}
        {audit.covariates.length ? audit.covariates.join(", ") : "none (group only)"}
      </p>

      {missing.length > 0 ? (
        <div className="notice notice--warn" data-testid="audit-partial">
          <p><strong>Partial signature.</strong> {missing.length} of {audit.signature_total} genes are not in the counts and will not be scored. Matching is exact and case-sensitive; nothing is imputed.</p>
          <details>
            <summary>Show unmapped genes</summary>
            <ul className="genes" data-testid="audit-missing">
              {missing.slice(0, SHOW_MISSING).map((g) => <li key={g}>{g}</li>)}
            </ul>
            {missing.length > SHOW_MISSING && <p className="small">and {missing.length - SHOW_MISSING} more.</p>}
          </details>
        </div>
      ) : (
        <p className="ok" data-testid="audit-complete">All signature genes were found in the counts.</p>
      )}

      {audit.warnings.length > 0 && (
        <ul className="warnings" data-testid="audit-warnings">
          {audit.warnings.map((w, i) => <li key={i}>{w}</li>)}
        </ul>
      )}

      <p className="small mono-wrap">Protocol lock <span className="mono" data-testid="audit-protocol">{audit.protocol_sha256}</span></p>
    </div>
  );
}
