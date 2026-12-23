import { useCallback, useEffect, useId, useRef, useState, type ChangeEvent } from "react";
import { ApiError, MAX_BODY_BYTES, getDemoFile, postAudit, postRun } from "../api";
import { downloadText } from "../format";
import { TEMPLATES, type FileKey } from "../templates";
import type { Audit, Expected, Inputs, Run, Status } from "../types";
import { AuditView } from "./AuditView";
import { PlannedChecks } from "./Robustness";
import { ResultView } from "./ResultView";

interface Loaded { name: string; text: string; demo: boolean }
type Files = Record<FileKey, Loaded | null>;
type Phase<T> = { state: "idle" } | { state: "loading" } | { state: "done"; value: T } | { state: "error"; message: string };

const FILE_INFO: Record<FileKey, { label: string; help: string }> = {
  counts: { label: "Counts", help: "First column gene, then one column per donor. Raw non-negative integer counts for all measured genes." },
  donors: { label: "Donors", help: "Columns donor and group (case or control), then up to 5 numeric adjustment columns. One row per donor." },
  signature: { label: "Signature", help: "Columns gene and direction (up or down). Gene IDs must match the counts exactly." },
};
const KEYS: FileKey[] = ["counts", "donors", "signature"];
// Printable text, no control characters (contract: public report labels).
const PRINTABLE = /^[^\p{Cc}\p{Cf}]+$/u;

function message(e: unknown): string {
  if (e instanceof ApiError) return e.message;
  return "The local workbench could not be reached. Check that it is still running.";
}

/** What the parent needs to guard a project switch. */
export interface AnalysisActivity {
  dirty: boolean;
  fitting: boolean;
}

interface Props {
  status: Status | null;
  /** Active child project; null = default history. Fixed for this mount. */
  project: string | null;
  projectLabel: string;
  onRunComplete: (run: Run, project: string | null) => void;
  onActivity: (a: AnalysisActivity) => void;
}

export function Analysis({ status, project, projectLabel, onRunComplete, onActivity }: Props) {
  const ids = { title: useId(), cell: useId(), expected: useId(), confirm: useId() };
  const [title, setTitle] = useState("");
  const [cellType, setCellType] = useState("");
  const [expected, setExpected] = useState<Expected>("positive");
  const [files, setFiles] = useState<Files>({ counts: null, donors: null, signature: null });
  const [fileError, setFileError] = useState<string | null>(null);
  const [demo, setDemo] = useState<Phase<null>>({ state: "idle" });
  const [audit, setAudit] = useState<Phase<Audit>>({ state: "idle" });
  const [confirmed, setConfirmed] = useState(false);
  const [run, setRun] = useState<Phase<Run>>({ state: "idle" });

  // Any edit bumps the version; responses for an older version are dropped.
  const version = useRef(0);
  const inflight = useRef<AbortController | null>(null);
  const resultRef = useRef<HTMLDivElement>(null);

  const invalidate = useCallback(() => {
    version.current += 1;
    inflight.current?.abort();
    inflight.current = null;
    setAudit({ state: "idle" });
    setConfirmed(false);
    setRun({ state: "idle" });
  }, []);

  // On unmount (e.g. project switch): cancel and invalidate any request.
  useEffect(() => () => {
    version.current += 1;
    inflight.current?.abort();
  }, []);

  // Move focus to a new result once it is in the DOM.
  const resultId = run.state === "done" ? run.value.id : null;
  useEffect(() => {
    if (resultId) resultRef.current?.focus();
  }, [resultId]);

  const titleErr = title.trim().length === 0 ? "Enter a title." : title.length > 100 ? "Use at most 100 characters." : !PRINTABLE.test(title) ? "Use printable characters only." : null;
  const cellErr = cellType.trim().length === 0 ? "Enter a cell type." : cellType.length > 80 ? "Use at most 80 characters." : !PRINTABLE.test(cellType) ? "Use printable characters only." : null;
  const allFiles = KEYS.every((k) => files[k] !== null);
  const canAudit = allFiles && !titleErr && !cellErr && audit.state !== "loading";
  const busy = audit.state === "loading" || run.state === "loading" || demo.state === "loading";
  const dirty = title !== "" || cellType !== "" || KEYS.some((k) => files[k] !== null) || audit.state !== "idle";
  const fitting = run.state === "loading";
  useEffect(() => { onActivity({ dirty, fitting }); }, [dirty, fitting, onActivity]);

  async function onFile(key: FileKey, e: ChangeEvent<HTMLInputElement>) {
    const f = e.target.files?.[0];
    e.target.value = "";
    if (!f) return;
    invalidate();
    setFileError(null);
    if (f.size > MAX_BODY_BYTES) { setFileError(`${FILE_INFO[key].label}: the file is larger than 32 MiB.`); return; }
    try {
      const text = await f.text();
      setFiles((prev) => ({ ...prev, [key]: { name: f.name.slice(0, 120), text, demo: false } }));
    } catch {
      setFileError(`${FILE_INFO[key].label}: the file could not be read as text.`);
    }
  }

  function clearFile(key: FileKey) {
    invalidate();
    setFiles((prev) => ({ ...prev, [key]: null }));
  }

  async function loadDemo() {
    invalidate();
    setFileError(null);
    setDemo({ state: "loading" });
    try {
      const [counts, donors, signature] = await Promise.all(KEYS.map((k) => getDemoFile(k)));
      setFiles({
        counts: { name: "counts.tsv", text: counts ?? "", demo: true },
        donors: { name: "donors.tsv", text: donors ?? "", demo: true },
        signature: { name: "signature.tsv", text: signature ?? "", demo: true },
      });
      if (!title.trim()) setTitle("Synthetic demonstration");
      if (!cellType.trim()) setCellType("Synthetic cell type");
      setDemo({ state: "done", value: null });
    } catch (e) {
      setDemo({ state: "error", message: message(e) });
    }
  }

  function inputs(): Inputs {
    return {
      counts: files.counts?.text ?? "",
      donors: files.donors?.text ?? "",
      signature: files.signature?.text ?? "",
      title: title.trim(),
      cell_type: cellType.trim(),
      expected,
    };
  }

  async function doAudit() {
    if (!canAudit) return;
    invalidate();
    const v = version.current;
    const ctl = new AbortController();
    inflight.current = ctl;
    setAudit({ state: "loading" });
    try {
      const a = await postAudit(inputs(), project, ctl.signal);
      if (v === version.current) setAudit({ state: "done", value: a });
    } catch (e) {
      if (v === version.current && !ctl.signal.aborted) setAudit({ state: "error", message: message(e) });
    }
  }

  async function doRun() {
    if (audit.state !== "done" || !confirmed || status?.engine_ready !== true) return;
    const v = version.current;
    const ctl = new AbortController();
    inflight.current = ctl;
    setRun({ state: "loading" });
    try {
      const r = await postRun(inputs(), audit.value.protocol_sha256, project, ctl.signal);
      if (v !== version.current) return;
      setRun({ state: "done", value: r });
      onRunComplete(r, project);
    } catch (e) {
      if (v !== version.current || ctl.signal.aborted) return;
      if (e instanceof ApiError && e.status === 409) setAudit({ state: "idle" });
      setConfirmed(false);
      setRun({ state: "error", message: message(e) });
    }
  }

  const step2Enabled = audit.state === "done";

  return (
    <section className="panel" aria-labelledby="h-new" data-testid="analysis">
      <h2 id="h-new">New analysis</h2>
      <p className="lede">Test one externally defined up/down gene signature in donor pseudobulks from two independent groups, for one cell type. Research use only.</p>
      <p className="context-line" data-testid="analysis-project">Results are saved to the <strong>{projectLabel}</strong> history.</p>

      <ol className="steps">
        {/* Step 1 */}
        <li className="step" aria-labelledby="h-step1">
          <h3 id="h-step1"><span className="step__n" aria-hidden="true">1</span>Inputs</h3>

          <div className="demo no-print">
            <button type="button" className="btn" onClick={loadDemo} disabled={busy} data-testid="demo-load">
              {demo.state === "loading" ? "Loading demo…" : "Load synthetic demo"}
            </button>
            <span className="small">Three synthetic files for trying the workflow. They are not study data.</span>
          </div>
          {demo.state === "error" && <p className="notice notice--error" role="alert" data-testid="demo-error">{demo.message}</p>}

          <div className="fields">
            <div className="field">
              <label htmlFor={ids.title}>Title</label>
              <input id={ids.title} type="text" maxLength={100} value={title} autoComplete="off"
                onChange={(e) => { invalidate(); setTitle(e.target.value); }}
                aria-invalid={title !== "" && titleErr ? true : undefined} aria-describedby={`${ids.title}-h`} data-testid="input-title" />
              <span id={`${ids.title}-h`} className="hint">{title !== "" && titleErr ? titleErr : "Shown on the report. 1–100 characters."}</span>
            </div>
            <div className="field">
              <label htmlFor={ids.cell}>Cell type</label>
              <input id={ids.cell} type="text" maxLength={80} value={cellType} autoComplete="off"
                onChange={(e) => { invalidate(); setCellType(e.target.value); }}
                aria-invalid={cellType !== "" && cellErr ? true : undefined} aria-describedby={`${ids.cell}-h`} data-testid="input-cell-type" />
              <span id={`${ids.cell}-h`} className="hint">{cellType !== "" && cellErr ? cellErr : "Shown on the report. 1–80 characters."}</span>
            </div>
            <fieldset className="field field--radio">
              <legend>Expected sign of case − control</legend>
              <div className="seg" data-testid="input-expected">
                {(["positive", "negative"] as const).map((v) => (
                  <label key={v} className="seg__opt">
                    <input type="radio" name={ids.expected} value={v} checked={expected === v}
                      onChange={() => { invalidate(); setExpected(v); }} data-testid={`expected-${v}`} />
                    <span>{v === "positive" ? "Positive (higher in case)" : "Negative (lower in case)"}</span>
                  </label>
                ))}
              </div>
            </fieldset>
          </div>

          <ul className="files">
            {KEYS.map((k) => {
              const f = files[k];
              const id = `file-${k}`;
              return (
                <li key={k} className={`file ${f ? "file--set" : ""}`} data-testid={`file-${k}`}>
                  <div className="file__head">
                    <span className="file__label">{FILE_INFO[k].label}</span>
                    {f?.demo && <span className="tag">Synthetic demo</span>}
                  </div>
                  <p className="hint">{FILE_INFO[k].help}</p>
                  {f ? (
                    <p className="file__name" data-testid={`file-${k}-name`}>{f.name}</p>
                  ) : (
                    <p className="file__name file__name--empty">No file chosen</p>
                  )}
                  <div className="file__actions no-print">
                    <label className="btn btn--quiet file__pick">
                      {f ? "Replace" : "Choose CSV or TSV"}
                      <input id={id} className="sr-only" type="file" accept=".csv,.tsv,.txt,text/csv,text/tab-separated-values,text/plain"
                        onChange={(e) => void onFile(k, e)} disabled={busy} data-testid={`upload-${k}`} />
                    </label>
                    {f && <button type="button" className="btn btn--quiet" onClick={() => clearFile(k)} data-testid={`clear-${k}`}>Remove</button>}
                    <button type="button" className="link" onClick={() => downloadText(TEMPLATES[k].file, TEMPLATES[k].text, "text/tab-separated-values")} data-testid={`template-${k}`}>
                      Template
                    </button>
                  </div>
                </li>
              );
            })}
          </ul>
          {fileError && <p className="notice notice--error" role="alert" data-testid="file-error">{fileError}</p>}

          <details className="help">
            <summary>Format rules</summary>
            <ul>
              <li>UTF-8 CSV or TSV with a header row. A byte-order mark is fine.</li>
              <li>Counts must cover the measured background, not only signature genes. Each donor needs a positive library size.</li>
              <li>Donor names must match the counts columns exactly. At least 4 case and 4 control donors; at most 200 donors and 60,000 genes.</li>
              <li>No blank cells, categorical covariates or imputation. Every extra donor column is used as an adjustment term.</li>
              <li>Paired or repeated samples from the same person are not supported.</li>
              <li data-testid="h5ad-note">H5AD (AnnData) files are not accepted in this form. Use the <a href="#h5ad">H5AD studies</a> section, the Python SDK or the <code>replicell</code> command line.</li>
            </ul>
          </details>

          <div className="step__foot">
            <button type="button" className="btn btn--primary" onClick={doAudit} disabled={!canAudit || busy} data-testid="audit-run">
              {audit.state === "loading" ? "Checking…" : "Run preflight audit"}
            </button>
            {!allFiles && <span className="small">Add all three files to continue.</span>}
          </div>
        </li>

        {/* Step 2 */}
        <li className={`step ${step2Enabled || audit.state !== "idle" ? "" : "step--off"}`} aria-labelledby="h-step2">
          <h3 id="h-step2"><span className="step__n" aria-hidden="true">2</span>Preflight audit</h3>
          <div aria-live="polite">
            {audit.state === "idle" && <p className="empty" data-testid="audit-empty">The audit checks the files and shows coverage before anything is fitted. It computes no group comparison.</p>}
            {audit.state === "loading" && <p className="state" role="status" data-testid="audit-loading">Checking files…</p>}
            {audit.state === "error" && <p className="notice notice--error" role="alert" data-testid="audit-error">{audit.message}</p>}
            {audit.state === "done" && <AuditView audit={audit.value} />}
          </div>
        </li>

        {/* Step 3 */}
        <li className={`step ${step2Enabled ? "" : "step--off"}`} aria-labelledby="h-step3">
          <h3 id="h-step3"><span className="step__n" aria-hidden="true">3</span>Confirm and run</h3>
          {status?.engine_ready === false && (
            <p className="notice notice--error" data-testid="engine-unavailable">The analysis engine is not available, so runs are disabled. The audit still works.</p>
          )}
          {audit.state === "done" && (
            <PlannedChecks covariates={audit.value.covariates} nDonors={audit.value.n_case + audit.value.n_control} nGenes={audit.value.n_genes} />
          )}
          <label className="confirm" htmlFor={ids.confirm}>
            <input id={ids.confirm} type="checkbox" checked={confirmed} disabled={!step2Enabled || run.state === "loading"}
              onChange={(e) => setConfirmed(e.target.checked)} data-testid="confirm" />
            <span>
              I confirm that the donors are independent (no paired or repeated subjects), that the signature was defined outside these data, and that I have reviewed the gene coverage above. The protocol will be locked to these exact inputs and settings.
            </span>
          </label>
          <div className="step__foot">
            <button type="button" className="btn btn--primary" onClick={doRun}
              disabled={!step2Enabled || !confirmed || run.state === "loading" || status?.engine_ready !== true} data-testid="run">
              {run.state === "loading" ? "Fitting…" : "Lock protocol and run"}
            </button>
            {step2Enabled && <span className="small">Changing any input clears the audit and the lock.</span>}
          </div>
          <div aria-live="polite">
            {run.state === "loading" && <p className="state" role="status" data-testid="run-loading">Fitting the model. This can take a little while.</p>}
            {run.state === "error" && <p className="notice notice--error" role="alert" data-testid="run-error">{run.message}</p>}
          </div>
        </li>
      </ol>

      {run.state === "done" && (
        <div ref={resultRef} tabIndex={-1} className="result-wrap" data-testid="run-result">
          <ResultView run={run.value} projectLabel={projectLabel} />
        </div>
      )}
    </section>
  );
}
