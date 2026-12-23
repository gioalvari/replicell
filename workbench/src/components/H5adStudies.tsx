import { useCallback, useEffect, useId, useRef, useState, type ChangeEvent } from "react";
import { ApiError } from "../api";
import {
  auditH5ad, listH5ad, runH5ad, MAX_SIGNATURE_BYTES, MAX_SIGNATURE_LINES, MAX_STUDIES,
  type Catalog, type Comparability, type H5adAudit, type H5adRequest, type H5adRun, type Independence, type Mode,
} from "../h5ad";
import type { Expected, Status } from "../types";
import type { AnalysisActivity } from "./Analysis";
import { CohortCard, cohortErrors, emptyCohort, VAR_INDEX, type Cohort } from "./H5adCohort";
import { H5adAuditView, H5adResultView } from "./H5adResult";

type Phase<T> = { state: "idle" } | { state: "loading" } | { state: "done"; value: T } | { state: "error"; message: string };

const MODES: { id: Mode; label: string; help: string }[] = [
  { id: "single", label: "One study", help: "Case versus control donors in one file." },
  { id: "multi", label: "Several cohorts", help: "The same contrast in 2–30 files, combined when there are at least three." },
  { id: "paired", label: "Paired", help: "Two conditions within the same people, in one file (6–100 complete pairs)." },
];
const PRINTABLE = /^[^\p{Cc}\p{Cf}]+$/u;

function message(e: unknown): string {
  if (e instanceof ApiError) return e.message;
  return "The local workbench could not be reached. Check that it is still running.";
}

function textErr(v: string, what: string, max: number): string | null {
  if (v.trim().length === 0) return `Enter ${what}.`;
  if (v.length > max) return `Use at most ${max} characters.`;
  if (!PRINTABLE.test(v)) return "Use printable characters only.";
  return null;
}

interface Props {
  status: Status | null;
  project: string | null;
  projectLabel: string;
  onActivity: (a: AnalysisActivity) => void;
}

export function H5adStudies({ status, project, projectLabel, onActivity }: Props) {
  const ids = { title: useId(), contrast: useId(), cell: useId(), expected: useId(), mode: useId(), ind: useId(), cmp: useId(), confirm: useId(), sig: useId() };
  const [catalog, setCatalog] = useState<Phase<Catalog>>({ state: "loading" });
  const [mode, setMode] = useState<Mode>("single");
  const [title, setTitle] = useState("");
  const [contrast, setContrast] = useState("");
  const [cellType, setCellType] = useState("");
  const [expected, setExpected] = useState<Expected>("positive");
  const [signature, setSignature] = useState<{ name: string; text: string; rows: number } | null>(null);
  const [sigError, setSigError] = useState<string | null>(null);
  const [independence, setIndependence] = useState<Independence>("unknown");
  const [comparability, setComparability] = useState<Comparability>("unknown");
  const nextUid = useRef(2);
  const [cohorts, setCohorts] = useState<Cohort[]>([emptyCohort(1)]);
  const [showErrors, setShowErrors] = useState(false);
  const [audit, setAudit] = useState<Phase<H5adAudit>>({ state: "idle" });
  const [confirmed, setConfirmed] = useState(false);
  const [run, setRun] = useState<Phase<H5adRun>>({ state: "idle" });
  const [runTitle, setRunTitle] = useState({ title: "", expected: "positive" as Expected });

  const version = useRef(0);
  const inflight = useRef<AbortController | null>(null);
  const resultRef = useRef<HTMLDivElement>(null);
  const errorsRef = useRef<HTMLDivElement>(null);

  const invalidate = useCallback(() => {
    version.current += 1;
    inflight.current?.abort();
    inflight.current = null;
    setAudit({ state: "idle" });
    setConfirmed(false);
    setRun({ state: "idle" });
  }, []);

  const loadCatalog = useCallback(async (signal?: AbortSignal) => {
    setCatalog({ state: "loading" });
    try {
      const c = await listH5ad(project, signal);
      if (!signal?.aborted) setCatalog({ state: "done", value: c });
    } catch (e) {
      if (!signal?.aborted) setCatalog({ state: "error", message: message(e) });
    }
  }, [project]);

  useEffect(() => {
    const ctl = new AbortController();
    void loadCatalog(ctl.signal);
    return () => ctl.abort();
  }, [loadCatalog]);

  useEffect(() => () => { version.current += 1; inflight.current?.abort(); }, []);

  const resultShown = run.state === "done";
  useEffect(() => { if (resultShown) resultRef.current?.focus(); }, [resultShown]);

  // Derived validation.
  const titleErr = textErr(title, "a title", 100);
  const contrastErr = textErr(contrast, "the contrast", 100);
  const cellErr = textErr(cellType, "the cell type", 80);
  const labels = cohorts.map((c) => c.label);
  const fileIds = cohorts.map((c) => c.fileId);
  const perCohort = cohorts.map((c) => cohortErrors(c, mode, labels, fileIds));
  const countErr = mode === "multi" && (cohorts.length < 2 || cohorts.length > MAX_STUDIES) ? `Add between 2 and ${MAX_STUDIES} cohorts.` : null;
  const formErrors = [
    titleErr && `Title: ${titleErr}`,
    contrastErr && `Contrast: ${contrastErr}`,
    cellErr && `Cell type: ${cellErr}`,
    !signature && "Signature: choose a CSV or TSV file.",
    countErr,
    ...perCohort.flatMap((e, i) => Object.values(e).map((m) => `${mode === "multi" ? `Cohort ${i + 1}` : "Study file"}: ${m}`)),
  ].filter((x): x is string => typeof x === "string");
  const declared = independence === "reviewed" && comparability === "reviewed";

  const busy = audit.state === "loading" || run.state === "loading";
  const catOk = catalog.state === "done" && catalog.value.enabled && catalog.value.available;
  const files = catalog.state === "done" ? catalog.value.files : [];
  const dirty = title !== "" || contrast !== "" || cellType !== "" || signature !== null || cohorts.some((c) => c.fileId || c.label) ||
    independence !== "unknown" || comparability !== "unknown" || audit.state !== "idle" || run.state !== "idle";
  const fitting = busy;
  useEffect(() => { onActivity({ dirty, fitting }); }, [dirty, fitting, onActivity]);

  function edit<T>(setter: (v: T) => void) {
    return (v: T) => { invalidate(); setter(v); };
  }

  function changeMode(m: Mode) {
    if (m === mode) return;
    invalidate();
    setMode(m);
    setCohorts((prev) => {
      const first = prev[0] ?? emptyCohort(nextUid.current++);
      if (m === "multi") return prev.length >= 2 ? prev : [first, emptyCohort(nextUid.current++)];
      return [m === "paired" ? { ...first, covariates: [] } : first];
    });
  }

  function updateCohort(next: Cohort) {
    invalidate();
    setCohorts((prev) => prev.map((c) => (c.uid === next.uid ? next : c)));
  }

  function addCohort() {
    if (cohorts.length >= MAX_STUDIES) return;
    invalidate();
    setCohorts((prev) => [...prev, emptyCohort(nextUid.current++)]);
  }

  function removeCohort(uid: number) {
    invalidate();
    setCohorts((prev) => prev.filter((c) => c.uid !== uid));
  }

  async function onSignature(e: ChangeEvent<HTMLInputElement>) {
    const f = e.target.files?.[0];
    e.target.value = "";
    if (!f) return;
    invalidate();
    setSigError(null);
    if (f.size > MAX_SIGNATURE_BYTES) { setSigError("The signature file is larger than 2 MiB."); return; }
    try {
      const text = await f.text();
      const rows = text.split(/\r?\n/).filter((l) => l.trim() !== "").length;
      if (rows < 2) { setSigError("The signature needs a header row and at least one gene."); return; }
      if (rows > MAX_SIGNATURE_LINES + 1) { setSigError(`The signature has more than ${MAX_SIGNATURE_LINES.toLocaleString("en-GB")} genes.`); return; }
      if (/\u0000/.test(text)) { setSigError("The file does not look like plain text."); return; }
      setSignature({ name: f.name.slice(0, 120), text, rows: rows - 1 });
    } catch {
      setSigError("The signature file could not be read as text.");
    }
  }

  function request(): H5adRequest {
    return {
      title: title.trim(),
      contrast: contrast.trim(),
      expected,
      cell_type: cellType.trim(),
      design: mode === "paired" ? "paired" : "independent",
      signature: signature?.text ?? "",
      independence,
      comparability,
      studies: cohorts.map((c) => ({
        id: c.fileId,
        label: c.label,
        layer: c.layer,
        gene_key: c.geneKey === VAR_INDEX ? null : c.geneKey,
        donor: c.donor,
        group: c.group,
        case: c.caseValue,
        control: c.controlValue,
        cell_type_key: c.cellKey,
        covariates: mode === "paired" ? [] : [...c.covariates],
      })),
    };
  }

  async function doAudit() {
    if (busy) return;
    if (formErrors.length > 0) {
      setShowErrors(true);
      requestAnimationFrame(() => errorsRef.current?.focus());
      return;
    }
    invalidate();
    const v = version.current;
    const ctl = new AbortController();
    inflight.current = ctl;
    setAudit({ state: "loading" });
    try {
      const a = await auditH5ad(request(), project, ctl.signal);
      if (v === version.current) setAudit({ state: "done", value: a });
    } catch (e) {
      if (v === version.current && !ctl.signal.aborted) setAudit({ state: "error", message: message(e) });
    }
  }

  const blockers = audit.state === "done" ? audit.value.blockers : [];
  const canRun = audit.state === "done" && blockers.length === 0 && declared && confirmed && status?.engine_ready === true && run.state !== "loading";

  async function doRun() {
    if (!canRun || audit.state !== "done") return;
    const v = version.current;
    const ctl = new AbortController();
    inflight.current = ctl;
    setRun({ state: "loading" });
    try {
      const r = await runH5ad(request(), audit.value.protocol_sha256, project, ctl.signal);
      if (v !== version.current) return;
      setRunTitle({ title: title.trim(), expected });
      setRun({ state: "done", value: r });
    } catch (e) {
      if (v !== version.current || ctl.signal.aborted) return;
      if (e instanceof ApiError && e.status === 409) setAudit({ state: "idle" });
      setConfirmed(false);
      setRun({ state: "error", message: message(e) });
    }
  }

  const step2 = audit.state === "done";
  const paired = mode === "paired";

  return (
    <section className="panel" aria-labelledby="h-h5ad" data-testid="h5ad">
      <h2 id="h-h5ad">H5AD studies</h2>
      <p className="lede">
        Test one externally defined up/down gene signature in trusted local AnnData (.h5ad) files: one study, several independent cohorts, or one paired study. Research use only.
      </p>
      <p className="context-line" data-testid="h5ad-project">
        Project <strong>{projectLabel}</strong>. Results here are <em>not</em> saved to run history; download them before switching.
      </p>

      {/* Source folder status */}
      <div className="source" aria-live="polite" data-testid="h5ad-source">
        {catalog.state === "loading" && <p className="state" role="status" data-testid="h5ad-catalog-loading">Looking for H5AD files…</p>}
        {catalog.state === "error" && (
          <p className="notice notice--error" role="alert" data-testid="h5ad-catalog-error">
            {catalog.message}{" "}
            <button type="button" className="link" onClick={() => void loadCatalog()} data-testid="h5ad-catalog-retry">Try again</button>
          </p>
        )}
        {catalog.state === "done" && !catalog.value.enabled && (
          <div className="notice" data-testid="h5ad-disabled">
            <p><strong>No H5AD folder was chosen when the workbench started.</strong></p>
            <p className="small">Restart it with <code>--h5ad-dir</code> pointing to a local folder of trusted .h5ad files. The folder is read only, and files are listed by name only.</p>
          </div>
        )}
        {catalog.state === "done" && catalog.value.enabled && !catalog.value.available && (
          <div className="notice notice--warn" data-testid="h5ad-unavailable">
            <p><strong>H5AD support is not installed.</strong></p>
            <p className="small">Install the optional AnnData extra for Replicell, then restart the workbench.</p>
          </div>
        )}
        {catOk && (
          <p className="meta" data-testid="h5ad-catalog">
            {files.length === 0
              ? "The local H5AD folder is empty. Add .h5ad files to it and refresh the list."
              : `${files.length} file${files.length === 1 ? "" : "s"} in the local folder, read only.`}{" "}
            <button type="button" className="link" onClick={() => { invalidate(); void loadCatalog(); }} disabled={busy} data-testid="h5ad-catalog-refresh">Refresh list</button>
          </p>
        )}
      </div>

      <ol className="steps">
        <li className={`step ${catOk ? "" : "step--off"}`} aria-labelledby="h-h5-1">
          <h3 id="h-h5-1"><span className="step__n" aria-hidden="true">1</span>Design and inputs</h3>

          <fieldset className="field field--radio" disabled={busy}>
            <legend>Design</legend>
            <div className="seg" data-testid="h5ad-mode">
              {MODES.map((m) => (
                <label key={m.id} className="seg__opt">
                  <input type="radio" name={ids.mode} value={m.id} checked={mode === m.id} onChange={() => changeMode(m.id)} data-testid={`h5ad-mode-${m.id}`} />
                  <span>{m.label}</span>
                </label>
              ))}
            </div>
            <span className="hint">{MODES.find((m) => m.id === mode)?.help}</span>
          </fieldset>

          <div className="fields">
            <div className="field">
              <label htmlFor={ids.title}>Title</label>
              <input id={ids.title} type="text" maxLength={100} value={title} autoComplete="off" disabled={busy}
                onChange={(e) => edit(setTitle)(e.target.value)} aria-invalid={(showErrors || title) && titleErr ? true : undefined}
                aria-describedby={`${ids.title}-h`} data-testid="h5ad-title" />
              <span id={`${ids.title}-h`} className="hint">{(showErrors || title) && titleErr ? titleErr : "Shown on the report. 1–100 characters."}</span>
            </div>
            <div className="field">
              <label htmlFor={ids.contrast}>Contrast</label>
              <input id={ids.contrast} type="text" maxLength={100} value={contrast} autoComplete="off" disabled={busy}
                placeholder={paired ? "e.g. post minus pre" : "e.g. disease minus healthy"}
                onChange={(e) => edit(setContrast)(e.target.value)} aria-invalid={(showErrors || contrast) && contrastErr ? true : undefined}
                aria-describedby={`${ids.contrast}-h`} data-testid="h5ad-contrast" />
              <span id={`${ids.contrast}-h`} className="hint">{(showErrors || contrast) && contrastErr ? contrastErr : "Plain description of what is compared."}</span>
            </div>
            <div className="field">
              <label htmlFor={ids.cell}>Cell type</label>
              <input id={ids.cell} type="text" maxLength={80} value={cellType} autoComplete="off" spellCheck={false} disabled={busy}
                onChange={(e) => edit(setCellType)(e.target.value)} aria-invalid={(showErrors || cellType) && cellErr ? true : undefined}
                aria-describedby={`${ids.cell}-h`} data-testid="h5ad-cell-type" />
              <span id={`${ids.cell}-h`} className="hint">{(showErrors || cellType) && cellErr ? cellErr : "Exact value of the cell-type key in every file. Case-sensitive."}</span>
            </div>
            <fieldset className="field field--plain" disabled={busy}>
              <legend>{paired ? "Expected sign of condition − reference" : "Expected sign of case − control"}</legend>
              <div className="seg" data-testid="h5ad-expected">
                {(["positive", "negative"] as const).map((v) => (
                  <label key={v} className="seg__opt">
                    <input type="radio" name={ids.expected} value={v} checked={expected === v} onChange={() => edit(setExpected)(v)} data-testid={`h5ad-expected-${v}`} />
                    <span>{v === "positive" ? "Positive (higher)" : "Negative (lower)"}</span>
                  </label>
                ))}
              </div>
            </fieldset>
          </div>

          {/* Signature */}
          <div className={`file ${signature ? "file--set" : ""} sigfile`} data-testid="h5ad-signature">
            <div className="file__head"><span className="file__label">Shared signature</span></div>
            <p className="hint" id={`${ids.sig}-h`}>CSV or TSV with columns gene and direction (up or down), defined outside these data. Up to 2 MiB and {MAX_SIGNATURE_LINES.toLocaleString("en-GB")} genes. Used for every file.</p>
            {signature
              ? <p className="file__name" data-testid="h5ad-signature-name">{signature.name} · {signature.rows.toLocaleString("en-GB")} genes</p>
              : <p className={`file__name file__name--empty${showErrors ? " is-missing" : ""}`}>No file chosen</p>}
            <div className="file__actions no-print">
              <label className="btn btn--quiet file__pick">
                {signature ? "Replace" : "Choose CSV or TSV"}
                <input className="sr-only" type="file" accept=".csv,.tsv,.txt,text/csv,text/tab-separated-values,text/plain" disabled={busy}
                  aria-describedby={`${ids.sig}-h`} onChange={(e) => void onSignature(e)} data-testid="h5ad-signature-upload" />
              </label>
              {signature && <button type="button" className="btn btn--quiet" disabled={busy} onClick={() => { invalidate(); setSignature(null); }} data-testid="h5ad-signature-clear">Remove</button>}
            </div>
            {sigError && <p className="notice notice--error" role="alert" data-testid="h5ad-signature-error">{sigError}</p>}
          </div>

          {/* Cohorts */}
          {mode === "multi" ? <h4 className="subhead">Cohorts ({cohorts.length})</h4> : <div className="subhead subhead--rule" aria-hidden="true" />}
          {catOk ? (
            <>
              <ul className="cohorts" data-testid="h5ad-cohorts">
                {cohorts.map((c, i) => (
                  <CohortCard key={c.uid} index={i} cohort={c} mode={mode} files={files} project={project} errors={perCohort[i] ?? {}}
                    showErrors={showErrors} disabled={busy} removable={mode === "multi" && cohorts.length > 2}
                    onChange={updateCohort} onRemove={() => removeCohort(c.uid)} />
                ))}
              </ul>
              {mode === "multi" && (
                <div className="step__foot no-print">
                  <button type="button" className="btn" onClick={addCohort} disabled={busy || cohorts.length >= MAX_STUDIES} data-testid="h5ad-add-cohort">Add cohort</button>
                  <span className="small">{cohorts.length} of up to {MAX_STUDIES}. Each cohort must be a different file and different people.</span>
                </div>
              )}
            </>
          ) : <p className="empty">File selection becomes available once the local H5AD folder is ready.</p>}

          {/* Declarations */}
          <div className="declare" data-testid="h5ad-declarations">
            <h4 className="subhead">Your review</h4>
            <p className="small">Replicell cannot check these. Both start as “Not reviewed”, which blocks the run.</p>
            <fieldset className="field" disabled={busy}>
              <legend>Independence between people</legend>
              <div className="seg" data-testid="h5ad-independence">
                {([["unknown", "Not reviewed"], ["reviewed", "Reviewed: independent"], ["overlap", "Overlap found"]] as const).map(([v, l]) => (
                  <label key={v} className="seg__opt">
                    <input type="radio" name={ids.ind} value={v} checked={independence === v} onChange={() => edit(setIndependence)(v)} data-testid={`h5ad-independence-${v}`} />
                    <span>{l}</span>
                  </label>
                ))}
              </div>
              <span className="hint">{paired
                ? "Each person appears once as a pair, and none were used to discover the signature."
                : "No shared, nested or reused donors across files or groups, and none were used to discover the signature."}</span>
            </fieldset>
            <fieldset className="field" disabled={busy}>
              <legend>Comparability</legend>
              <div className="seg" data-testid="h5ad-comparability">
                {([["unknown", "Not reviewed"], ["reviewed", "Reviewed: comparable"]] as const).map(([v, l]) => (
                  <label key={v} className="seg__opt">
                    <input type="radio" name={ids.cmp} value={v} checked={comparability === v} onChange={() => edit(setComparability)(v)} data-testid={`h5ad-comparability-${v}`} />
                    <span>{l}</span>
                  </label>
                ))}
              </div>
              <span className="hint">Matched measurement, units and coding, and no known confounding of groups with batch.</span>
            </fieldset>
          </div>

          {showErrors && formErrors.length > 0 && (
            <div ref={errorsRef} tabIndex={-1} className="notice notice--error" role="alert" data-testid="h5ad-form-errors">
              <p><strong>Fix {formErrors.length === 1 ? "this" : `these ${formErrors.length}`} before the audit:</strong></p>
              <ul className="blockers">{formErrors.map((m, i) => <li key={i}>{m}</li>)}</ul>
            </div>
          )}

          <div className="step__foot">
            <button type="button" className="btn btn--primary" onClick={() => void doAudit()} disabled={busy || !catOk} data-testid="h5ad-audit-run">
              {audit.state === "loading" ? "Checking…" : "Run preflight audit"}
            </button>
            <span className="small">The audit reads the selected files and reports counts and coverage. It fits nothing.</span>
          </div>
        </li>

        <li className={`step ${audit.state !== "idle" ? "" : "step--off"}`} aria-labelledby="h-h5-2">
          <h3 id="h-h5-2"><span className="step__n" aria-hidden="true">2</span>Preflight audit</h3>
          <div aria-live="polite">
            {audit.state === "idle" && <p className="empty" data-testid="h5ad-audit-empty">Changing any input clears the audit and the lock.</p>}
            {audit.state === "loading" && <p className="state" role="status" data-testid="h5ad-audit-loading">Reading the selected files…</p>}
            {audit.state === "error" && <p className="notice notice--error" role="alert" data-testid="h5ad-audit-error">{audit.message}</p>}
            {audit.state === "done" && <H5adAuditView audit={audit.value} />}
          </div>
        </li>

        <li className={`step ${step2 ? "" : "step--off"}`} aria-labelledby="h-h5-3">
          <h3 id="h-h5-3"><span className="step__n" aria-hidden="true">3</span>Confirm and run</h3>
          {status?.engine_ready === false && <p className="notice notice--error" data-testid="h5ad-engine-unavailable">The analysis engine is not available, so runs are disabled. The audit still works.</p>}
          {step2 && !declared && (
            <p className="notice notice--warn" data-testid="h5ad-declaration-blocker">
              Both review answers must be “Reviewed” before the run. Now: independence <strong>{independence}</strong>, comparability <strong>{comparability}</strong>.
            </p>
          )}
          <label className="confirm" htmlFor={ids.confirm}>
            <input id={ids.confirm} type="checkbox" checked={confirmed} disabled={!step2 || blockers.length > 0 || run.state === "loading"}
              onChange={(e) => setConfirmed(e.target.checked)} data-testid="h5ad-confirm" />
            <span>
              {paired
                ? "I confirm that each pair comes from the same person, that the people are independent of each other and of the signature's discovery data, and that I reviewed the audit above."
                : "I confirm that the donors are independent people, within and across files, that the signature was defined outside these data, and that I reviewed the audit above."}{" "}
              The protocol will be locked to these exact selections.
            </span>
          </label>
          <div className="step__foot">
            <button type="button" className="btn btn--primary" onClick={() => void doRun()} disabled={!canRun} data-testid="h5ad-run">
              {run.state === "loading" ? "Fitting…" : "Lock protocol and run"}
            </button>
            {step2 && blockers.length > 0 && <span className="small">Resolve the blockers above and audit again.</span>}
          </div>
          <div aria-live="polite">
            {run.state === "loading" && <p className="state" role="status" data-testid="h5ad-run-loading">Fitting. Large files can take a while; keep this page open.</p>}
            {run.state === "error" && <p className="notice notice--error" role="alert" data-testid="h5ad-run-error">{run.message}</p>}
          </div>
        </li>
      </ol>

      {run.state === "done" && (
        <div ref={resultRef} tabIndex={-1} className="result-wrap" data-testid="h5ad-run-result">
          <H5adResultView run={run.value} title={runTitle.title} expected={runTitle.expected} />
        </div>
      )}
    </section>
  );
}
