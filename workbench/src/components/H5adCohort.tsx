import { useEffect, useId, useRef } from "react";
import { ApiError } from "../api";
import { inspectH5ad, type CatalogFile, type Inspection, type Mode } from "../h5ad";

type Phase<T> = { state: "idle" } | { state: "loading" } | { state: "done"; value: T } | { state: "error"; message: string };

/** Sentinel for "use the variable index (var_names)" → gene_key null. */
export const VAR_INDEX = "\u0000index";

export interface Cohort {
  uid: number;
  fileId: string;
  label: string;
  insp: Phase<Inspection>;
  layer: string;
  geneKey: string;
  donor: string;
  group: string;
  caseValue: string;
  controlValue: string;
  cellKey: string;
  covariates: string[];
}

export function emptyCohort(uid: number): Cohort {
  return { uid, fileId: "", label: "", insp: { state: "idle" }, layer: "", geneKey: VAR_INDEX, donor: "", group: "", caseValue: "", controlValue: "", cellKey: "", covariates: [] };
}

const PRINTABLE = /^[^\p{Cc}\p{Cf}]+$/u;
const LABEL = /^[a-z][a-z0-9-]{0,39}$/;

export function valueError(v: string, what: string): string | null {
  if (v.length === 0) return `Enter the ${what}.`;
  if (v.length > 100) return "Use at most 100 characters.";
  if (!PRINTABLE.test(v)) return "Use printable characters only.";
  return null;
}

/** All problems that stop the audit for one cohort, in reading order. */
export function cohortErrors(c: Cohort, mode: Mode, labels: string[], files: string[]): Record<string, string> {
  const e: Record<string, string> = {};
  if (!c.fileId) e.file = "Choose a file.";
  if (!LABEL.test(c.label)) e.label = "Start with a lowercase letter; then lowercase letters, digits or hyphens (max 40).";
  else if (labels.filter((l) => l === c.label).length > 1) e.label = "Each cohort needs its own label.";
  if (c.fileId && files.filter((f) => f === c.fileId).length > 1) e.file = "Each cohort must use a different file.";
  if (c.insp.state !== "done") return { ...e, ...(c.fileId ? { inspect: c.insp.state === "error" ? "The file details could not be read. Choose another file or try again." : "Wait for the file details to load." } : {}) };
  if (!c.layer) e.layer = "Choose a count layer.";
  if (!c.donor) e.donor = "Choose the donor key.";
  if (!c.group) e.group = mode === "paired" ? "Choose the condition key." : "Choose the group key.";
  if (!c.cellKey) e.cellKey = "Choose the cell-type key.";
  if (c.donor && c.donor === c.group) e.group = "Use a key different from the donor key.";
  const a = valueError(c.caseValue, mode === "paired" ? "condition value" : "case value");
  const b = valueError(c.controlValue, mode === "paired" ? "reference value" : "control value");
  if (a) e.caseValue = a;
  if (b) e.controlValue = b;
  if (!a && !b && c.caseValue === c.controlValue) e.controlValue = "Must differ from the other value.";
  if (c.covariates.some((k) => k === c.donor || k === c.group || k === c.cellKey)) e.covariates = "Covariates cannot repeat the donor, group or cell-type key.";
  return e;
}

function msg(e: unknown): string {
  if (e instanceof ApiError) return e.message;
  return "The local workbench could not be reached. Check that it is still running.";
}

interface Props {
  index: number;
  cohort: Cohort;
  mode: Mode;
  files: CatalogFile[];
  project: string | null;
  errors: Record<string, string>;
  showErrors: boolean;
  disabled: boolean;
  removable: boolean;
  onChange: (next: Cohort) => void;
  onRemove: () => void;
}

function sizeLabel(n: number): string {
  if (n < 1024 * 1024) return `${Math.max(1, Math.round(n / 1024))} KiB`;
  if (n < 1024 ** 3) return `${(n / 1024 ** 2).toFixed(1)} MiB`;
  return `${(n / 1024 ** 3).toFixed(2)} GiB`;
}

export function CohortCard({ index, cohort: c, mode, files, project, errors, showErrors, disabled, removable, onChange, onRemove }: Props) {
  const uid = useId();
  const id = (k: string) => `${uid}-${k}`;
  const ctl = useRef<AbortController | null>(null);
  const latest = useRef(c);
  latest.current = c;
  useEffect(() => () => ctl.current?.abort(), []);

  const set = (patch: Partial<Cohort>) => onChange({ ...latest.current, ...patch });
  const err = (k: string) => (showErrors || k === "label" ? errors[k] : undefined);
  const n = index + 1;
  const tid = (k: string) => `h5ad-cohort-${n}-${k}`;

  async function chooseFile(fileId: string) {
    ctl.current?.abort();
    const reset: Partial<Cohort> = { fileId, layer: "", geneKey: VAR_INDEX, donor: "", group: "", cellKey: "", covariates: [] };
    if (!fileId) { set({ ...reset, insp: { state: "idle" } }); return; }
    const a = new AbortController();
    ctl.current = a;
    set({ ...reset, insp: { state: "loading" } });
    try {
      const insp = await inspectH5ad(fileId, project, a.signal);
      if (a.signal.aborted) return;
      const only = insp.layers.length === 1 ? insp.layers[0]?.name ?? "" : "";
      onChange({ ...latest.current, insp: { state: "done", value: insp }, layer: only });
    } catch (e) {
      if (a.signal.aborted) return;
      onChange({ ...latest.current, insp: { state: "error", message: msg(e) } });
    }
  }

  const insp = c.insp.state === "done" ? c.insp.value : null;
  const layer = insp?.layers.find((l) => l.name === c.layer) ?? null;
  const obs = insp?.obs_keys ?? [];
  const paired = mode === "paired";

  const describe = (k: string, hint: string) => ({
    "aria-invalid": err(k) ? true : undefined,
    "aria-describedby": `${id(k)}-h`,
    hintNode: <span id={`${id(k)}-h`} className="hint">{err(k) ?? hint}</span>,
  });

  function select(k: "donor" | "group" | "cellKey", label: string, hint: string) {
    const d = describe(k, hint);
    return (
      <div className="field">
        <label htmlFor={id(k)}>{label}</label>
        <select id={id(k)} className="select" value={c[k]} disabled={disabled || !insp}
          onChange={(e) => set({ [k]: e.target.value })} aria-invalid={d["aria-invalid"]} aria-describedby={d["aria-describedby"]} data-testid={tid(k === "cellKey" ? "cell-key" : k)}>
          <option value="">Choose a key…</option>
          {obs.map((o) => <option key={o} value={o}>{o}</option>)}
        </select>
        {d.hintNode}
      </div>
    );
  }

  function text(k: "caseValue" | "controlValue", label: string, hint: string) {
    const d = describe(k, hint);
    return (
      <div className="field">
        <label htmlFor={id(k)}>{label}</label>
        <input id={id(k)} type="text" className="mono-input" maxLength={100} value={c[k]} autoComplete="off" spellCheck={false} disabled={disabled}
          onChange={(e) => set({ [k]: e.target.value })} aria-invalid={d["aria-invalid"]} aria-describedby={d["aria-describedby"]} data-testid={tid(k === "caseValue" ? "case" : "control")} />
        {d.hintNode}
      </div>
    );
  }

  const fileD = describe("file", "Files in the folder chosen when the workbench was started.");
  const labelD = describe("label", "Shown in the report, e.g. cohort-a.");
  const layerD = describe("layer", "Choose raw integer counts. X is never assumed to be raw.");
  const covD = describe("covariates", "Numeric donor-level columns used as adjustment terms.");

  return (
    <li className="cohort" data-testid={`h5ad-cohort-${n}`}>
      <fieldset className="cohort__set" disabled={disabled}>
        <legend className="cohort__legend">
          {mode === "multi" ? `Cohort ${n}` : "Study file"}
          {c.label && LABEL.test(c.label) && <span className="cohort__slug">{c.label}</span>}
        </legend>

        <div className="fields fields--tight">
          <div className="field">
            <label htmlFor={id("file")}>H5AD file</label>
            <select id={id("file")} className="select" value={c.fileId} onChange={(e) => void chooseFile(e.target.value)}
              aria-invalid={fileD["aria-invalid"]} aria-describedby={fileD["aria-describedby"]} data-testid={tid("file")}>
              <option value="">Choose a file…</option>
              {files.map((f) => <option key={f.id} value={f.id}>{f.name} ({sizeLabel(f.size)})</option>)}
            </select>
            {fileD.hintNode}
          </div>
          <div className="field">
            <label htmlFor={id("label")}>Label</label>
            <input id={id("label")} type="text" className="mono-input" maxLength={40} value={c.label} autoComplete="off" spellCheck={false}
              onChange={(e) => set({ label: e.target.value })} aria-invalid={c.label !== "" && labelD["aria-invalid"] ? true : undefined}
              aria-describedby={labelD["aria-describedby"]} data-testid={tid("label")} />
            <span id={`${id("label")}-h`} className="hint">{c.label !== "" && errors.label ? errors.label : "Lowercase slug shown in the report, e.g. cohort-a."}</span>
          </div>
        </div>

        <div aria-live="polite">
          {c.insp.state === "loading" && <p className="state" role="status" data-testid={tid("inspect-loading")}>Reading file structure…</p>}
          {c.insp.state === "error" && (
            <p className="notice notice--error" role="alert" data-testid={tid("inspect-error")}>
              {c.insp.message}{" "}
              <button type="button" className="link" onClick={() => void chooseFile(c.fileId)}>Try again</button>
            </p>
          )}
          {insp && (
            <p className="meta" data-testid={tid("shape")}>
              {insp.n_obs.toLocaleString("en-GB")} cells · {insp.n_vars.toLocaleString("en-GB")} genes · {insp.obs_keys.length} cell-level keys · {insp.layers.length} layer{insp.layers.length === 1 ? "" : "s"}
            </p>
          )}
        </div>

        {insp && (
          <>
            <div className="fields fields--tight">
              <div className="field">
                <label htmlFor={id("layer")}>Count layer</label>
                <select id={id("layer")} className="select" value={c.layer} onChange={(e) => set({ layer: e.target.value, geneKey: VAR_INDEX })}
                  aria-invalid={layerD["aria-invalid"]} aria-describedby={layerD["aria-describedby"]} data-testid={tid("layer")}>
                  <option value="">Choose a layer…</option>
                  {insp.layers.map((l) => <option key={l.name} value={l.name}>{l.name} ({l.n_vars.toLocaleString("en-GB")} genes)</option>)}
                </select>
                {layerD.hintNode}
              </div>
              <div className="field">
                <label htmlFor={id("gene")}>Gene identifiers</label>
                <select id={id("gene")} className="select" value={c.geneKey} disabled={!layer} onChange={(e) => set({ geneKey: e.target.value })}
                  aria-describedby={`${id("gene")}-h`} data-testid={tid("gene-key")}>
                  <option value={VAR_INDEX}>Variable index (var_names)</option>
                  {(layer?.var_keys ?? []).map((k) => <option key={k} value={k}>{k}</option>)}
                </select>
                <span id={`${id("gene")}-h`} className="hint">Must match the gene IDs in the signature exactly.</span>
              </div>
              {select("donor", "Donor key", paired ? "One person per value; each must appear in both conditions." : "One value per independent person.")}
              {select("cellKey", "Cell-type key", "Cells are kept where this key equals the cell type above.")}
              {select("group", paired ? "Condition key" : "Group key", paired ? "Marks the two conditions within each person." : "Marks case and control donors.")}
              <div className="field field--spacer" aria-hidden="true" />
              {text("caseValue", paired ? "Condition value (e.g. post)" : "Case value", "Exact, case-sensitive text. Spaces count.")}
              {text("controlValue", paired ? "Reference value (e.g. pre)" : "Control value", "Exact, case-sensitive text. Spaces count.")}
            </div>

            {!paired && (
              <fieldset className="field covars" aria-describedby={covD["aria-describedby"]} data-testid={tid("covariates")}>
                <legend>Covariates <span className="hint">(optional)</span></legend>
                {obs.length === 0 ? <p className="empty">No cell-level keys found.</p> : (
                  <div className="chips">
                    {obs.map((o) => (
                      <label key={o} className="chip">
                        <input type="checkbox" checked={c.covariates.includes(o)} disabled={o === c.donor || o === c.group || o === c.cellKey}
                          onChange={(e) => set({ covariates: e.target.checked ? [...c.covariates, o] : c.covariates.filter((k) => k !== o) })} />
                        <span>{o}</span>
                      </label>
                    ))}
                  </div>
                )}
                {covD.hintNode}
              </fieldset>
            )}
          </>
        )}

        {removable && (
          <div className="cohort__foot no-print">
            <button type="button" className="btn btn--quiet" onClick={onRemove} data-testid={tid("remove")}>Remove cohort {n}</button>
          </div>
        )}
      </fieldset>
    </li>
  );
}
