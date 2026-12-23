import { useEffect, useId, useRef, useState, type FormEvent } from "react";
import { isProjectSlug } from "../api";

export const DEFAULT_LABEL = "Default";

/** Display name for a project; null is the default history. */
export function projectLabel(p: string | null): string {
  return p === null ? DEFAULT_LABEL : p;
}

/** Safe slug from a free-text name: [a-z][a-z0-9-]{0,39}, never "default". */
export function toSlug(name: string): string {
  let s = name
    .normalize("NFKD")
    .replace(/[\u0300-\u036f]/g, "")
    .toLowerCase()
    .replace(/[^a-z0-9]+/g, "-")
    .replace(/^-+|-+$/g, "");
  if (s && !/^[a-z]/.test(s)) s = `p-${s}`;
  return s.slice(0, 40).replace(/-+$/g, "");
}

interface Props {
  project: string | null;
  projects: string[];
  loading: boolean;
  error: string | null;
  /** Non-null while switching is not allowed (e.g. a fit is running). */
  lockedReason: string | null;
  onRequestSwitch: (next: string | null) => void;
  onCreate: (slug: string) => Promise<void>;
  onRetry: () => void;
}

const DEFAULT_VALUE = "__default__";

export function ProjectSwitcher({ project, projects, loading, error, lockedReason, onRequestSwitch, onCreate, onRetry }: Props) {
  const selId = useId();
  const nameId = useId();
  const [open, setOpen] = useState(false);
  const [name, setName] = useState("");
  const [creating, setCreating] = useState(false);
  const [createError, setCreateError] = useState<string | null>(null);
  const nameRef = useRef<HTMLInputElement>(null);
  const toggleRef = useRef<HTMLButtonElement>(null);

  useEffect(() => { if (open) nameRef.current?.focus(); }, [open]);

  const slug = toSlug(name);
  const slugErr = name.trim() === "" ? null
    : !slug ? "Use at least one letter or digit."
    : slug === "default" ? "“default” is reserved for the default history."
    : !isProjectSlug(slug) ? "This name cannot be used."
    : projects.includes(slug) ? "A project with this name already exists."
    : null;
  const canCreate = name.trim() !== "" && !slugErr && !creating && lockedReason === null;

  async function submit(e: FormEvent) {
    e.preventDefault();
    if (!canCreate) return;
    setCreating(true);
    setCreateError(null);
    try {
      await onCreate(slug);
      setName("");
      setOpen(false);
    } catch (err) {
      setCreateError(err instanceof Error ? err.message : "The project could not be created.");
    } finally {
      setCreating(false);
    }
  }

  function close() {
    setOpen(false);
    setName("");
    setCreateError(null);
    toggleRef.current?.focus();
  }

  return (
    <section className="projectbar no-print" aria-label="Project" data-testid="project-switcher">
      <div className="projectbar__row">
        <label htmlFor={selId} className="projectbar__label">Project</label>
        <select
          id={selId}
          className="projectbar__select"
          value={project ?? DEFAULT_VALUE}
          disabled={lockedReason !== null || loading}
          aria-describedby={lockedReason ? `${selId}-lock` : undefined}
          onChange={(e) => onRequestSwitch(e.target.value === DEFAULT_VALUE ? null : e.target.value)}
          data-testid="project-select"
        >
          <option value={DEFAULT_VALUE}>{DEFAULT_LABEL} history</option>
          {projects.map((p) => <option key={p} value={p}>{p}</option>)}
        </select>
        <button
          ref={toggleRef}
          type="button"
          className="btn btn--quiet"
          aria-expanded={open}
          onClick={() => (open ? close() : setOpen(true))}
          disabled={lockedReason !== null}
          data-testid="project-new"
        >
          New project
        </button>
        <span className="projectbar__active" data-testid="project-active" data-project={project ?? "default"}>
          Active: <strong>{projectLabel(project)}</strong>
        </span>
      </div>
      {lockedReason && <p id={`${selId}-lock`} className="small" data-testid="project-locked">{lockedReason}</p>}
      {loading && <p className="small" role="status">Loading projects…</p>}
      {error && (
        <p className="small projectbar__error" role="alert" data-testid="project-error">
          {error} <button type="button" className="link" onClick={onRetry}>Try again</button>
        </p>
      )}

      {open && (
        <form className="projectbar__form" onSubmit={submit} data-testid="project-create-form" noValidate>
          <div className="field">
            <label htmlFor={nameId}>New project name</label>
            <input
              ref={nameRef}
              id={nameId}
              type="text"
              maxLength={60}
              value={name}
              autoComplete="off"
              spellCheck={false}
              onChange={(e) => { setName(e.target.value); setCreateError(null); }}
              onKeyDown={(e) => { if (e.key === "Escape") close(); }}
              aria-invalid={slugErr ? true : undefined}
              aria-describedby={`${nameId}-h`}
              data-testid="project-name"
            />
            <span id={`${nameId}-h`} className="hint" data-testid="project-slug">
              {slugErr ?? (slug ? <>Will be created as <code>{slug}</code>, a separate run history in this workspace.</> : "Lowercase letters, digits and hyphens; starts with a letter; up to 40 characters.")}
            </span>
          </div>
          <div className="projectbar__actions">
            <button type="submit" className="btn btn--primary" disabled={!canCreate} data-testid="project-create">
              {creating ? "Creating…" : "Create and switch"}
            </button>
            <button type="button" className="btn btn--quiet" onClick={close} data-testid="project-cancel">Cancel</button>
          </div>
          {createError && <p className="notice notice--error" role="alert" data-testid="project-create-error">{createError}</p>}
        </form>
      )}
    </section>
  );
}

interface ConfirmProps {
  target: string | null | undefined; // undefined = closed
  onConfirm: () => void;
  onCancel: () => void;
}

/** Native modal dialog: focus is trapped and Escape cancels. */
export function ConfirmSwitch({ target, onConfirm, onCancel }: ConfirmProps) {
  const ref = useRef<HTMLDialogElement>(null);
  const titleId = useId();
  const open = target !== undefined;
  useEffect(() => {
    const d = ref.current;
    if (!d) return;
    if (open && !d.open) d.showModal();
    if (!open && d.open) d.close();
  }, [open]);
  return (
    <dialog ref={ref} className="confirm-dialog" aria-labelledby={titleId} onCancel={(e) => { e.preventDefault(); onCancel(); }} data-testid="project-confirm">
      <h2 id={titleId}>Switch to {open ? projectLabel(target ?? null) : ""}?</h2>
      <p>The current analysis inputs, audit and confirmation will be cleared, including any H5AD study result that was not downloaded. Saved runs stay in their own history and are not moved.</p>
      <div className="confirm-dialog__actions">
        <button type="button" className="btn btn--primary" onClick={onConfirm} data-testid="project-confirm-switch">Clear and switch</button>
        <button type="button" className="btn btn--quiet" onClick={onCancel} data-testid="project-confirm-cancel" autoFocus>Keep working here</button>
      </div>
    </dialog>
  );
}
