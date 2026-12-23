import { useCallback, useEffect, useRef, useState } from "react";
import { ApiError, createProject, getProjects, getRuns, getStatus } from "./api";
import { Analysis, type AnalysisActivity } from "./components/Analysis";
import { ConfirmSwitch, ProjectSwitcher, projectLabel } from "./components/ProjectSwitcher";
import { Archive } from "./components/Archive";
import { History } from "./components/History";
import { H5adStudies } from "./components/H5adStudies";
import type { Run, Status } from "./types";

type View = "new" | "h5ad" | "history" | "archive";
const VIEWS: { id: View; label: string }[] = [
  { id: "new", label: "New analysis" },
  { id: "h5ad", label: "H5AD studies" },
  { id: "history", label: "Run history" },
  { id: "archive", label: "Study archive" },
];

function viewFromHash(): View {
  const h = window.location.hash.replace(/^#/, "");
  return h === "history" || h === "archive" || h === "h5ad" ? h : "new";
}

export function App() {
  const [view, setView] = useState<View>(viewFromHash);
  const [status, setStatus] = useState<Status | null>(null);
  const [statusError, setStatusError] = useState<string | null>(null);
  const [runs, setRuns] = useState<Run[]>([]);
  const [runsLoading, setRunsLoading] = useState(false);
  const [runsError, setRunsError] = useState<string | null>(null);
  const [selected, setSelected] = useState<string | null>(null);
  const runsReq = useRef(0);
  const runsCtl = useRef<AbortController | null>(null);
  // Project: null = default history. Held in memory only, never stored.
  const [project, setProject] = useState<string | null>(null);
  const projectRef = useRef<string | null>(null);
  const [projects, setProjects] = useState<string[]>([]);
  const [projectsLoading, setProjectsLoading] = useState(true);
  const [projectsError, setProjectsError] = useState<string | null>(null);
  const [formActivity, setActivity] = useState<AnalysisActivity>({ dirty: false, fitting: false });
  const [h5adActivity, setH5adActivity] = useState<AnalysisActivity>({ dirty: false, fitting: false });
  const activity: AnalysisActivity = {
    dirty: formActivity.dirty || h5adActivity.dirty,
    fitting: formActivity.fitting || h5adActivity.fitting,
  };
  const [pending, setPending] = useState<string | null | undefined>(undefined);
  const [switchNotice, setSwitchNotice] = useState("");
  const mainRef = useRef<HTMLElement>(null);

  useEffect(() => {
    const ctl = new AbortController();
    getStatus(ctl.signal)
      .then(setStatus)
      .catch((e: unknown) => {
        if (ctl.signal.aborted) return;
        setStatusError(e instanceof ApiError ? e.message : "The local workbench could not be reached.");
      });
    return () => ctl.abort();
  }, []);

  const loadRuns = useCallback(async (forProject: string | null) => {
    const n = ++runsReq.current;
    runsCtl.current?.abort();
    const ctl = new AbortController();
    runsCtl.current = ctl;
    setRunsLoading(true);
    setRunsError(null);
    try {
      const list = await getRuns(forProject, ctl.signal);
      // Drop responses superseded by a newer request or another project.
      if (n !== runsReq.current || forProject !== projectRef.current) return;
      setRuns(list);
      setSelected((cur) => (cur && list.some((r) => r.id === cur) ? cur : list[0]?.id ?? null));
    } catch (e) {
      if (ctl.signal.aborted) return;
      if (n === runsReq.current) setRunsError(e instanceof ApiError ? e.message : "Run history could not be loaded.");
    } finally {
      if (n === runsReq.current) setRunsLoading(false);
    }
  }, []);

  useEffect(() => { void loadRuns(null); }, [loadRuns]);

  const loadProjects = useCallback(async (signal?: AbortSignal) => {
    setProjectsLoading(true);
    setProjectsError(null);
    try {
      const list = await getProjects(signal);
      setProjects(list);
    } catch (e) {
      if (signal?.aborted) return;
      setProjectsError(e instanceof ApiError ? e.message : "Projects could not be loaded.");
    } finally {
      if (!signal?.aborted) setProjectsLoading(false);
    }
  }, []);

  useEffect(() => {
    const ctl = new AbortController();
    void loadProjects(ctl.signal);
    return () => ctl.abort();
  }, [loadProjects]);

  /** Apply a switch: new Analysis mount (clears form, audit, lock, result) and a fresh history. */
  const applySwitch = useCallback((next: string | null) => {
    projectRef.current = next;
    setProject(next);
    setRuns([]);
    setSelected(null);
    setRunsError(null);
    setActivity({ dirty: false, fitting: false });
    setH5adActivity({ dirty: false, fitting: false });
    setSwitchNotice(`Switched to the ${projectLabel(next)} history.`);
    void loadRuns(next);
  }, [loadRuns]);

  function requestSwitch(next: string | null) {
    if (next === project || activity.fitting) return;
    if (activity.dirty) setPending(next);
    else applySwitch(next);
  }

  async function create(slug: string) {
    const name = await createProject(slug);
    await loadProjects();
    if (activity.dirty) setPending(name);
    else applySwitch(name);
  }

  useEffect(() => {
    const onHash = () => setView(viewFromHash());
    window.addEventListener("hashchange", onHash);
    return () => window.removeEventListener("hashchange", onHash);
  }, []);

  function go(v: View) {
    if (window.location.hash !== `#${v}`) window.history.pushState(null, "", `#${v}`);
    setView(v);
    requestAnimationFrame(() => mainRef.current?.focus());
  }

  const onRunComplete = useCallback((r: Run, forProject: string | null) => {
    if (forProject !== projectRef.current) return; // stale: project changed
    setSelected(r.id);
    void loadRuns(forProject);
  }, [loadRuns]);

  return (
    <>
      <a className="skip" href="#main">Skip to content</a>
      <header className="masthead no-print">
        <div className="masthead__brand">
          <p className="masthead__name">Replicell</p>
          <p className="masthead__tag">Local workbench · research use only</p>
        </div>
        <div className="masthead__status" data-testid="status" aria-live="polite">
          {status === null && !statusError && <span className="pill">Connecting…</span>}
          {statusError && <span className="pill pill--bad" data-testid="status-error">{statusError}</span>}
          {status && (
            <>
              <span className={`pill ${status.engine_ready ? "pill--ok" : "pill--bad"}`} data-testid="status-engine" data-ready={status.engine_ready}>
                Engine {status.engine_ready ? "ready" : "unavailable"}
              </span>
              <span className={`pill ${status.archive_ready ? "pill--ok" : "pill--muted"}`} data-testid="status-archive" data-ready={status.archive_ready}>
                Archive {status.archive_ready ? "available" : "not found"}
              </span>
            </>
          )}
        </div>
      </header>

      <nav className="tabs no-print" aria-label="Workbench sections">
        <ul>
          {VIEWS.map((v) => (
            <li key={v.id}>
              <a href={`#${v.id}`} aria-current={view === v.id ? "page" : undefined} data-testid={`nav-${v.id}`}
                onClick={(e) => { e.preventDefault(); go(v.id); }}>
                {v.label}
              </a>
            </li>
          ))}
        </ul>
      </nav>

      <ProjectSwitcher
        project={project}
        projects={projects}
        loading={projectsLoading}
        error={projectsError}
        lockedReason={activity.fitting ? "Switching is unavailable while an audit or model fit is running." : null}
        onRequestSwitch={requestSwitch}
        onCreate={create}
        onRetry={() => void loadProjects()}
      />
      <p className="sr-only" role="status" data-testid="project-announce">{switchNotice}</p>
      <ConfirmSwitch
        target={pending}
        onConfirm={() => { const t = pending; setPending(undefined); if (t !== undefined) applySwitch(t); }}
        onCancel={() => setPending(undefined)}
      />

      <main id="main" ref={mainRef} tabIndex={-1}>
        <div hidden={view !== "new"}>
          <Analysis key={project ?? "~default"} status={status} project={project} projectLabel={projectLabel(project)}
            onRunComplete={onRunComplete} onActivity={setActivity} />
        </div>
        <div hidden={view !== "h5ad"}>
          <H5adStudies key={project ?? "~default"} status={status} project={project} projectLabel={projectLabel(project)} onActivity={setH5adActivity} />
        </div>
        <div hidden={view !== "history"}>
          <History projectLabel={projectLabel(project)} runs={runs} loading={runsLoading} error={runsError} selectedId={selected} onSelect={setSelected} onReload={() => void loadRuns(project)} />
        </div>
        <div hidden={view !== "archive"}><Archive status={status} /></div>
      </main>

      <footer className="colophon no-print">
        <p>Runs on this computer only. Imported files are sent to the local engine and are not kept in the browser; only aggregate results are stored.</p>
      </footer>
    </>
  );
}
