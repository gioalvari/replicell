// Same-origin JSON client for the local workbench API (docs/workbench-contract.md).
import { isAudit, isRun, isStatus, type Audit, type Inputs, type Run, type Status } from "./types";

export const MAX_BODY_BYTES = 32 * 1024 * 1024;

export class ApiError extends Error {
  readonly status: number;
  constructor(message: string, status: number) {
    super(message);
    this.status = status;
  }
}

async function readError(res: Response): Promise<string> {
  try {
    const body: unknown = await res.json();
    if (typeof body === "object" && body !== null && "detail" in body) {
      const d = (body as { detail: unknown }).detail;
      if (typeof d === "string" && d.length > 0) return d.slice(0, 500);
    }
  } catch {
    /* non-JSON error body */
  }
  if (res.status === 413) return "The files are too large for the local workbench (32 MiB limit).";
  if (res.status === 409) return "The protocol lock no longer matches the inputs. Run the audit again.";
  if (res.status === 422) return "The inputs are not compatible with this analysis. Check the selections and try again.";
  if (res.status === 429) return "The workbench is busy with another analysis. Wait for it to finish, then try again.";
  if (res.status === 503) return "The analysis engine is unavailable or the model could not be fitted.";
  return `The request failed (HTTP ${res.status}).`;
}

/** Child project slug (docs/portable-contract.md). `default` is reserved. */
export const PROJECT_SLUG = /^[a-z][a-z0-9-]{0,39}$/;
export const isProjectSlug = (x: unknown): x is string => typeof x === "string" && PROJECT_SLUG.test(x) && x !== "default";

/** Project header only for a user-selected child project; null = default history. */
function projectHeaders(project: string | null): Record<string, string> {
  if (project === null) return {};
  if (!isProjectSlug(project)) throw new ApiError("The selected project name is not valid.", 400);
  return { "X-Replicell-Project": project };
}

async function getJson(path: string, signal?: AbortSignal, project: string | null = null): Promise<unknown> {
  const res = await fetch(path, { method: "GET", credentials: "same-origin", cache: "no-store", headers: projectHeaders(project), signal });
  if (!res.ok) throw new ApiError(await readError(res), res.status);
  return res.json();
}

export async function postJson(path: string, body: object, signal?: AbortSignal, project: string | null = null): Promise<unknown> {
  const text = JSON.stringify(body);
  if (new Blob([text]).size > MAX_BODY_BYTES) {
    throw new ApiError("The files are too large for the local workbench (32 MiB limit).", 413);
  }
  const res = await fetch(path, {
    method: "POST",
    credentials: "same-origin",
    cache: "no-store",
    headers: { "Content-Type": "application/json", "X-Replicell": "local", ...projectHeaders(project) },
    body: text,
    signal,
  });
  if (!res.ok) throw new ApiError(await readError(res), res.status);
  return res.json();
}

const shapeError = () => new ApiError("The server returned an unexpected response.", 502);

export async function getStatus(signal?: AbortSignal): Promise<Status> {
  const x = await getJson("/api/status", signal);
  if (!isStatus(x)) throw shapeError();
  return x;
}

export async function postAudit(inputs: Inputs, project: string | null, signal?: AbortSignal): Promise<Audit> {
  const x = await postJson("/api/audit", inputs, signal, project);
  if (!isAudit(x)) throw shapeError();
  return x;
}

export async function postRun(inputs: Inputs, protocol_sha256: string, project: string | null, signal?: AbortSignal): Promise<Run> {
  const x = await postJson("/api/run", { ...inputs, protocol_sha256, confirmed: true }, signal, project);
  // New runs must carry diagnostics; only older saved runs may lack them.
  if (!isRun(x) || x.diagnostics === undefined) throw shapeError();
  return x;
}

export async function getRuns(project: string | null, signal?: AbortSignal): Promise<Run[]> {
  const x = await getJson("/api/runs", signal, project);
  if (!Array.isArray(x)) throw shapeError();
  return x.filter(isRun).slice(0, 50);
}

export async function getDemoFile(name: "counts" | "donors" | "signature", signal?: AbortSignal): Promise<string> {
  const res = await fetch(`/demo/${name}.tsv`, { credentials: "same-origin", cache: "no-store", signal });
  if (!res.ok) throw new ApiError("The synthetic demo files are not available in this build.", res.status);
  return res.text();
}

/** Child projects, sorted by the server; the default history is not listed. */
export async function getProjects(signal?: AbortSignal): Promise<string[]> {
  const x = await getJson("/api/projects", signal);
  if (typeof x !== "object" || x === null || !Array.isArray((x as { projects?: unknown }).projects)) throw shapeError();
  const list = (x as { projects: unknown[] }).projects;
  if (!list.every(isProjectSlug)) throw shapeError();
  return [...new Set(list as string[])].sort();
}

export async function createProject(name: string, signal?: AbortSignal): Promise<string> {
  if (!isProjectSlug(name)) throw new ApiError("Use a name that starts with a letter: lowercase letters, digits and hyphens, up to 40 characters.", 400);
  let x: unknown;
  try {
    x = await postJson("/api/projects", { name }, signal);
  } catch (e) {
    if (e instanceof ApiError && e.status === 409) throw new ApiError("A project with this name already exists.", 409);
    throw e;
  }
  const n = typeof x === "object" && x !== null ? (x as { name?: unknown }).name : undefined;
  if (n !== name) throw shapeError();
  return name;
}
