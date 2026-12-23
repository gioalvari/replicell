"""Loopback-only FastAPI app for the local workbench (see docs/workbench-contract.md).

The input validator (``replicell.workbench.inputs``) and the R engine
(``replicell.workbench.engine``) are imported lazily so the app starts, and
reports ``engine_ready: false``, when they are unavailable.
"""

from __future__ import annotations

import datetime as dt
import hmac
import importlib.util
import json
import logging
import re
import threading
from pathlib import Path
from typing import Any

from fastapi import FastAPI, Request
from fastapi.responses import FileResponse, JSONResponse, Response
from starlette.concurrency import run_in_threadpool

from replicell.workbench.history import (
    AUDIT_KEYS,
    History,
    valid_audit,
    valid_new_fit,
)
from replicell.workbench.projects import ProjectError, Projects

LOGGER = logging.getLogger(__name__)
MAX_BODY = 32 * 1024 * 1024
LOCAL_HOSTS = frozenset({"127.0.0.1", "localhost"})
AUDIT_FIELDS = frozenset(
    {"counts", "donors", "signature", "title", "cell_type", "expected"}
)
RUN_FIELDS = AUDIT_FIELDS | {"protocol_sha256", "confirmed"}
ARCHIVE_FILES = ("Replicell.html", "T2D.html")
_SHA = re.compile(r"^[0-9a-f]{64}$")
_HOST = re.compile(r"^(?P<name>[A-Za-z0-9.]+)(?::(?P<port>\d{1,5}))?$")
APP_CSP = (
    "default-src 'self'; script-src 'self'; style-src 'self' 'unsafe-inline'; "
    "img-src 'self' data:; connect-src 'self'; object-src 'none'; base-uri 'none'; "
    "form-action 'none'; frame-ancestors 'none'"
)
ARCHIVE_CSP = (
    "default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; "
    "img-src data:; base-uri 'none'; form-action 'none'; frame-ancestors 'none'"
)
SECURITY_HEADERS = {
    "X-Content-Type-Options": "nosniff",
    "Referrer-Policy": "no-referrer",
    "Cross-Origin-Opener-Policy": "same-origin",
    "Cross-Origin-Resource-Policy": "same-origin",
    "Cache-Control": "no-store",
}


class ApiError(Exception):
    """An error with a safe, user-facing message."""

    def __init__(self, status: int, detail: str) -> None:
        super().__init__(detail)
        self.status = status
        self.detail = detail


# Lazy wrappers around the other agents' modules (patched in tests).
def _prepare(payload: dict[str, Any]) -> Any:  # noqa: ANN401
    from replicell.workbench import inputs

    return inputs.prepare(payload)


def _fit(prepared: Any, rscript: Path) -> dict[str, Any]:  # noqa: ANN401
    from replicell.workbench import engine

    return engine.fit(prepared, rscript)


def _ready(rscript: Path) -> bool:
    try:
        from replicell.workbench import engine

        return bool(engine.ready(rscript))
    except Exception:  # noqa: BLE001 - any failure means "not ready"
        return False


H5_GENERIC = "The H5AD request is incompatible or invalid. Check the settings."
H5_UNAVAILABLE = "H5AD analysis is unavailable. Check the server setup."
MAX_ID = 128


def _anndata_available() -> bool:
    try:
        return importlib.util.find_spec("anndata") is not None
    except (ImportError, ValueError):
        return False


class _Disabled:
    """Stand-in when no H5AD folder is configured and h5py is absent."""

    enabled = False


def _make_catalog(h5ad_dir: Path | None) -> Any:  # noqa: ANN401
    try:
        from replicell.workbench.catalog import Catalog
    except ImportError:
        if h5ad_dir is None:
            return _Disabled()
        raise
    return Catalog(h5ad_dir)


def _h5_execute(
    catalog: Any,  # noqa: ANN401
    body: dict[str, Any],
    *,
    project: str,
    rscript: Path,
    run: bool,
) -> dict[str, Any]:
    """Delegate to the H5AD flow; map its errors to safe API errors."""
    try:
        from replicell.workbench.h5flow import FlowError, StaleLock, execute
    except ImportError:
        raise ApiError(503, H5_UNAVAILABLE) from None
    try:
        result = execute(catalog, body, project=project, rscript=rscript, run=run)
    except ApiError:
        raise
    except StaleLock:
        raise ApiError(
            409, "Inputs or settings changed since the audit. Audit again."
        ) from None
    except FlowError as exc:  # fixed messages only, never values or paths
        raise ApiError(422, str(exc)) from None
    except ValueError:
        raise ApiError(422, H5_GENERIC) from None
    except (RuntimeError, ImportError, OSError):
        raise ApiError(503, H5_UNAVAILABLE) from None
    if not isinstance(result, dict):
        LOGGER.error("h5ad flow returned an invalid response")
        raise ApiError(503, H5_UNAVAILABLE)
    return result


def _check_host(request: Request) -> str:
    host = request.headers.get("host", "")
    m = _HOST.match(host)
    if not m or m.group("name") not in LOCAL_HOSTS:
        raise ApiError(400, "Requests must use http://127.0.0.1 or http://localhost.")
    return host


def _check_post(request: Request, host: str) -> None:
    if request.headers.get("origin") != f"http://{host}":
        raise ApiError(403, "Cross-origin request refused. Use the workbench page.")
    if request.headers.get("sec-fetch-site", "same-origin") != "same-origin":
        raise ApiError(403, "Cross-site request refused. Use the workbench page.")
    if request.headers.get("x-replicell") != "local":
        raise ApiError(403, "Missing workbench header. Use the workbench page.")
    ctype = request.headers.get("content-type", "").split(";")[0].strip().lower()
    if ctype != "application/json":
        raise ApiError(415, "Send the request as application/json.")


async def _read_json(request: Request) -> dict[str, Any]:
    length = request.headers.get("content-length")
    if length is not None and (not length.isdigit() or int(length) > MAX_BODY):
        raise ApiError(413, "Request too large: the limit is 32 MiB in total.")
    chunks, size = [], 0
    async for chunk in request.stream():
        size += len(chunk)
        if size > MAX_BODY:
            raise ApiError(413, "Request too large: the limit is 32 MiB in total.")
        chunks.append(chunk)

    def _no_constant(_: str) -> None:
        raise ValueError("constant")

    try:
        body = json.loads(b"".join(chunks).decode("utf-8"), parse_constant=_no_constant)
    except (UnicodeDecodeError, ValueError):
        raise ApiError(400, "The request body is not valid UTF-8 JSON.") from None
    if not isinstance(body, dict):
        raise ApiError(400, "The request body must be a JSON object.")
    return body


def _validate_fields(body: dict[str, Any], fields: frozenset[str]) -> dict[str, Any]:
    if set(body) != fields:
        raise ApiError(422, "Unexpected or missing fields. Reload the page and retry.")
    for k in ("counts", "donors", "signature"):
        if not isinstance(body[k], str) or not body[k].strip():
            raise ApiError(422, f"The {k} file is empty or not text.")
    for k, n in (("title", 100), ("cell_type", 80)):
        v = body[k]
        if not isinstance(v, str) or not (1 <= len(v) <= n) or not v.isprintable():
            label = k.replace("_", " ")
            raise ApiError(422, f"The {label} must be 1-{n} printable characters.")
    if body["expected"] not in ("positive", "negative"):
        raise ApiError(422, "Expected direction must be positive or negative.")
    return {k: body[k] for k in AUDIT_FIELDS}


async def _audit(payload: dict[str, Any]) -> tuple[Any, dict[str, Any]]:
    try:
        prepared = await run_in_threadpool(_prepare, payload)
    except ValueError as exc:
        raise ApiError(422, str(exc) or "The input files failed validation.") from None
    except ImportError:
        raise ApiError(503, "The input validator is not installed yet.") from None
    audit = getattr(prepared, "audit", None)
    if not valid_audit(audit):
        LOGGER.error("audit result failed schema validation")
        raise ApiError(503, "The input validator returned an invalid audit.")
    return prepared, {k: audit[k] for k in AUDIT_KEYS}  # type: ignore[index]


def _file(path: Path, root: Path, csp: str) -> Response:
    try:
        real, base = path.resolve(strict=True), root.resolve(strict=True)
    except OSError:
        raise ApiError(404, "Not found.") from None
    if not real.is_relative_to(base) or not real.is_file():
        raise ApiError(404, "Not found.")
    return FileResponse(real, headers={"Content-Security-Policy": csp})


def create_app(
    *,
    workspace: Path,
    rscript: Path,
    archive: Path,
    static: Path,
    h5ad_dir: Path | None = None,
) -> FastAPI:
    """Build the workbench app.

    Parameters
    ----------
    workspace : Path
        Private directory for run history and temporary inputs (0700).
    rscript : Path
        Rscript executable used by the engine.
    archive : Path
        Directory holding ``Replicell.html`` and ``T2D.html``.
    static : Path
        Built front-end (``index.html`` and assets).
    h5ad_dir : Path, optional
        Trusted read-only folder of ``.h5ad`` files; ``None`` disables H5AD.
    """
    workspace.mkdir(mode=0o700, parents=True, exist_ok=True)
    workspace.chmod(0o700)
    history = History(workspace)
    projects = Projects(workspace)
    run_lock = threading.Lock()
    app = FastAPI(docs_url=None, redoc_url=None, openapi_url=None)
    app.state.run_lock = run_lock
    catalog = _make_catalog(h5ad_dir)
    app.state.catalog = catalog

    def _selected(request: Request) -> History:
        # Resolved per request; there is no global "current project".
        name = request.headers.get("x-replicell-project")
        return projects.history(name, history)

    def _project_name(request: Request) -> str:
        _selected(request)  # validates the selection header
        return request.headers.get("x-replicell-project") or "default"

    async def _heavy(fn: Any, *args: Any, **kwargs: Any) -> Any:  # noqa: ANN401
        if not run_lock.acquire(blocking=False):
            raise ApiError(429, "Another analysis is in progress. Wait and retry.")
        try:
            return await run_in_threadpool(fn, *args, **kwargs)
        finally:
            run_lock.release()

    def _list() -> dict[str, Any]:
        enabled = bool(catalog.enabled)
        files: list[dict[str, Any]] = []
        if enabled:
            try:
                raw = catalog.list_files()
            except (ValueError, OSError):
                raise ApiError(503, H5_UNAVAILABLE) from None
            files = [
                {"id": str(f["id"]), "name": str(f["name"]), "size": int(f["size"])}
                for f in raw
            ]
        return {"enabled": enabled, "available": _anndata_available(), "files": files}

    def _inspect(file_id: str) -> dict[str, Any]:
        if not catalog.enabled:
            raise ApiError(404, "H5AD folder is not configured.")
        try:
            return dict(catalog.inspect(file_id))
        except (ValueError, KeyError, OSError):
            raise ApiError(
                422, "The H5AD file is invalid or no longer available."
            ) from None

    @app.post("/api/h5ad/list")
    async def h5ad_list(request: Request) -> dict[str, Any]:
        await run_in_threadpool(_project_name, request)
        if await _read_json(request):
            raise ApiError(422, "Send an empty JSON object.")
        return await run_in_threadpool(_list)

    @app.post("/api/h5ad/inspect")
    async def h5ad_inspect(request: Request) -> dict[str, Any]:
        await run_in_threadpool(_project_name, request)
        body = await _read_json(request)
        fid = body.get("id")
        if (
            set(body) != {"id"}
            or not isinstance(fid, str)
            or not (1 <= len(fid) <= MAX_ID and fid.isprintable())
        ):
            raise ApiError(422, "Send only a valid file id.")
        return await _heavy(_inspect, fid)

    async def _h5_flow(request: Request, *, run: bool) -> dict[str, Any]:
        project = await run_in_threadpool(_project_name, request)
        body = await _read_json(request)
        if not catalog.enabled:
            raise ApiError(404, "H5AD folder is not configured.")
        return await _heavy(
            _h5_execute, catalog, body, project=project, rscript=rscript, run=run
        )

    @app.post("/api/h5ad/audit")
    async def h5ad_audit(request: Request) -> dict[str, Any]:
        return await _h5_flow(request, run=False)

    @app.post("/api/h5ad/run")
    async def h5ad_run(request: Request) -> dict[str, Any]:
        return await _h5_flow(request, run=True)

    @app.exception_handler(ApiError)
    async def _api_error(_: Request, exc: ApiError) -> JSONResponse:
        return JSONResponse({"detail": exc.detail}, status_code=exc.status)

    @app.exception_handler(ProjectError)
    async def _project_error(_: Request, exc: ProjectError) -> JSONResponse:
        return JSONResponse({"detail": exc.detail}, status_code=exc.status)

    @app.get("/api/projects")
    async def list_projects() -> dict[str, list[str]]:
        return {"projects": await run_in_threadpool(projects.list)}

    @app.post("/api/projects", status_code=201)
    async def create_project(request: Request) -> dict[str, str]:
        body = await _read_json(request)
        if set(body) != {"name"}:
            raise ApiError(422, "Send only the project name.")
        return {"name": await run_in_threadpool(projects.create, body["name"])}

    @app.exception_handler(Exception)
    async def _unexpected(_: Request, exc: Exception) -> JSONResponse:
        LOGGER.error("unexpected error: %s", type(exc).__name__)
        return JSONResponse({"detail": "Unexpected server error."}, status_code=500)

    @app.middleware("http")
    async def _guard(request: Request, call_next: Any) -> Response:  # noqa: ANN401
        try:
            host = _check_host(request)
            if request.method == "POST":
                _check_post(request, host)
            elif request.method not in ("GET", "HEAD"):
                raise ApiError(405, "Method not allowed.")
        except ApiError as exc:
            response: Response = JSONResponse({"detail": exc.detail}, exc.status)
        else:
            response = await call_next(request)
        for k, v in SECURITY_HEADERS.items():
            response.headers.setdefault(k, v)
        response.headers.setdefault("Content-Security-Policy", APP_CSP)
        return response

    @app.get("/api/status")
    async def status() -> dict[str, bool]:
        ready = await run_in_threadpool(_ready, rscript)
        archived = all((archive / n).is_file() for n in ARCHIVE_FILES)
        return {"engine_ready": ready, "archive_ready": archived}

    @app.post("/api/audit")
    async def audit(request: Request) -> dict[str, Any]:
        await run_in_threadpool(_selected, request)
        payload = _validate_fields(await _read_json(request), AUDIT_FIELDS)
        _, result = await _audit(payload)
        return result

    @app.post("/api/run")
    async def run(request: Request) -> dict[str, Any]:
        target = await run_in_threadpool(_selected, request)
        body = await _read_json(request)
        payload = _validate_fields(body, RUN_FIELDS)
        lock = body["protocol_sha256"]
        if not isinstance(lock, str) or not _SHA.match(lock):
            raise ApiError(422, "Run the audit first: protocol_sha256 is missing.")
        if body["confirmed"] is not True:
            raise ApiError(
                422,
                "Confirm independent donors, external signature "
                "and coverage before running.",
            )
        if not run_lock.acquire(blocking=False):
            raise ApiError(429, "Another run is in progress. Wait and retry.")
        try:
            prepared, result = await _audit(payload)
            if not hmac.compare_digest(result["protocol_sha256"], lock):
                raise ApiError(
                    409,
                    "Inputs or settings changed since the audit. "
                    "Audit again before running.",
                )
            if not await run_in_threadpool(_ready, rscript):
                raise ApiError(
                    503,
                    "The R engine is not available. Check the R "
                    "environment and restart the workbench.",
                )
            fit = await run_in_threadpool(_run_fit, prepared, rscript)
            if not valid_new_fit(fit, result):
                raise ApiError(
                    503, "The fit returned an invalid result; nothing saved."
                )
            created = dt.datetime.now(dt.UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
            return target.save(result, fit, created)
        finally:
            run_lock.release()

    @app.get("/api/runs")
    async def runs(request: Request) -> list[dict[str, Any]]:
        target = await run_in_threadpool(_selected, request)
        return await run_in_threadpool(target.list)

    @app.get("/archive/{name}")
    async def archived(name: str) -> Response:
        if name not in ARCHIVE_FILES:
            raise ApiError(404, "Only Replicell.html and T2D.html are archived.")
        if not (archive / name).is_file():
            raise ApiError(404, "The archived study pages are not installed.")
        return _file(archive / name, archive, ARCHIVE_CSP)

    @app.get("/{path:path}")
    async def frontend(path: str) -> Response:
        if path.startswith("api/"):
            raise ApiError(404, "Unknown API endpoint.")
        if not (static / "index.html").is_file():
            raise ApiError(503, "The workbench front-end is not built.")
        target = static / (path or "index.html")
        if not path or not target.is_file():
            target = static / "index.html"
        return _file(target, static, APP_CSP)

    return app


def _run_fit(prepared: Any, rscript: Path) -> dict[str, Any]:  # noqa: ANN401
    """Call the engine; map controlled failures to a safe 503."""
    try:
        return _fit(prepared, rscript)
    except (RuntimeError, ImportError):
        raise ApiError(
            503, "The fit failed or the engine is unavailable; nothing was saved."
        ) from None
