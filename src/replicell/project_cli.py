"""Project subcommands of the ``replicell`` CLI: init, validate, run, report, serve.

Heavy or optional modules (PyYAML, the SDK, the workbench server) are imported
lazily so the legacy ``prepare``/``primary``/``robustness`` commands keep
working without them. Nothing in a configuration is ever executed.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from pathlib import Path
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    SubParsers = argparse._SubParsersAction[argparse.ArgumentParser]

COMMANDS = frozenset(
    {
        "init",
        "validate",
        "run",
        "report",
        "serve",
        "init-many",
        "audit-many",
        "run-many",
    }
)
DEFAULT_MANIFEST = "multicohort.yaml"
HEX64 = re.compile(r"[0-9a-f]{64}")
HEX32 = re.compile(r"[0-9a-f]{32}")
DEFAULT_CONFIG = "replicell.yaml"
DEFAULT_PORT = 8765


def _lock(value: str) -> str:
    if not HEX64.fullmatch(value):
        raise argparse.ArgumentTypeError("lock must be a 64-character hex digest")
    return value


def _run_id(value: str) -> str:
    if not HEX32.fullmatch(value):
        raise argparse.ArgumentTypeError("run id must be a 32-character hex UUID")
    return value


def add_commands(sub: SubParsers) -> None:
    """Register project subcommands on an argparse subparsers object."""
    init = sub.add_parser("init", help="create a new project with synthetic demo")
    init.add_argument("directory", type=Path)
    val = sub.add_parser("validate", help="print the JSON audit of a project")
    val.add_argument("config", nargs="?", type=Path, default=Path(DEFAULT_CONFIG))
    run = sub.add_parser("run", help="run a locked, confirmed project analysis")
    run.add_argument("config", nargs="?", type=Path, default=Path(DEFAULT_CONFIG))
    run.add_argument("--lock", type=_lock, required=True)
    run.add_argument("--confirm", action="store_true", required=True)
    run.add_argument("--rscript", type=Path)
    rep = sub.add_parser("report", help="export a saved run without refitting")
    rep.add_argument("config", nargs="?", type=Path, default=Path(DEFAULT_CONFIG))
    rep.add_argument("--output", type=Path, required=True)
    rep.add_argument("--run-id", type=_run_id)
    srv = sub.add_parser("serve", help="serve the Workbench for this project")
    srv.add_argument("config", nargs="?", type=Path, default=Path(DEFAULT_CONFIG))
    srv.add_argument("--port", type=int, default=DEFAULT_PORT)
    srv.add_argument("--rscript", type=Path)
    srv.add_argument("--archive", type=Path)
    srv.add_argument("--h5ad-dir", type=Path, help="session-wide .h5ad directory")
    imany = sub.add_parser("init-many", help="create a synthetic multi-cohort demo")
    imany.add_argument("directory", type=Path)
    amany = sub.add_parser("audit-many", help="print the JSON multi-cohort audit")
    amany.add_argument("manifest", nargs="?", type=Path, default=Path(DEFAULT_MANIFEST))
    rmany = sub.add_parser("run-many", help="run a locked, confirmed multi-cohort")
    rmany.add_argument("manifest", nargs="?", type=Path, default=Path(DEFAULT_MANIFEST))
    rmany.add_argument("--lock", type=_lock, required=True)
    rmany.add_argument("--confirm", action="store_true", required=True)
    rmany.add_argument("--output", type=Path, required=True)
    rmany.add_argument("--rscript", type=Path)


def _run_many_command(args: argparse.Namespace) -> int:
    if args.command == "init-many":
        from replicell import multi_demo

        manifest = multi_demo.init_many(args.directory)
        _emit({"manifest": Path(manifest).name, "status": "created"})
        return 0
    from replicell import multistudy

    if args.command == "audit-many":
        audit = multistudy.audit_many(args.manifest)
        _emit(audit)
        return 2 if audit.get("blockers") else 0
    if args.confirm is not True:
        raise ValueError("run-many requires --confirm")
    result = multistudy.run_many(
        args.manifest,
        protocol_sha256=args.lock,
        confirmed=True,
        output=args.output,
        rscript=args.rscript,
    )
    _emit(result)
    return 0


def _emit(obj: object) -> None:
    sys.stdout.write(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False))
    sys.stdout.write("\n")


def _check_private(path: Path, what: str) -> None:
    """Fail closed unless ``path`` is a private, owned, non-symlink directory."""
    if path.is_symlink() or not path.is_dir():
        raise ValueError(f"project {what} must be a real directory, not a symlink")
    st = path.stat()
    if st.st_mode & 0o077 or (hasattr(os, "getuid") and st.st_uid != os.getuid()):
        raise ValueError(f"project {what} must be private (mode 0700) and owned")


def _private_dir(path: Path, *, create: bool = True) -> Path:
    """Return a safe workspace; create it 0700 but never change existing modes."""
    if path.is_symlink():
        raise ValueError("project workspace must not be a symlink")
    if not path.exists():
        if not create:
            raise ValueError("project has no saved runs")
        path.mkdir(mode=0o700)
    _check_private(path, "workspace")
    runs = path / "runs"
    if runs.is_symlink() or runs.exists():
        _check_private(runs, "runs directory")
    return path


def _saved_record(workspace: Path, run_id: str | None) -> dict[str, Any]:
    from replicell.workbench.history import History, valid_record

    _private_dir(workspace, create=False)
    runs = workspace / "runs"
    if not runs.is_dir():
        raise ValueError("project has no saved runs")
    if run_id is None:
        records = History(workspace).list()
        if not records:
            raise ValueError("project has no saved runs")
        return records[0]
    path = runs / f"{run_id}.json"
    if path.is_symlink() or not path.is_file():
        raise ValueError("saved run not found")
    try:
        record = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        raise ValueError("saved run cannot be read") from None
    if not valid_record(record) or record.get("id") != run_id:
        raise ValueError("saved run failed validation")
    return record


def run_command(args: argparse.Namespace) -> int:
    """Execute a project subcommand; raise ValueError/RuntimeError on failure."""
    if args.command in ("init-many", "audit-many", "run-many"):
        return _run_many_command(args)
    from replicell import project

    if args.command == "init":
        config = project.init_project(args.directory)
        _emit({"config": config.name, "status": "created"})
        return 0
    cfg = project.load_config(args.config)
    if args.command == "validate":
        _emit(project.study_from_config(cfg).audit())
    elif args.command == "run":
        if args.confirm is not True:
            raise ValueError("run requires --confirm")
        result = project.study_from_config(cfg).run(
            protocol_sha256=args.lock,
            confirmed=True,
            rscript=args.rscript,
            workspace=_private_dir(cfg.workspace),
        )
        _emit(result.record)
    elif args.command == "report":
        from replicell.sdk import AnalysisResult

        record = _saved_record(cfg.workspace, args.run_id)
        AnalysisResult(record).export(args.output)
        _emit({"id": record["id"], "status": "exported"})
    elif args.command == "serve":
        if not 1024 <= args.port <= 65535:
            raise ValueError("--port must be between 1024 and 65535")
        from replicell.workbench.__main__ import main as serve_main

        argv = ["--workspace", str(_private_dir(cfg.workspace)), "--port"]
        argv.append(str(args.port))
        if args.rscript is not None:
            argv += ["--rscript", str(args.rscript)]
        if args.archive is not None:
            argv += ["--archive", str(args.archive)]
        if args.h5ad_dir is not None:
            argv += ["--h5ad-dir", str(args.h5ad_dir)]
        return serve_main(argv)
    return 0
