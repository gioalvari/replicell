"""Serve the local workbench on loopback: ``python -m replicell.workbench``."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

from replicell import runtime

CHECKOUT = runtime.checkout_root()
REPO = CHECKOUT  # backwards-compatible alias; None when installed
HOST = "127.0.0.1"
CONTAINER_BIND = "0.0.0.0"  # noqa: S104 - opt-in, for Docker
PRIVATE_HOME = Path.home() / ".local" / "share" / "replicell" / "workbench"


def _defaults() -> dict[str, Path | None]:
    """Return launcher defaults for a source checkout or an installed wheel."""
    if CHECKOUT is not None:
        return {
            "workspace": CHECKOUT.parent / "replicell-data" / "workbench-v02",
            "rscript": None,
            "archive": CHECKOUT.parent / "Replicell-four",
            "static": CHECKOUT / "workbench" / "dist",
        }
    return {
        "workspace": PRIVATE_HOME,
        "rscript": None,
        "archive": PRIVATE_HOME / "archive",
        "static": None,
    }


def _parser() -> argparse.ArgumentParser:
    defaults = _defaults()
    parser = argparse.ArgumentParser(
        prog="python -m replicell.workbench",
        description="Serve the Replicell research workbench on http://127.0.0.1 "
        "(loopback only). Open the printed address in a browser.",
    )
    parser.add_argument("--port", type=int, default=8765, help="default 8765")
    parser.add_argument(
        "--bind",
        choices=(HOST, CONTAINER_BIND),
        default=HOST,
        help=f"{CONTAINER_BIND} is for containers only: publish the port on "
        "127.0.0.1. Requests must still use a local host name",
    )
    parser.add_argument(
        "--workspace",
        type=Path,
        default=defaults["workspace"],
        help="private run history directory, outside the checkout",
    )
    parser.add_argument(
        "--rscript",
        type=Path,
        default=defaults["rscript"],
        help="Rscript path; default $REPLICELL_RSCRIPT, then the checkout's "
        "../replicell-r env, then PATH",
    )
    parser.add_argument(
        "--archive",
        type=Path,
        default=defaults["archive"],
        help="directory with Replicell.html and T2D.html",
    )
    parser.add_argument(
        "--static",
        type=Path,
        default=defaults["static"],
        help="built front-end directory",
    )
    parser.add_argument(
        "--h5ad-dir",
        type=Path,
        default=None,
        help="optional existing directory (not a symlink) whose .h5ad files are "
        "offered to every browser project in this session; not walked recursively",
    )
    return parser


def validate_h5ad_dir(path: Path) -> Path:
    """Return the absolute ``--h5ad-dir`` after checking it is a real directory.

    Parameters
    ----------
    path : Path
        Directory given on the command line.

    Returns
    -------
    Path
        Absolute, resolved directory path.

    Raises
    ------
    SystemExit
        If the path is a symlink, missing, or not a directory.
    """
    expanded = path.expanduser()
    if expanded.is_symlink():
        raise SystemExit("--h5ad-dir must not be a symlink")
    if not expanded.is_dir():
        raise SystemExit("--h5ad-dir must be an existing directory")
    return expanded.resolve(strict=True)


def main(argv: list[str] | None = None) -> int:
    """Parse arguments and serve until interrupted."""
    args = _parser().parse_args(argv)
    if not 1024 <= args.port <= 65535:
        raise SystemExit("--port must be between 1024 and 65535")
    workspace = args.workspace.resolve()
    if CHECKOUT is not None and workspace.is_relative_to(CHECKOUT):
        raise SystemExit("--workspace must be outside the source checkout")
    rscript = args.rscript
    if rscript is None:
        try:
            rscript = runtime.resolve_rscript()
        except ValueError as exc:
            raise SystemExit(str(exc)) from None
        except RuntimeError as exc:
            if CHECKOUT is None:
                raise SystemExit(str(exc)) from None
            # Checkout without R: still serve; the UI reports the engine unready.
            rscript = CHECKOUT.parent / "replicell-r" / "env" / "bin" / "Rscript"
    static = args.static if args.static is not None else runtime.static_dir()
    if not (static / "index.html").is_file():
        raise SystemExit(
            "the browser app is not built; run: "
            "(cd workbench && npm ci && npm run build)"
        )
    h5ad_dir = validate_h5ad_dir(args.h5ad_dir) if args.h5ad_dir is not None else None
    import uvicorn

    from replicell.workbench.api import create_app

    if h5ad_dir is None:
        app = create_app(
            workspace=workspace,
            rscript=rscript,
            archive=args.archive,
            static=static,
        )
    else:
        app = create_app(
            workspace=workspace,
            rscript=rscript,
            archive=args.archive,
            static=static,
            h5ad_dir=h5ad_dir,
        )
    logging.basicConfig(level=logging.WARNING)
    print(f"Replicell workbench: http://{HOST}:{args.port}/")  # noqa: T201
    uvicorn.run(
        app,
        host=args.bind,
        port=args.port,
        access_log=False,
        log_level="warning",
        server_header=False,
        proxy_headers=False,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
