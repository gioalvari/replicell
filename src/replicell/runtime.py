"""Locate the R interpreter and bundled resources for checkout or wheel installs.

In a source checkout the canonical files are used directly: ``workbench/dist``
for the UI, ``stats`` for the R scripts. An installed wheel carries copies under
``replicell/_static`` and ``replicell/_stats``. Lookups are relative to this
module, never to a hard-coded ``site-packages`` location.
"""

from __future__ import annotations

import os
import shutil
from importlib import resources
from pathlib import Path

ENV_RSCRIPT = "REPLICELL_RSCRIPT"
_PACKAGE_DIR = Path(__file__).resolve().parent
_CANDIDATE_ROOT = _PACKAGE_DIR.parents[1]


def checkout_root() -> Path | None:
    """Return the source checkout root, or ``None`` for an installed package.

    Returns
    -------
    Path or None
        Repository root when this module runs from ``<root>/src/replicell``.
    """
    root = _CANDIDATE_ROOT
    markers = (
        root / "pyproject.toml",
        root / "stats" / "workbench.R",
        root / "src" / "replicell" / "runtime.py",
    )
    if all(m.is_file() for m in markers):
        return root
    return None


def _bundled(name: str) -> Path:
    path = Path(str(resources.files("replicell").joinpath(name)))
    if not path.is_dir():
        raise RuntimeError(f"bundled resource '{name}' is missing from the install")
    return path


def static_dir() -> Path:
    """Return the built Workbench front-end directory.

    Returns
    -------
    Path
        ``workbench/dist`` in a checkout, ``replicell/_static`` when installed.
    """
    root = checkout_root()
    if root is not None:
        return root / "workbench" / "dist"
    return _bundled("_static")


def stats_dir() -> Path:
    """Return the directory holding ``workbench.R`` and ``R/score.R``.

    Returns
    -------
    Path
        ``stats`` in a checkout, ``replicell/_stats`` when installed.
    """
    root = checkout_root()
    if root is not None:
        return root / "stats"
    return _bundled("_stats")


def demo_dir() -> Path:
    """Return the directory with the synthetic demonstration inputs.

    Returns
    -------
    Path
        ``workbench/public/demo`` in a checkout, where the browser app may not
        be built yet; ``demo`` under :func:`static_dir` when installed.
    """
    root = checkout_root()
    if root is not None:
        return root / "workbench" / "public" / "demo"
    return static_dir() / "demo"


def _usable(path: Path) -> Path | None:
    try:
        exe = path.resolve(strict=True)
    except (OSError, RuntimeError):
        return None
    if exe.is_file() and os.access(exe, os.X_OK):
        return exe
    return None


def _explicit(value: str | os.PathLike[str], source: str) -> Path:
    text = os.fspath(value)
    if not text.strip():
        raise ValueError(f"{source} is empty")
    if os.sep in text or (os.altsep and os.altsep in text):
        found = _usable(Path(text).expanduser())
    else:
        hit = shutil.which(text)
        found = _usable(Path(hit)) if hit else None
    if found is None:
        raise ValueError(f"{source} is not an executable Rscript")
    return found


def resolve_rscript(value: str | os.PathLike[str] | None = None) -> Path:
    """Resolve the ``Rscript`` executable.

    Order: explicit ``value``, ``$REPLICELL_RSCRIPT``, the checkout sibling
    ``../replicell-r/env/bin/Rscript`` (source checkout only), then ``PATH``.
    An invalid explicit value or environment variable is an error, with no
    fallback to later sources.

    Parameters
    ----------
    value : str or PathLike, optional
        Path to, or command name of, ``Rscript``.

    Returns
    -------
    Path
        Resolved absolute path of an executable file.

    Raises
    ------
    ValueError
        If an explicit value or the environment variable is not executable.
    RuntimeError
        If no Rscript is found.
    """
    if value is not None:
        return _explicit(value, "explicit Rscript")
    env = os.environ.get(ENV_RSCRIPT)
    if env is not None:
        return _explicit(env, ENV_RSCRIPT)
    root = checkout_root()
    if root is not None:
        sibling = _usable(root.parent / "replicell-r" / "env" / "bin" / "Rscript")
        if sibling is not None:
            return sibling
    hit = shutil.which("Rscript")
    found = _usable(Path(hit)) if hit else None
    if found is None:
        raise RuntimeError(
            f"Rscript not found; pass an explicit path or set {ENV_RSCRIPT}"
        )
    return found
