"""Browser subprojects of a workbench workspace (see docs/portable-contract.md).

Projects are private child directories ``<workspace>/projects/<slug>``; a slug
is never a path. Symlinks and anything resolving outside the root are refused.
"""

from __future__ import annotations

import os
import re
import threading
from pathlib import Path

from replicell.workbench.history import History

SLUG = re.compile(r"^[a-z][a-z0-9-]{0,39}$")
RESERVED = frozenset({"default"})


class ProjectError(Exception):
    """Project selection or creation failure with an HTTP-like status."""

    def __init__(self, status: int, detail: str) -> None:
        super().__init__(detail)
        self.status = status
        self.detail = detail


def valid_slug(name: object) -> bool:
    """Return ``True`` for a non-reserved project slug."""
    return isinstance(name, str) and bool(SLUG.match(name)) and name not in RESERVED


class Projects:
    """Registry of named subprojects under ``workspace/projects``.

    Parameters
    ----------
    workspace : Path
        Private workbench workspace (the default history lives there).
    """

    def __init__(self, workspace: Path) -> None:
        self.root = workspace / "projects"
        self._lock = threading.Lock()

    def _root(self, create: bool) -> Path | None:
        if self.root.is_symlink():
            raise ProjectError(400, "The projects folder is not a plain directory.")
        if not self.root.exists():
            if not create:
                return None
            self.root.mkdir(mode=0o700)
        if not self.root.is_dir():
            raise ProjectError(400, "The projects folder is not a plain directory.")
        self.root.chmod(0o700)
        return self.root.resolve(strict=True)

    @staticmethod
    def _plain(path: Path, base: Path) -> bool:
        if path.is_symlink() or not path.is_dir():
            return False
        runs = path / "runs"
        if runs.is_symlink() or (runs.exists() and not runs.is_dir()):
            return False
        return path.resolve(strict=True).parent == base

    def list(self) -> list[str]:
        """Return sorted names of valid existing projects (excluding default)."""
        base = self._root(create=False)
        if base is None:
            return []
        return sorted(
            p.name
            for p in base.iterdir()
            if valid_slug(p.name) and self._plain(p, base)
        )

    def create(self, name: object) -> str:
        """Create a new empty project; 409 if it already exists."""
        if not valid_slug(name):
            raise ProjectError(400, "Project names: a-z, 0-9, '-', 1-40 characters.")
        with self._lock:
            base = self._root(create=True)
            assert base is not None  # noqa: S101 - create=True always returns
            try:
                os.mkdir(base / str(name), 0o700)
            except FileExistsError:
                raise ProjectError(409, "A project with that name exists.") from None
        return str(name)

    def history(self, name: str | None, default: History) -> History:
        """Resolve a selection header to its history (``None`` = default)."""
        if name is None:
            return default
        if not valid_slug(name):
            raise ProjectError(400, "Invalid project selection.")
        base = self._root(create=False)
        path = None if base is None else base / name
        if path is None or not path.exists() and not path.is_symlink():
            raise ProjectError(404, "Unknown project. Reload the project list.")
        if not self._plain(path, base):  # type: ignore[arg-type]
            raise ProjectError(400, "Invalid project selection.")
        return History(path)
