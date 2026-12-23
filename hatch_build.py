"""Ship the built browser app in wheels; development installs do not need it."""

from pathlib import Path
from typing import Any

from hatchling.builders.hooks.plugin.interface import BuildHookInterface


class WorkbenchHook(BuildHookInterface):
    """Add ``workbench/dist`` to regular wheels, and fail if it is missing."""

    def initialize(self, version: str, build_data: dict[str, Any]) -> None:
        """Skip editable builds, which read the checkout directly."""
        if version == "editable":
            return
        if not (Path(self.root) / "workbench/dist/index.html").is_file():
            raise FileNotFoundError(
                "build the browser app first: cd workbench && npm ci && npm run build"
            )
        build_data["force_include"]["workbench/dist"] = "replicell/_static"
