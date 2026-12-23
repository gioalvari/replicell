"""Strict ``replicell.yaml`` project configuration (schema version 1).

The loader accepts only plain mappings, sequences and scalars: no anchors,
aliases, merge keys, explicit tags, duplicate or unknown keys. Paths are
resolved relative to the configuration file, never the process cwd. Error
messages never contain paths or raw data values.
"""

from __future__ import annotations

import os
import shutil
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from replicell.sdk import Study

CONFIG_NAME = "replicell.yaml"
WORKSPACE_NAME = ".replicell"
MAX_CONFIG_BYTES = 64 * 1024
MAX_DEPTH = 4
MAX_TEXT = 200
MAX_COVARIATES = 50
DIR_MODE = 0o700
FILE_MODE = 0o600
DEMO_FILES: tuple[str, ...] = ("counts.tsv", "donors.tsv", "signature.tsv")

TOP_KEYS = frozenset({"version", "title", "cell_type", "expected", "signature", "data"})
FILE_KEYS = frozenset({"counts", "donors"})
H5AD_REQUIRED = frozenset(
    {"h5ad", "layer", "donor", "group", "cell_type_key", "case", "control"}
)
H5AD_OPTIONAL = frozenset({"covariates", "gene_key"})
EXPECTED_VALUES = frozenset({"positive", "negative"})

DEMO_YAML = """\
version: 1
title: Synthetic demonstration
cell_type: Synthetic cell type
expected: positive
signature: signature.tsv
data:
  counts: counts.tsv
  donors: donors.tsv
"""
GITIGNORE = """\
# Local private data and results: never commit.
*.tsv
*.csv
*.h5ad
.replicell/
"""


class ProjectError(ValueError):
    """Invalid project or configuration; message is safe to show."""


@dataclass(frozen=True)
class ProjectConfig:
    """Validated project configuration with absolute input paths."""

    config: Path
    title: str
    cell_type: str
    expected: str
    signature: Path
    counts: Path | None = None
    donors: Path | None = None
    h5ad: Path | None = None
    anndata: dict[str, Any] = field(default_factory=dict)

    @property
    def root(self) -> Path:
        """Directory containing the configuration file."""
        return self.config.parent

    @property
    def workspace(self) -> Path:
        """Private project history directory ``<root>/.replicell``."""
        return self.root / WORKSPACE_NAME


# ---------------------------------------------------------------- YAML parsing


def _check_events(text: str) -> None:
    import yaml

    for event in yaml.parse(text, Loader=yaml.SafeLoader):
        if isinstance(event, yaml.AliasEvent):
            raise ProjectError("configuration must not use YAML aliases")
        if getattr(event, "anchor", None) is not None:
            raise ProjectError("configuration must not use YAML anchors")
        if isinstance(event, yaml.ScalarEvent) and event.tag is not None:
            raise ProjectError("configuration must not use YAML tags")
        if isinstance(event, yaml.CollectionStartEvent) and not event.implicit:
            raise ProjectError("configuration must not use YAML tags")


def _to_python(node: object, depth: int = 0) -> object:
    import yaml

    if depth > MAX_DEPTH:
        raise ProjectError("configuration is nested too deeply")
    if isinstance(node, yaml.MappingNode):
        out: dict[str, Any] = {}
        for key_node, value_node in node.value:
            if not isinstance(key_node, yaml.ScalarNode) or key_node.tag != (
                "tag:yaml.org,2002:str"
            ):
                raise ProjectError("configuration keys must be plain strings")
            key = key_node.value
            if key == "<<" or key_node.tag == "tag:yaml.org,2002:merge":
                raise ProjectError("configuration must not use merge keys")
            if key in out:
                raise ProjectError("configuration has a duplicate key")
            out[key] = _to_python(value_node, depth + 1)
        return out
    if isinstance(node, yaml.SequenceNode):
        return [_to_python(item, depth + 1) for item in node.value]
    if isinstance(node, yaml.ScalarNode):
        tag = node.tag
        if tag == "tag:yaml.org,2002:str":
            return node.value
        if tag == "tag:yaml.org,2002:int":
            try:
                return int(node.value, 10)
            except ValueError:
                raise ProjectError("configuration has an invalid integer") from None
        raise ProjectError("configuration has an unsupported value type")
    raise ProjectError("configuration has an unsupported structure")


def parse_config_text(text: str) -> dict[str, Any]:
    """Parse configuration text into plain Python values (no validation)."""
    try:
        import yaml
    except ImportError:
        raise ProjectError("PyYAML is required for project configuration") from None
    if len(text.encode("utf-8")) > MAX_CONFIG_BYTES:
        raise ProjectError("configuration file is too large")
    try:
        _check_events(text)
        nodes = list(yaml.compose_all(text, Loader=yaml.SafeLoader))
    except yaml.YAMLError:
        raise ProjectError("configuration is not valid YAML") from None
    if len(nodes) != 1 or nodes[0] is None:
        raise ProjectError("configuration must be a single YAML document")
    data = _to_python(nodes[0])
    if not isinstance(data, dict):
        raise ProjectError("configuration must be a mapping")
    return data


# ------------------------------------------------------------------ validation


def _text(value: object, name: str) -> str:
    if (
        not isinstance(value, str)
        or not value.strip()
        or len(value) > MAX_TEXT
        or any(ord(c) < 32 or ord(c) == 127 for c in value)
    ):
        raise ProjectError(f"'{name}' must be a short non-empty text")
    return value


def _input_path(root: Path, value: object, name: str) -> Path:
    raw = _text(value, name)
    if "\x00" in raw:
        raise ProjectError(f"'{name}' is not a valid path")
    path = Path(raw).expanduser()
    if not path.is_absolute():
        path = root / path
    if not path.is_file():
        raise ProjectError(f"input '{name}' is missing or not a regular file")
    return path


def validate_config(data: dict[str, Any], config: Path) -> ProjectConfig:
    """Validate parsed configuration against schema version 1."""
    keys = set(data)
    if keys - TOP_KEYS:
        raise ProjectError("configuration has unknown keys")
    if keys != TOP_KEYS:
        raise ProjectError("configuration is missing required keys")
    version = data["version"]
    if type(version) is not int or version != 1:
        raise ProjectError("'version' must be 1")
    expected = data["expected"]
    if expected not in EXPECTED_VALUES:
        raise ProjectError("'expected' must be positive or negative")
    root = config.parent
    common = {
        "config": config,
        "title": _text(data["title"], "title"),
        "cell_type": _text(data["cell_type"], "cell_type"),
        "expected": expected,
        "signature": _input_path(root, data["signature"], "signature"),
    }
    block = data["data"]
    if not isinstance(block, dict):
        raise ProjectError("'data' must be a mapping")
    dkeys = set(block)
    if "h5ad" in dkeys:
        if dkeys - H5AD_REQUIRED - H5AD_OPTIONAL:
            raise ProjectError("'data' has unknown keys")
        if not dkeys >= H5AD_REQUIRED:
            raise ProjectError("'data' is missing required h5ad keys")
        options: dict[str, Any] = {
            k: _text(block[k], k) for k in sorted(H5AD_REQUIRED - {"h5ad"})
        }
        covariates = block.get("covariates", [])
        if not isinstance(covariates, list) or len(covariates) > MAX_COVARIATES:
            raise ProjectError("'covariates' must be a list of names")
        names = tuple(_text(c, "covariates") for c in covariates)
        if len(set(names)) != len(names):
            raise ProjectError("'covariates' has duplicates")
        options["covariates"] = names
        gene_key = block.get("gene_key")
        options["gene_key"] = None if gene_key is None else _text(gene_key, "gene_key")
        if options["case"] == options["control"]:
            raise ProjectError("'case' and 'control' must differ")
        return ProjectConfig(
            **common,
            h5ad=_input_path(root, block["h5ad"], "h5ad"),
            anndata=options,
        )
    if dkeys - FILE_KEYS:
        raise ProjectError("'data' has unknown keys")
    if dkeys != FILE_KEYS:
        raise ProjectError("'data' needs counts and donors, or h5ad")
    return ProjectConfig(
        **common,
        counts=_input_path(root, block["counts"], "counts"),
        donors=_input_path(root, block["donors"], "donors"),
    )


def load_config(path: str | os.PathLike[str] = CONFIG_NAME) -> ProjectConfig:
    """Read and validate a project configuration file.

    Parameters
    ----------
    path : str or PathLike
        Configuration file; relative paths inside it resolve against its
        directory.

    Returns
    -------
    ProjectConfig
        Validated configuration with absolute input paths.

    Raises
    ------
    ProjectError
        On any invalid file or schema violation (safe message).
    """
    config = Path(path).expanduser().absolute()
    if config.is_symlink() or not config.is_file():
        raise ProjectError("configuration file is missing or not a regular file")
    try:
        if config.stat().st_size > MAX_CONFIG_BYTES:
            raise ProjectError("configuration file is too large")
        text = config.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError):
        raise ProjectError("configuration file cannot be read") from None
    return validate_config(parse_config_text(text), config)


def study_from_config(cfg: ProjectConfig) -> Study:
    """Build an SDK ``Study`` from a validated configuration."""
    from replicell.sdk import Signature, Study

    if cfg.h5ad is not None:
        return Study.from_anndata(
            cfg.h5ad,
            signature=Signature.from_file(cfg.signature),
            title=cfg.title,
            cell_type=cfg.cell_type,
            expected=cfg.expected,
            **cfg.anndata,
        )
    return Study.from_files(
        counts=cfg.counts,
        donors=cfg.donors,
        signature=cfg.signature,
        title=cfg.title,
        cell_type=cfg.cell_type,
        expected=cfg.expected,
    )


def load_study(path: str | os.PathLike[str] = CONFIG_NAME) -> Study:
    """Load a configuration file and return the corresponding ``Study``."""
    return study_from_config(load_config(path))


# ------------------------------------------------------------------------ init


def init_project(directory: str | os.PathLike[str]) -> Path:
    """Create a new private project with the synthetic demo inputs.

    Parameters
    ----------
    directory : str or PathLike
        New directory; must not exist, its parent must.

    Returns
    -------
    Path
        The configuration file of the new project.
    """
    target = Path(directory).expanduser().absolute()
    if target.exists() or target.is_symlink():
        raise ProjectError("project directory already exists")
    if not target.parent.is_dir():
        raise ProjectError("project parent directory does not exist")
    from replicell import runtime

    demo = Path(runtime.demo_dir())
    sources = [demo / name for name in DEMO_FILES]
    if any(p.is_symlink() or not p.is_file() for p in sources):
        raise ProjectError("demo inputs are not available")
    staging = Path(tempfile.mkdtemp(prefix=".replicell-init-", dir=target.parent))
    try:
        os.chmod(staging, DIR_MODE)
        files = {
            name: src.read_bytes()
            for name, src in zip(DEMO_FILES, sources, strict=True)
        }
        files[CONFIG_NAME] = DEMO_YAML.encode()
        files[".gitignore"] = GITIGNORE.encode()
        for name, content in files.items():
            fd = os.open(
                staging / name, os.O_WRONLY | os.O_CREAT | os.O_EXCL, FILE_MODE
            )
            with os.fdopen(fd, "wb") as handle:
                handle.write(content)
        if target.exists() or target.is_symlink():
            raise ProjectError("project directory already exists")
        os.rename(staging, target)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    return target / CONFIG_NAME
