"""Fresh multi-study audit and in-memory snapshot from a YAML manifest (v0.5).

The manifest lists 2..30 ``replicell.yaml`` study configs. Every study is
loaded and audited fresh (never from prior exports); the result is a public
aggregate (no donor IDs, gene names, paths or filenames) plus the immutable
:class:`~replicell.sdk.Study` snapshots, kept only in memory.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import unicodedata
from pathlib import Path

from replicell.project import MAX_CONFIG_BYTES, ProjectError, parse_config_text
from replicell.sdk import Study
from replicell.workbench.inputs import METHOD_VERSION, _parse_donors, _parse_signature

__all__ = ["BLOCKER_CODES", "SCHEMA_DOMAIN", "snapshot", "snapshot_studies"]

SCHEMA_DOMAIN = "replicell-multi-audit-v0.5"
MANIFEST_KEYS = frozenset(
    {"version", "title", "contrast", "independence", "comparability", "studies"}
)
STUDY_KEYS = frozenset({"label", "config"})
INDEPENDENCE = ("reviewed", "unknown", "overlap")
COMPARABILITY = ("reviewed", "unknown")
MIN_STUDIES = 2
MAX_STUDIES = 30
MAX_TITLE = 100
MAX_CONTRAST = 120
MAX_CONFIG_PATH = 400
_LABEL_RE = re.compile(r"^[a-z][a-z0-9-]{0,39}$")
_URL_RE = re.compile(r"^[A-Za-z][A-Za-z0-9+.-]*:")
BLOCKER_CODES = (
    "independence_unverified",
    "declared_overlap",
    "comparability_unverified",
    "donor_id_collision",
    "duplicate_study",
    "cell_type_mismatch",
    "expected_mismatch",
    "covariates_mismatch",
    "signature_mismatch",
    "mapped_signature_mismatch",
)


def _fail(msg: str) -> None:
    raise ValueError(msg)


def _short_text(value: object, name: str, limit: int) -> str:
    if not isinstance(value, str):
        _fail(f"manifest: {name} must be text")
    text = value.strip()
    if not text or len(text) > limit or not text.isprintable():
        _fail(f"manifest: {name} must be printable text of 1..{limit} characters")
    return text


def _choice(value: object, name: str, allowed: tuple[str, ...]) -> str:
    if not isinstance(value, str) or value not in allowed:
        _fail(f"manifest: {name} must be one of {', '.join(allowed)}")
    return value


def _read_manifest(path: Path) -> dict[str, object]:
    try:
        if not path.is_file():
            _fail("manifest: not a readable file")
        with path.open("rb") as fh:
            raw = fh.read(MAX_CONFIG_BYTES + 1)
    except OSError:
        raise ValueError("manifest: not a readable file") from None
    if len(raw) > MAX_CONFIG_BYTES:
        _fail("manifest: file is too large")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError:
        raise ValueError("manifest: must be UTF-8 text") from None
    try:
        return parse_config_text(text)
    except ProjectError as exc:
        raise ValueError(f"manifest: {exc}") from None
    except Exception:  # noqa: BLE001 - never leak parser internals
        raise ValueError("manifest: could not be parsed") from None


def _config_path(root: Path, value: object, idx: int) -> Path:
    if not isinstance(value, str) or not value or len(value) > MAX_CONFIG_PATH:
        _fail(f"manifest: studies[{idx}].config must be a relative path")
    if (
        not value.isprintable()
        or "\\" in value
        or _URL_RE.match(value)
        or os.path.isabs(value)
        or value.startswith("~")
    ):
        _fail(f"manifest: studies[{idx}].config must be a relative path")
    return root / value


def _entries(data: dict[str, object], root: Path) -> list[tuple[str, Path]]:
    studies = data.get("studies")
    if not isinstance(studies, list) or not (
        MIN_STUDIES <= len(studies) <= MAX_STUDIES
    ):
        _fail(f"manifest: studies must list {MIN_STUDIES}..{MAX_STUDIES} entries")
    out: list[tuple[str, Path]] = []
    seen: set[str] = set()
    for idx, item in enumerate(studies):
        if not isinstance(item, dict) or set(item) != STUDY_KEYS:
            _fail(f"manifest: studies[{idx}] must have exactly 'label' and 'config'")
        label = _check_label(item["label"], idx, seen)
        out.append((label, _config_path(root, item["config"], idx)))
    return out


def _check_label(label: object, idx: int, seen: set[str]) -> str:
    if not isinstance(label, str) or not _LABEL_RE.match(label):
        _fail(f"manifest: studies[{idx}].label must match [a-z][a-z0-9-]{{0,39}}")
    if label in seen:
        _fail(f"manifest: studies[{idx}].label is duplicated")
    seen.add(label)
    return label


def _load(idx: int, path: Path) -> Study:
    try:
        return Study.from_yaml(path)
    except (ValueError, OSError, RuntimeError):
        raise ValueError(f"studies[{idx}]: invalid or unreadable study") from None


def _norm(donor: str) -> str:
    return unicodedata.normalize("NFKC", donor).casefold().strip()


def _digest(aggregate: dict[str, object]) -> str:
    body = {"domain": SCHEMA_DOMAIN, "aggregate": aggregate}
    canon = json.dumps(body, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(canon.encode("utf-8")).hexdigest()


def snapshot(path: str | os.PathLike[str]) -> tuple[dict[str, object], list[Study]]:
    """Load, audit and compare every study listed in a YAML manifest.

    Parameters
    ----------
    path : str or PathLike
        Manifest file; study ``config`` paths are relative to its directory.

    Returns
    -------
    tuple of (dict, list of Study)
        Public aggregate audit and the in-memory study snapshots (same order).

    Raises
    ------
    ValueError
        Invalid manifest or study inputs (message holds no paths or IDs).
    """
    if not isinstance(path, (str, os.PathLike)):
        _fail("manifest: path must be text or PathLike")
    manifest = Path(path)
    data = _read_manifest(manifest)
    if set(data) != MANIFEST_KEYS:
        _fail(f"manifest: keys must be exactly {', '.join(sorted(MANIFEST_KEYS))}")
    version = data["version"]
    if type(version) is not int or version != 1:
        _fail("manifest: version must be the integer 1")
    fields = _fields(
        data["title"], data["contrast"], data["independence"], data["comparability"]
    )
    entries = _entries(data, manifest.parent)
    loaded = [(label, _load(idx, cfg)) for idx, (label, cfg) in enumerate(entries)]
    return _build(loaded, *fields)


def _fields(
    title: object, contrast: object, independence: object, comparability: object
) -> tuple[str, str, str, str]:
    return (
        _short_text(title, "title", MAX_TITLE),
        _short_text(contrast, "contrast", MAX_CONTRAST),
        _choice(independence, "independence", INDEPENDENCE),
        _choice(comparability, "comparability", COMPARABILITY),
    )


def snapshot_studies(
    entries: list[tuple[str, Study]],
    *,
    title: object,
    contrast: object,
    independence: object,
    comparability: object,
) -> tuple[dict[str, object], list[Study]]:
    """Audit already-loaded studies exactly like :func:`snapshot` (server-side).

    Parameters
    ----------
    entries : list of (str, Study)
        Labels and in-memory studies, 2..30 entries, unique valid labels.
    title, contrast : str
        Manifest-equivalent text fields.
    independence, comparability : str
        Manifest-equivalent manual review declarations.

    Returns
    -------
    tuple of (dict, list of Study)
        Same aggregate and digest as :func:`snapshot` for the same inputs.

    Raises
    ------
    ValueError
        Invalid inputs (message holds no paths or IDs).
    """
    fields = _fields(title, contrast, independence, comparability)
    if not isinstance(entries, (list, tuple)) or not (
        MIN_STUDIES <= len(entries) <= MAX_STUDIES
    ):
        _fail(f"manifest: studies must list {MIN_STUDIES}..{MAX_STUDIES} entries")
    seen: set[str] = set()
    checked: list[tuple[str, Study]] = []
    for idx, item in enumerate(entries):
        if not isinstance(item, tuple) or len(item) != 2:
            _fail(f"manifest: studies[{idx}] must be a (label, Study) pair")
        label = _check_label(item[0], idx, seen)
        if not isinstance(item[1], Study):
            _fail(f"studies[{idx}]: invalid or unreadable study")
        checked.append((label, item[1]))
    return _build(checked, *fields)


def _build(
    entries: list[tuple[str, Study]],
    title: str,
    contrast: str,
    independence: str,
    comparability: str,
) -> tuple[dict[str, object], list[Study]]:
    studies: list[Study] = []
    rows: list[dict[str, object]] = []
    full_sets: list[frozenset[tuple[str, str]]] = []
    mapped_sets: list[frozenset[tuple[str, str]]] = []
    donor_sets: list[set[str]] = []
    for idx, (label, study) in enumerate(entries):
        try:
            audit = study.audit()
            sig = _parse_signature(study._signature)  # noqa: SLF001
            donors = _parse_donors(study._donors)[0]  # noqa: SLF001
        except ValueError:
            raise ValueError(
                f"studies[{idx}]: study inputs failed validation"
            ) from None
        missing = set(audit["missing_genes"])
        full = frozenset(sig)
        full_sets.append(full)
        mapped_sets.append(frozenset(p for p in full if p[0] not in missing))
        donor_sets.append({_norm(d) for d in donors})
        studies.append(study)
        rows.append(
            {
                "label": label,
                "protocol_sha256": audit["protocol_sha256"],
                "n_case": audit["n_case"],
                "n_control": audit["n_control"],
                "cell_type": audit["cell_type"],
                "expected": audit["expected"],
                "covariates": list(audit["covariates"]),
                "n_up": audit["n_up"],
                "n_down": audit["n_down"],
                "signature_total": audit["signature_total"],
                "warnings": list(audit["warnings"]),
            }
        )

    found: set[str] = set()
    if independence == "unknown":
        found.add("independence_unverified")
    if independence == "overlap":
        found.add("declared_overlap")
    if comparability == "unknown":
        found.add("comparability_unverified")
    first = rows[0]
    for i, row in enumerate(rows):
        for key, code in (
            ("cell_type", "cell_type_mismatch"),
            ("expected", "expected_mismatch"),
            ("covariates", "covariates_mismatch"),
        ):
            if row[key] != first[key]:
                found.add(code)
        if full_sets[i] != full_sets[0]:
            found.add("signature_mismatch")
        if mapped_sets[i] != mapped_sets[0]:
            found.add("mapped_signature_mismatch")
        for j in range(i):
            if row["protocol_sha256"] == rows[j]["protocol_sha256"]:
                found.add("duplicate_study")
            if donor_sets[i] & donor_sets[j]:
                found.add("donor_id_collision")
    blockers = [c for c in BLOCKER_CODES if c in found]

    aggregate: dict[str, object] = {
        "version": 1,
        "method_version": METHOD_VERSION,
        "title": title,
        "contrast": contrast,
        "independence": independence,
        "comparability": comparability,
        "studies": rows,
        "blockers": blockers,
    }
    aggregate["protocol_sha256"] = _digest(aggregate)
    return aggregate, studies
