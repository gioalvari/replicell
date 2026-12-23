"""H5AD audit/run flow for the Workbench v0.6 (see ``docs/h5ad-contract.md``).

Pure, synchronous and cache-free: every call rebuilds the studies from the
read-only catalog. Errors never carry paths, file ids or data values.
"""

from __future__ import annotations

import csv
import hashlib
import hmac
import io
import json
import math
import re
import tempfile
from pathlib import Path
from typing import Any

from replicell.workbench.diagnostics import flat_fields

__all__ = ["FlowError", "StaleLock", "execute"]

DOMAIN = "replicell-h5ad-flow-v0.6"
BASE_KEYS = frozenset(
    {
        "title",
        "contrast",
        "expected",
        "cell_type",
        "design",
        "signature",
        "independence",
        "comparability",
        "studies",
    }
)
OPTIONAL_KEYS = frozenset({"independence", "comparability"})
RUN_KEYS = frozenset({"confirmed", "protocol_sha256"})
STUDY_KEYS = frozenset(
    {
        "id",
        "label",
        "layer",
        "gene_key",
        "donor",
        "group",
        "case",
        "control",
        "cell_type_key",
        "covariates",
    }
)
INDEPENDENCE = ("reviewed", "unknown", "overlap")
COMPARABILITY = ("reviewed", "unknown")
EXPECTED = ("positive", "negative")
DESIGNS = ("independent", "paired")
MAX_TITLE = 100
MAX_CONTRAST = 120
MAX_CELL_TYPE = 100
MAX_FIELD = 200
MAX_ID = 200
MAX_SIGNATURE = 1_000_000
MAX_COVARIATES = 20
MAX_STUDIES = 30
MIN_PAIRS = 6
MAX_PAIRS = 100
MAX_FOOTPRINT = 256 * 1024 * 1024
_LABEL_RE = re.compile(r"^[a-z][a-z0-9-]{0,39}$")
_SHA_RE = re.compile(r"^[0-9a-f]{64}$")
PAIRED_NUMERIC = (
    "n_pairs",
    "estimate",
    "se",
    "ci_low",
    "ci_high",
    "df",
    "p_value",
    "sign_p_value",
    "loo_min",
    "loo_max",
    "loo_flips",
)
PAIRED_FIT_KEYS = frozenset(
    {*PAIRED_NUMERIC, "verdict", "r_version", "edger_version", "diagnostics"}
)


class StaleLock(ValueError):  # noqa: N818 - name fixed by the API contract
    """The submitted digest no longer matches the rebuilt request audit."""


class FlowError(ValueError):
    """Rejected request whose fixed message is safe to show to the user."""


# Exact collaborator messages that carry no data, mapped to user guidance.
# Anything not listed here stays generic.
_HINTS = {
    "group: selected cells contain an undeclared level": "the selected cell "
    "type contains a group other than case and control (or missing values). "
    "Save a copy of the file with only the two groups",
    "group: both case and control must be present among selected cells": "case "
    "and control were not both found. Check their exact spelling",
    "cell_type: no cells of the requested type": "no cells match the cell type. "
    "Check its exact spelling and the cell-type key",
    "counts: values must be whole raw counts (not normalized)": "the chosen "
    "layer is not raw counts. Choose another layer",
    "counts: values must be nonnegative": "the chosen layer has negative values. "
    "Choose the raw count layer",
    "covariates: values must be numeric": "covariates must be numeric columns. "
    "Recode text such as sex as 0/1",
    "covariates: values must be finite and present": "a covariate has missing values",
    "covariates: value is inconsistent within a donor": "a covariate changes "
    "within a donor. Use donor-level columns only",
    "donor: group label is inconsistent within a donor": "a donor appears in both "
    "groups. Use the paired design or check the donor key",
    "genes: duplicate gene names": "gene identifiers are duplicated. Choose "
    "another gene identifier column",
    "obs: missing donor or group among selected cells": "donor or group is "
    "missing for some selected cells",
    "obs names: duplicate cell names": "cell names are duplicated",
    "paired: every donor needs both case and control cells": "every donor needs "
    "cells in both conditions",
    "paired: number of complete donors must be between 6 and 100": "the paired "
    "design needs 6 to 100 complete donors",
    "signature: both 'up' and 'down' arms need at least one gene in counts": "too "
    "few signature genes were found. Check that the signature and the gene "
    "identifier column use the same IDs, with both up and down genes",
    "layer: dense matrix too large; store counts as sparse": "the dense matrix is "
    "too large. Store the counts as a sparse layer",
}


def _fail(msg: str) -> FlowError:
    return FlowError(msg)


def _text(value: object, name: str, limit: int) -> str:
    if not isinstance(value, str):
        raise _fail(f"{name} must be text")
    text = value.strip()
    if not text or len(text) > limit or not text.isprintable() or text != value:
        raise _fail(f"{name} must be 1..{limit} printable characters")
    return text


def _choice(value: object, name: str, allowed: tuple[str, ...]) -> str:
    if not isinstance(value, str) or value not in allowed:
        raise _fail(f"{name} must be one of {', '.join(allowed)}")
    return value


def _check_keys(
    obj: object, required: frozenset[str], optional: frozenset[str], name: str
) -> dict[str, Any]:
    if not isinstance(obj, dict):
        raise _fail(f"{name} must be an object")
    keys = set(obj)
    if not all(isinstance(k, str) for k in keys):
        raise _fail(f"{name}: invalid keys")
    if keys - required - optional or (required - optional) - keys:
        raise _fail(f"{name}: unexpected or missing keys")
    return obj


def _study_spec(raw: object, idx: int, paired: bool) -> dict[str, Any]:
    name = f"studies[{idx}]"
    obj = _check_keys(raw, STUDY_KEYS, frozenset(), name)
    spec: dict[str, Any] = {
        "id": _text(obj["id"], f"{name}.id", MAX_ID),
        "layer": _text(obj["layer"], f"{name}.layer", MAX_FIELD),
        "donor": _text(obj["donor"], f"{name}.donor", MAX_FIELD),
        "group": _text(obj["group"], f"{name}.group", MAX_FIELD),
        "case": _text(obj["case"], f"{name}.case", MAX_FIELD),
        "control": _text(obj["control"], f"{name}.control", MAX_FIELD),
        "cell_type_key": _text(
            obj["cell_type_key"], f"{name}.cell_type_key", MAX_FIELD
        ),
    }
    label = obj["label"]
    if not isinstance(label, str) or not _LABEL_RE.match(label):
        raise _fail(f"{name}.label must match [a-z][a-z0-9-]{{0,39}}")
    spec["label"] = label
    gene_key = obj["gene_key"]
    spec["gene_key"] = (
        None if gene_key is None else _text(gene_key, f"{name}.gene_key", MAX_FIELD)
    )
    if spec["case"] == spec["control"]:
        raise _fail(f"{name}: case and control must differ")
    covs = obj["covariates"]
    if not isinstance(covs, list) or len(covs) > MAX_COVARIATES:
        raise _fail(f"{name}.covariates must list at most {MAX_COVARIATES} keys")
    covariates = [_text(c, f"{name}.covariates", MAX_FIELD) for c in covs]
    if len(set(covariates)) != len(covariates):
        raise _fail(f"{name}.covariates must be distinct")
    reserved = {spec["donor"], spec["group"], spec["cell_type_key"]}
    if reserved & set(covariates) or len(reserved) != 3:
        raise _fail(f"{name}: donor, group, cell type and covariates must differ")
    if paired and covariates:
        raise _fail(f"{name}: paired design takes no covariates")
    spec["covariates"] = covariates
    return spec


def _validate(body: object, run: bool) -> dict[str, Any]:
    optional = OPTIONAL_KEYS
    required = BASE_KEYS | (RUN_KEYS if run else frozenset())
    obj = _check_keys(body, required, optional, "request")
    req: dict[str, Any] = {
        "title": _text(obj["title"], "title", MAX_TITLE),
        "contrast": _text(obj["contrast"], "contrast", MAX_CONTRAST),
        "expected": _choice(obj["expected"], "expected", EXPECTED),
        "cell_type": _text(obj["cell_type"], "cell_type", MAX_CELL_TYPE),
        "design": _choice(obj["design"], "design", DESIGNS),
        "independence": _choice(
            obj.get("independence", "unknown"), "independence", INDEPENDENCE
        ),
        "comparability": _choice(
            obj.get("comparability", "unknown"), "comparability", COMPARABILITY
        ),
    }
    sig = obj["signature"]
    if (
        not isinstance(sig, str)
        or not sig.strip()
        or len(sig) > MAX_SIGNATURE
        or "\x00" in sig
    ):
        raise _fail(f"signature must be 1..{MAX_SIGNATURE} characters of text")
    req["signature"] = sig
    studies = obj["studies"]
    paired = req["design"] == "paired"
    limit = 1 if paired else MAX_STUDIES
    if not isinstance(studies, list) or not 1 <= len(studies) <= limit:
        raise _fail(f"studies must list 1..{limit} files")
    specs = [_study_spec(s, i, paired) for i, s in enumerate(studies)]
    if len({s["id"] for s in specs}) != len(specs):
        raise _fail("studies: each file may be selected once")
    if len({s["label"] for s in specs}) != len(specs):
        raise _fail("studies: labels must be unique")
    req["studies"] = specs
    if run:
        if obj["confirmed"] is not True:
            raise _fail("run requires explicit confirmation")
        digest = obj["protocol_sha256"]
        if not isinstance(digest, str) or not _SHA_RE.match(digest):
            raise _fail("protocol_sha256: run the audit first")
        req["_digest"] = digest
    return req


def _canonical(req: dict[str, Any]) -> dict[str, Any]:
    return {k: v for k, v in req.items() if not k.startswith("_")}


def _outer_digest(req: dict[str, Any], project: str, inner: str) -> str:
    payload = {
        "domain": DOMAIN,
        "project": project,
        "request": _canonical(req),
        "inner_protocol_sha256": inner,
    }
    blob = json.dumps(
        payload,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=True,
        allow_nan=False,
    )
    return hashlib.sha256(blob.encode("ascii")).hexdigest()


def _footprint(study: object) -> int:
    total = 0
    for attr in ("_counts", "_donors"):
        value = getattr(study, attr, "")
        total += len(value) if isinstance(value, str) else 0
    return total


def _load(catalog: Any, req: dict[str, Any]) -> list[Any]:  # noqa: ANN401
    from replicell.workbench.h5study import build_study

    paired = req["design"] == "paired"
    loaded: list[Any] = []
    used = 0
    for idx, spec in enumerate(req["studies"]):
        try:
            with catalog.open_file(spec["id"]) as stream:
                study = build_study(
                    stream,
                    title=req["title"],
                    signature=req["signature"],
                    expected=req["expected"],
                    cell_type=req["cell_type"],
                    spec=dict(spec, covariates=list(spec["covariates"])),
                    paired=paired,
                )
        except (ValueError, KeyError, TypeError, OSError) as exc:
            hint = _HINTS.get(str(exc))
            if hint is not None:
                raise _fail(f"Study {idx + 1}: {hint}.") from None
            raise _fail(f"studies[{idx}]: file or settings failed validation") from None
        except Exception:  # noqa: BLE001 - fail closed without details
            raise _fail(f"studies[{idx}]: file could not be read") from None
        used += _footprint(study)
        if used > MAX_FOOTPRINT:
            raise _fail("selected studies exceed the pseudobulk size limit")
        loaded.append(study)
    return loaded


def _declared_blockers(req: dict[str, Any]) -> list[str]:
    found: list[str] = []
    if req["independence"] == "unknown":
        found.append("independence_unverified")
    if req["independence"] == "overlap":
        found.append("declared_overlap")
    if req["comparability"] == "unknown":
        found.append("comparability_unverified")
    return found


def _merge(*groups: object) -> list[str]:
    out: list[str] = []
    for group in groups:
        if isinstance(group, (list, tuple)):
            for code in group:
                if isinstance(code, str) and code not in out:
                    out.append(code)
    return out


def _row(
    label: str, audit: dict[str, Any], n_case: object = None, n_control: object = None
) -> dict[str, Any]:
    return {
        "label": label,
        "n_case": audit["n_case"] if n_case is None else n_case,
        "n_control": audit["n_control"] if n_control is None else n_control,
        "n_up": audit["n_up"],
        "n_down": audit["n_down"],
        "signature_total": audit["signature_total"],
        "warnings": [str(w) for w in audit.get("warnings", [])],
    }


def _audit_single(req: dict[str, Any], study: Any) -> tuple[dict[str, Any], str]:  # noqa: ANN401
    try:
        audit = study.audit()
    except ValueError as exc:
        hint = _HINTS.get(str(exc))
        msg = (
            f"Study 1: {hint}."
            if hint
            else "studies[0]: study inputs failed validation"
        )
        raise _fail(msg) from None
    blockers = _merge(_declared_blockers(req), audit.get("blockers"))
    out = {
        "kind": "single",
        "blockers": blockers,
        "studies": [_row(req["studies"][0]["label"], audit)],
        "covariates": list(audit.get("covariates", [])),
    }
    return out, str(audit["protocol_sha256"])


def _audit_multi(
    req: dict[str, Any], studies: list[Any]
) -> tuple[dict[str, Any], str, Any]:  # noqa: ANN401
    from replicell.multi_audit import snapshot_studies

    entries = [(s["label"], st) for s, st in zip(req["studies"], studies, strict=True)]
    try:
        audit, snap = snapshot_studies(
            entries,
            title=req["title"],
            contrast=req["contrast"],
            independence=req["independence"],
            comparability=req["comparability"],
        )
    except ValueError:
        raise _fail("studies: inputs failed the multi-study audit") from None
    out = {
        "kind": "multi",
        "blockers": _merge(_declared_blockers(req), audit.get("blockers")),
        "studies": [_row(r["label"], r) for r in audit["studies"]],
    }
    return out, str(audit["protocol_sha256"]), (audit, snap)


def _audit_paired(req: dict[str, Any], study: Any) -> tuple[dict[str, Any], str]:  # noqa: ANN401
    from replicell.paired_score import pair_audit

    try:
        audit = pair_audit(study)
    except ValueError as exc:
        hint = _HINTS.get(str(exc))
        msg = (
            f"Study 1: {hint}."
            if hint
            else "studies[0]: paired inputs failed validation"
        )
        raise _fail(msg) from None
    n_pairs = audit.get("n_pairs")
    if (
        not isinstance(n_pairs, int)
        or isinstance(n_pairs, bool)
        or not MIN_PAIRS <= n_pairs <= MAX_PAIRS
    ):
        raise _fail(f"paired design needs {MIN_PAIRS}..{MAX_PAIRS} complete pairs")
    out = {
        "kind": "paired",
        "blockers": _merge(_declared_blockers(req), audit.get("blockers")),
        "studies": [_row(req["studies"][0]["label"], audit, n_pairs, n_pairs)],
        "n_pairs": n_pairs,
    }
    return out, str(audit["protocol_sha256"])


def _csv(header: list[str], row: list[object]) -> str:
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(header)
    writer.writerow(row)
    return buf.getvalue()


def _num(value: object) -> object:
    if value is None:
        return ""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise RuntimeError("the fit returned an invalid result")
    if isinstance(value, float) and not math.isfinite(value):
        return ""
    return value


def _run_single(
    study: Any,  # noqa: ANN401
    inner: str,
    rscript: Path,
) -> tuple[dict[str, Any], dict[str, str]]:
    try:
        res = study.run(
            protocol_sha256=inner, confirmed=True, rscript=rscript, workspace=None
        )
    except ValueError:
        raise StaleLock("inputs changed since the audit; audit again") from None
    except RuntimeError:
        raise RuntimeError("statistical engine failed") from None
    except Exception:  # noqa: BLE001 - fail closed without details
        raise RuntimeError("statistical engine failed") from None
    try:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(res.export(Path(tmp) / "out"))
            files = {
                name: (out / name).read_text(encoding="utf-8")
                for name in ("result.json", "summary.csv")
            }
        result = json.loads(files["result.json"])
    except Exception:  # noqa: BLE001
        raise RuntimeError("result could not be exported") from None
    if not isinstance(result, dict):
        raise RuntimeError("result could not be exported")
    return result, files


def _run_paired(
    req: dict[str, Any],
    study: Any,  # noqa: ANN401
    audit: dict[str, Any],
    inner: str,
    rscript: Path,
) -> tuple[dict[str, Any], dict[str, str]]:
    from replicell.paired_score import fit_pairs

    try:
        fit = fit_pairs(study, rscript=rscript)
    except Exception:  # noqa: BLE001 - fail closed without details
        raise RuntimeError("statistical engine failed") from None
    if not isinstance(fit, dict) or not set(fit) >= PAIRED_FIT_KEYS:
        raise RuntimeError("the fit returned an invalid result")
    numeric = [_num(fit[k]) for k in PAIRED_NUMERIC]
    verdict = fit["verdict"]
    if not isinstance(verdict, str) or not (
        0 < len(verdict) <= 60 and verdict.isprintable()
    ):
        raise RuntimeError("the fit returned an invalid result")
    result: dict[str, Any] = {
        "kind": "paired",
        "title": req["title"],
        "contrast": req["contrast"],
        "cell_type": req["cell_type"],
        "expected": req["expected"],
        "independence": req["independence"],
        "comparability": req["comparability"],
        "label": req["studies"][0]["label"],
        "method_protocol_sha256": inner,
        "n_up": audit["studies"][0]["n_up"],
        "n_down": audit["studies"][0]["n_down"],
        "signature_total": audit["studies"][0]["signature_total"],
        "inference": "two-sided one-sample t test on paired score differences",
        "descriptive": "sign test and leave-one-out omissions are descriptive",
        **{
            k: (None if v == "" else v)
            for k, v in zip(PAIRED_NUMERIC, numeric, strict=True)
        },
        "verdict": verdict,
        "r_version": str(fit["r_version"])[:40],
        "edger_version": str(fit["edger_version"])[:40],
        "warnings": list(audit["studies"][0]["warnings"]),
        "diagnostics": fit["diagnostics"],
    }
    diag = flat_fields(fit["diagnostics"])
    files = {
        "result.json": json.dumps(result, indent=2, sort_keys=True, allow_nan=False)
        + "\n",
        "summary.csv": _csv(
            [*PAIRED_NUMERIC, *diag],
            [*numeric, *("" if v is None else v for v in diag.values())],
        ),
    }
    return result, files


def execute(
    catalog: Any,  # noqa: ANN401
    body: object,
    *,
    project: str,
    rscript: Path,
    run: bool,
) -> dict[str, Any]:
    """Audit or run an H5AD request against the read-only catalog.

    Parameters
    ----------
    catalog : Catalog
        Read-only file catalog (``open_file`` context manager).
    body : object
        Parsed JSON request (strict keys, see the contract).
    project : str
        Selected project; bound into the outer digest.
    rscript : Path
        Rscript executable used for fits.
    run : bool
        ``False`` for audit, ``True`` for a confirmed run.

    Returns
    -------
    dict
        Audit or run response, aggregate data only.

    Raises
    ------
    StaleLock
        The digest no longer matches the rebuilt audit.
    ValueError
        Invalid, incompatible or blocked request (safe message).
    RuntimeError
        Engine failure.
    """
    if not isinstance(project, str) or not project:
        raise _fail("project must be selected")
    req = _validate(body, run)
    studies = _load(catalog, req)
    kind_multi = None
    if req["design"] == "paired":
        audit, inner = _audit_paired(req, studies[0])
    elif len(studies) == 1:
        audit, inner = _audit_single(req, studies[0])
    else:
        audit, inner, kind_multi = _audit_multi(req, studies)
    digest = _outer_digest(req, project, inner)
    response: dict[str, Any] = {
        "protocol_sha256": digest,
        **audit,
        "method_protocol_sha256": inner,
    }
    if not run:
        return response
    if not hmac.compare_digest(digest, req["_digest"]):
        raise StaleLock("inputs or settings changed since the audit; audit again")
    if audit["blockers"]:
        raise _fail("resolve the audit blockers before running")
    if audit["kind"] == "single":
        result, files = _run_single(studies[0], inner, rscript)
    elif audit["kind"] == "paired":
        result, files = _run_paired(req, studies[0], audit, inner, rscript)
    else:
        from replicell.multistudy import export_texts, run_snapshot

        snap_audit, snap = kind_multi
        try:
            result = run_snapshot(
                snap_audit, snap, protocol_sha256=inner, confirmed=True, rscript=rscript
            )
            files = export_texts(result)
        except ValueError:
            raise StaleLock("inputs changed since the audit; audit again") from None
        except Exception:  # noqa: BLE001 - fail closed without details
            raise RuntimeError("statistical engine failed") from None
    return {
        "kind": audit["kind"],
        "protocol_sha256": digest,
        "result": result,
        "files": {str(k): str(v) for k, v in files.items()},
    }
