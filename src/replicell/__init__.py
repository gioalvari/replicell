"""Replicell: portable donor-level signature replication toolkit (research only)."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

__version__ = "0.6.0"
__all__ = [
    "AnalysisResult",
    "Signature",
    "Study",
    "__version__",
    "audit_many",
    "run_many",
]

if TYPE_CHECKING:
    from replicell.multistudy import audit_many, run_many
    from replicell.sdk import AnalysisResult, Signature, Study


def __getattr__(name: str) -> Any:  # noqa: ANN401
    """Lazily re-export the SDK so ``import replicell`` stays lightweight."""
    if name in ("AnalysisResult", "Signature", "Study"):
        from replicell import sdk

        return getattr(sdk, name)
    if name in ("audit_many", "run_many"):
        from replicell import multistudy

        return getattr(multistudy, name)
    raise AttributeError(f"module 'replicell' has no attribute {name!r}")
