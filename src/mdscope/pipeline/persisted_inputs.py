"""Admission of committed evidence generations for an exact configured request."""
from __future__ import annotations

from pathlib import Path


def validate_saved_evidence(manifest, request, root: Path, *, binding=None, dependency_receipts=None,
                            budget_bytes: int | None = None,
                            source_start_step: tuple[int, int] | None = None, grid_check=None) -> None:
    """Admit only complete evidence for the exact configured and bound request.

    Readers with a known topology/cohort must supply its expected binding.
    Saved-only validation checks the attested binding and every committed part.
    Supply the planned source start and stride when available, and a check of
    each frame-grid stripe (``grid_check``) when its sample times are known.
    ``budget_bytes`` (default 16 MiB) is checked before any payload is decoded
    against all required roles of one group stripe together. That is a
    conservative bound for joint downstream reduction; admission itself
    decodes one role stripe at a time.
    """
    from ..contracts.outputs import validate_profile_streams
    from ..core.evidence_io import load_evidence_manifest, verify_evidence

    if (request.key != manifest.binding.key
            or request.key.scientific_id != request.scientific_fingerprint()
            or request.coordinate_role != manifest.coordinate_role
            or request.grouping != manifest.binding.grouping_axes
            or tuple(key for key, _ in manifest.dependencies) != request.dependencies):
        raise ValueError("Incompatible evidence request or dependency identity")
    if binding is not None and manifest.binding != binding:
        raise ValueError("Incompatible topology-bound evidence binding")
    if dependency_receipts is not None and dependency_receipts != manifest.dependencies:
        raise ValueError("Incompatible scientific dependency receipts")
    if manifest != load_evidence_manifest(root, key=request.key, budget_bytes=budget_bytes, retained=(manifest,)):
        raise ValueError("Stale or incomplete committed evidence manifest")
    validate_profile_streams(request, manifest.streams, budget_bytes=budget_bytes)
    verify_evidence(manifest, root, budget_bytes=budget_bytes, source_start_step=source_start_step,
                    grid_check=grid_check)
