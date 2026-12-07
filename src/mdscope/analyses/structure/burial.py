"""Exact saved SASA joins and isolated-minus-environment reduction."""

from dataclasses import replace

import numpy as np

from ...contracts.outputs import EvidenceBinding, ObservationState
from ...core.evidence_io import iter_evidence, load_evidence_manifest, verify_evidence, write_evidence


def burial_difference(isolated, environment):
    """Calculate matched burial in nm², preserving masked values."""
    return isolated - environment


def publish_burial(destination, request, parents, roots, table, bound, *, encoding, budget_bytes=32 << 20):
    """Publish matched parent roles after exact request, population and grid checks.

    The caller binds the complete request set once with the accepted
    selection binder. The transformation opens saved parents only.
    """
    isolated, environment = parents
    if (request.key.estimator_id != "sasa_burial" or request.dependencies != (isolated.key, environment.key)
            or any(parent.key.estimator_id != "sasa" for parent in parents) or isolated.key == environment.key
            or request.key.run_id != environment.key.run_id or request.selections != environment.selections):
        raise ValueError("Burial requires its exact isolated and environment SASA parents")
    first, second = (bound[parent.key] for parent in parents)
    if (isolated.grouping != environment.grouping or environment.grouping != request.grouping
            or isolated.criterion_values != environment.criterion_values
            or not np.array_equal(first.selections[0].atom_indices, second.selections[0].atom_indices)
            or not np.array_equal(first.selections[0].atom_indices, first.selections[1].atom_indices)):
        raise ValueError("Burial requires identical target membership, radii and probe with isolated targets")
    if any(parent.key.scientific_id != parent.scientific_fingerprint() for parent in parents):
        raise ValueError("Stale SASA parent request identity")
    manifests = tuple(load_evidence_manifest(root) for root in roots)
    left, right = manifests
    for parent, manifest, root in zip(parents, manifests, roots, strict=True):
        binding = EvidenceBinding.from_resolved(parent, table, bound)
        if manifest.binding != binding or manifest.coordinate_role != "source" or manifest.dependencies:
            raise ValueError("Incompatible bound SASA parent identity")
        if any((stream.role, stream.unit, stream.intrinsic_axes) != ("residue_or_lipid_area", "nm²", ())
               for stream in manifest.streams):
            raise ValueError("SASA parents may hold only per-group residue_or_lipid_area streams in nm²")
        verify_evidence(manifest, root, budget_bytes=budget_bytes // 2)
    if ((left.replica, left.source_id, left.frames, left.window, left.grid_sha256, left.box_provenance)
            != (right.replica, right.source_id, right.frames, right.window, right.grid_sha256,
                right.box_provenance)):
        raise ValueError("Burial parents must share exact source frame and time coverage")
    groups = tuple(stream.group for stream in left.streams)
    if groups != tuple(stream.group for stream in right.streams):
        raise ValueError("Burial parents must share exact biological groups")
    binding = EvidenceBinding.from_resolved(request, table, bound)
    dependencies = tuple((m.binding.key, m.scientific_id) for m in manifests)

    def joined():
        for group in groups:
            stripes = [iter_evidence(m, root, replica=m.replica, key=m.binding.key, window=m.window,
                                     groups=(group,), roles=("residue_or_lipid_area",),
                                     budget_bytes=budget_bytes // 2)
                       for m, root in zip(manifests, roots)]
            yield from _join_stripes(binding, *stripes)

    return write_evidence(destination, joined(), request, encoding=encoding,
                          dependencies=dependencies, expected_grid_sha256=left.grid_sha256)


def _join_stripes(binding, isolated, environment):
    # Logical grids are equal; physical stripe boundaries may differ.
    a, b = next(isolated, None), next(environment, None)
    ia = ib = 0
    while a is not None and b is not None:
        count = min(len(a.grid.ordinals) - ia, len(b.grid.ordinals) - ib)
        sa, sb = slice(ia, ia + count), slice(ib, ib + count)
        if not np.array_equal(a.grid.ordinals[sa], b.grid.ordinals[sb]):
            raise ValueError("Burial parent stripe coverage differs")
        grid = replace(a.grid, **{name: getattr(a.grid, name)[sa]
                                  for name in ("ordinals", "source_indices", "time_ps", "valid")})
        observed = (a.state[sa] == ObservationState.OBSERVED) & (b.state[sb] == ObservationState.OBSERVED)
        absent = ((a.state[sa] == ObservationState.ABSENT_POPULATION)
                  & (b.state[sb] == ObservationState.ABSENT_POPULATION))
        states = np.where(observed, ObservationState.OBSERVED, np.where(
            absent, ObservationState.ABSENT_POPULATION, ObservationState.MISSING_OBSERVATION)).astype(np.uint8)
        for batch, selection, role in ((a, sa, "isolated_sasa"), (b, sb, "environment_sasa")):
            yield replace(batch, binding=binding, grid=grid, role=role,
                          values=batch.values[selection], state=states, eligible=observed)
        ia += count
        ib += count
        if ia == len(a.grid.ordinals):
            a, ia = next(isolated, None), 0
        if ib == len(b.grid.ordinals):
            b, ib = next(environment, None), 0
    if a is not None or b is not None:
        raise ValueError("Burial parent coverage ended early")
