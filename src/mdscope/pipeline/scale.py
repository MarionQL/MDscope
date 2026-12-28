"""Planning-time size of pair evidence, which grows with the possible pairs rather than the observed ones."""
from __future__ import annotations

import json

from ..analyses.contacts.bridges import bridge_group_count
from ..analyses.contacts.pairs import pair_group_count
from ..config.runs import HBOND_PAIR_ESTIMATORS, PAIR_ESTIMATORS, measurement_path
from ..contracts.measurements import estimator_definition
from ..core.diagnostics import warning

# Pair groups of one run above which planning warns. Every possible pair keeps its own evidence and inference.
PAIR_GROUP_WARNING = 10_000
# Saved bytes of one role of one pair over one short chunk of frames: its receipts in the manifest (about 810)
# and its encoded rows (about 290, mostly the encoding's fixed header).
STREAM_BYTES = 1100


def pair_groups(request, table, bound):
    """The number of pair groups the run's evidence holds for this topology; ``None`` for other measurements.

    Also ``None`` for populations its producer refuses: that refusal names its own cause at execution.
    """
    estimator = request.key.estimator_id
    if estimator in PAIR_ESTIMATORS | HBOND_PAIR_ESTIMATORS:
        count = pair_group_count
    elif estimator == "shared_entity_bridge_occupancy":
        count = bridge_group_count
    else:
        return None
    atoms = {item.selection.id: item.atom_indices for item in bound.selections}
    options = {key: json.loads(value) for key, value in request.criterion_values}
    try:
        return count(table, atoms["left"], atoms["right"], options)
    except ValueError:
        return None


def warn_large_pair_evidence(logger, requests, table, bound, *, chunk_frames, stage, system):
    """Warn of every run whose possible pairs make its evidence and inference large; return the records."""
    records = []
    for request in requests:
        groups = pair_groups(request, table, bound[request.key])
        if groups is None or groups <= PAIR_GROUP_WARNING:
            continue
        streams = groups * len(estimator_definition(request.key.estimator_id).required_evidence_roles)
        advice = ("Narrow its selections" if request.key.estimator_id == "shared_entity_bridge_occupancy" else
                  "If single molecules of a species are interchangeable, such as waters, name the species under "
                  "populations and group it by type with axis_kinds [residue, molecular_type], or narrow the "
                  "selections")
        records.append(warning(
            logger, "large_pair_evidence",
            f"{measurement_path(request)} keeps evidence for {groups:,} possible pairs ({streams:,} streams), observed "
            f"or not: about {streams * STREAM_BYTES / 2**20:,.0f} MiB per replica for every {chunk_frames} sampled "
            f"frames, and inference of every pair. {advice}",
            stage=stage, system=system, groups=groups, streams=streams))
    return records
