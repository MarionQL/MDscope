"""Planning-time size of pair evidence, which grows with the possible pairs rather than the observed ones."""
from __future__ import annotations

import json

import numpy as np

from ..analyses.contacts.bridges import bridge_group_count
from ..analyses.contacts.pairs import coarser_axes, pair_group_count
from ..config.runs import HBOND_PAIR_ESTIMATORS, PAIR_ESTIMATORS, measurement_path
from ..contracts.measurements import EVENT_ROLES, estimator_definition
from ..core.diagnostics import log_warning

# Pair groups of one run above which planning warns. Every possible pair keeps its own evidence and inference.
PAIR_GROUP_WARNING = 10_000
# Saved bytes of one role of one pair over one chunk of frames, beside its rows: its receipts in the manifest
# and the fixed header of its NPY encoding.
RECEIPT_BYTES, HEADER_BYTES = 810, 192


def _inputs(request, bound):
    atoms = {item.selection.id: item.atom_indices for item in bound.selections}
    options = {key: json.loads(value) for key, value in request.criterion_values}
    return atoms["left"], atoms["right"], options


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
    try:
        return count(table, *_inputs(request, bound))
    except ValueError:
        return None


def pair_bytes(estimator, frames):
    """Saved bytes of one pair group over one chunk of ``frames``, in every role, with uncompressed rows.

    A row is one value (a one-byte flag or an eight-byte count), its state and its eligibility.
    """
    definition = estimator_definition(estimator)
    values = [1 if "b" in definition.evidence_role(role).kinds else 8 for role in definition.required_evidence_roles]
    return sum(RECEIPT_BYTES + HEADER_BYTES + frames * (value + 2) for value in values)


def _advice(request, table, bound):
    """How to make this run smaller, in a form its producer accepts."""
    narrow = "Narrow its selections"
    if request.key.estimator_id == "shared_entity_bridge_occupancy":
        return f"{narrow}."
    left, right, options = _inputs(request, bound)
    kinds = coarser_axes(table, left, right, options, PAIR_GROUP_WARNING)
    if kinds is None:
        return f"{narrow}."
    advice = (f"{narrow}, or, if single molecules of a species are interchangeable, such as waters, measure them by "
              f"type in a new run with axis_kinds [{', '.join(kinds)}].")
    grouped = [atoms for atoms, kind in zip((left, right), kinds) if kind == "molecular_type"]
    if np.any(table.molecule_id[np.concatenate(grouped)] < 0):
        advice += (" That needs the species under populations, whose anchors are also the study's membrane markers "
                   "and part of all its saved evidence: use a separate configuration and output for it.")
    if request.key.estimator_id in EVENT_ROLES:
        advice += " A derived residence time needs residue axes."
    return advice


def warn_large_pair_evidence(logger, requests, table, bound, *, chunk_frames, stage, system, replica=None, sized=None):
    """Warn of every run whose possible pairs make its evidence and inference large; return all their records.

    ``sized``, a set shared by the calls for one command's replicas, keeps a repeat of the same system,
    run and number of groups out of the log. Its record is still returned, for that replica's saved warnings.
    """
    records = []
    sized = set() if sized is None else sized
    for request in requests:
        groups = pair_groups(request, table, bound[request.key])
        if groups is None or groups <= PAIR_GROUP_WARNING:
            continue
        estimator = request.key.estimator_id
        streams = groups * len(estimator_definition(estimator).required_evidence_roles)
        context = {"stage": stage, "system": system, **({} if replica is None else {"replica": replica}),
                   "measurement": f"{estimator}/{request.key.run_id}", "groups": groups, "streams": streams}
        message = (
            f"{measurement_path(request)} keeps evidence for {groups:,} possible groups ({streams:,} streams), "
            f"observed or not: about {groups * pair_bytes(estimator, chunk_frames) / 2**20:,.0f} MiB per replica for "
            f"every {chunk_frames} sampled frames (uncompressed), and inference of every group. "
            f"{_advice(request, table, bound[request.key])}")
        record = {"code": "large_pair_evidence", "message": message, "context": context}
        records.append(record)
        if (system, request.key, groups) not in sized:
            sized.add((system, request.key, groups))
            log_warning(logger, record)
    return records
