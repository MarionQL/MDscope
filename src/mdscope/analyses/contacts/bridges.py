"""Shared-entity bridges: the same partner entity contacting two targets in one frame."""

import numpy as np

from ...contracts.measurements import estimator_definition
from ...contracts.outputs import EvidenceBatch, ObservationState
from .pairs import GROUP_BYTES, ROW_BYTES, _axis

# Bytes per expanded join: three int64 identities, both row indices and the
# sorting and deduplication copies.
JOIN_BYTES = 64


def bridge_presence(touching, *, max_joins):
    """Distinct unordered (target, target, bridge entity) joins of one frame.

    ``touching`` holds int64 ``(target entity, bridge entity)`` rows, each a
    target contacting that partner entity in the same frame. Two targets join
    only through an identical bridge entity, so distinct partners never form
    a bridge, and a target is never bridged to itself. Returns sorted unique
    ``(first target, second target, bridge entity)`` rows with first < second.
    The quadratic expansion, the squared touching count of every bridge
    entity, is checked against ``max_joins`` before it is allocated.
    """
    rows = np.unique(np.asarray(touching, dtype=np.int64).reshape(-1, 2), axis=0)
    rows = rows[np.lexsort((rows[:, 0], rows[:, 1]))]
    start = np.searchsorted(rows[:, 1], rows[:, 1], side="left")
    size = np.searchsorted(rows[:, 1], rows[:, 1], side="right") - start
    if int(size.sum()) > max_joins:
        raise ValueError(f"Shared-entity bridge expansion needs {int(size.sum())} joins; the frame budget allows "
                         f"{max_joins}")
    first = np.repeat(np.arange(len(rows)), size)
    second = np.arange(size.sum()) - np.repeat(np.cumsum(size) - size, size) + np.repeat(start, size)
    keep = rows[first, 0] < rows[second, 0]
    return np.column_stack([rows[first, 0], rows[second, 0], rows[first, 1]])[keep]


class BridgeReduction:
    """Residue-pair × bridge-type presence over one target and partner population.

    Target pairs are unordered pairs of distinct residues in the target
    selection; partners are bonded molecular-type entities disjoint from the
    targets. Reduces the exact hits of the shared ``contact_pairs`` search.
    """

    def __init__(self, table, target, partner, options, *, budget_bytes):
        if np.intersect1d(target, partner).size:
            raise ValueError("Bridge targets and bridge partners must be disjoint")
        if options["chemistry"] != "geometric":
            raise ValueError("Shared-entity bridges use the geometric contact criterion")
        self.target_entity, code, names, counts = _axis(table, target, "residue", ())
        self.partner_entity, partner_code, types, partners = _axis(
            table, partner, "molecular_type", options.get("axis_groups", ((), ()))[1])
        self.label = dict(zip(self.target_entity.tolist(), np.asarray(names)[code].tolist()))
        self.type = dict(zip(self.partner_entity.tolist(), np.asarray(types)[partner_code].tolist()))
        size = len(names) * (len(names) - 1) // 2 * len(types)
        if not size:
            raise ValueError("Bridges need at least two target residues and one bridge type")
        # Target pairs grow quadratically: size the grid before building it.
        free = budget_bytes - size * GROUP_BYTES
        if free < 0:
            raise ValueError(f"{size} eligible bridge groups exceed the reduction's share of the frame budget")
        self.groups = tuple((a, b, t) for a in names for b in names if a < b for t in types)
        self.index = {group: i for i, group in enumerate(self.groups)}
        self.eligible = np.array([counts[a] and counts[b] and partners[t] for a, b, t in self.groups], dtype=bool)
        self.span = int(table.atom_index.size) + 1
        # After the groups, accumulated contacts and the frame's join expansion
        # are live together and split the rest of the reduction's share.
        self.max_rows = max(1, free // 2 // ROW_BYTES)
        self.max_joins = max(1, free // 2 // JOIN_BYTES)

    def tally(self):
        """Empty frame accumulator of distinct (target entity, partner entity) codes."""
        return [np.empty(0, np.int64)]

    def add(self, tally, ti, pi):
        """Accumulate one chunk of exact hits, given as positions into target and partner."""
        tally[0] = np.unique(np.concatenate([tally[0], self.target_entity[ti] * self.span + self.partner_entity[pi]]))
        if len(tally[0]) > self.max_rows:
            raise ValueError("Observed bridge contacts exceed the reduction's share of the frame budget")

    def counts(self, tally):
        """Sorted group columns with a shared bridge partner in this frame."""
        joined = bridge_presence(np.column_stack(np.divmod(tally[0], self.span)), max_joins=self.max_joins)
        present = set()
        for a, b, entity in joined.tolist():
            pair = sorted((self.label[a], self.label[b]))
            present.add(self.index[(*pair, self.type[entity])])
        return sorted(present)

    def batches(self, entries, rows, grid):
        """Emit sparse binary shared presence on the eligible target-pair × bridge-type grid."""
        shape = (len(rows), len(self.groups))
        state = np.full(shape, ObservationState.MISSING_OBSERVATION, dtype=np.uint8)
        present = []
        for index, row in enumerate(rows):
            if row is not None:
                state[index] = np.where(self.eligible, ObservationState.OBSERVED, ObservationState.ABSENT_POPULATION)
                present.extend((index, column) for column in row)
        sparse = np.array(present, dtype=np.int64).reshape(-1, 2)
        definition = estimator_definition("shared_entity_bridge_occupancy")
        role, = definition.required_evidence_roles
        for _, binding, _ in entries:
            yield EvidenceBatch(binding, grid, role, definition.evidence_role(role).unit, self.groups,
                                np.ones(len(sparse), np.uint8), state, state == ObservationState.OBSERVED,
                                sparse_indices=sparse, omitted_zero=True)
