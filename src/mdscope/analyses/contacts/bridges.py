"""Shared-entity bridges: the same partner entity contacting two targets in one frame."""

from collections import Counter

import numpy as np

from ...contracts.measurements import estimator_definition
from ...contracts.outputs import EvidenceBatch, ObservationState
from .pairs import _NARROW, ACCEPTOR, GROUP_BYTES, _axis

# Bytes per expanded join: three int64 identities, both row indices and the
# sorting and deduplication copies.
JOIN_BYTES = 64


def bridge_presence(touching, *, max_joins, arms=False, allowance=None):
    """Distinct unordered (target, target, bridge entity) joins of one frame.

    ``touching`` holds int64 ``(target entity, bridge entity)`` rows, each a
    target contacting that partner entity in the same frame. With ``arms``
    each row also names the bridge entity's participating site (the hydrogen
    it donates in a hydrogen-bond bridge), and the two targets must be
    reached through different arms. Two targets join only through an
    identical bridge entity, so distinct partners never form a bridge, and a
    target is never bridged to itself. Returns sorted unique ``(first
    target, second target, bridge entity)`` rows with first < second. The
    quadratic expansion, the squared touching count of every bridge entity,
    is checked against ``max_joins`` before it is allocated.
    """
    width = 3 if arms else 2
    rows = np.unique(np.asarray(touching, dtype=np.int64).reshape(-1, width), axis=0)
    rows = rows[np.lexsort((rows[:, 0], rows[:, 1]))]
    start = np.searchsorted(rows[:, 1], rows[:, 1], side="left")
    size = np.searchsorted(rows[:, 1], rows[:, 1], side="right") - start
    if int(size.sum()) > max_joins:
        if allowance is None:
            raise ValueError(f"Shared-entity bridge expansion needs {int(size.sum())} joins; at most {max_joins} fit")
        allowance.refuse(f"Shared-entity bridge expansion of one frame ({int(size.sum())} joins)",
                         int(size.sum()) * JOIN_BYTES, _NARROW)
    first = np.repeat(np.arange(len(rows)), size)
    second = np.arange(size.sum()) - np.repeat(np.cumsum(size) - size, size) + np.repeat(start, size)
    keep = rows[first, 0] < rows[second, 0]
    if arms:
        keep &= rows[first, 2] != rows[second, 2]
    return np.unique(np.column_stack([rows[first, 0], rows[second, 0], rows[first, 1]])[keep].reshape(-1, 3),
                     axis=0)


def _group_total(names, types):
    return len(names) * (len(names) - 1) // 2 * len(types)


def bridge_group_count(table, target, partner, options):
    """The number of groups ``BridgeReduction`` keeps evidence for, counted without building them."""
    return _group_total(_axis(table, target, "residue", ())[2],
                        _axis(table, partner, "molecular_type", options.get("axis_groups", ((), ()))[1])[2])


class BridgeReduction:
    """Residue-pair × bridge-type presence over one target and partner population.

    Target pairs are unordered pairs of distinct residues in the target
    selection; partners are bonded molecular-type entities disjoint from the
    targets. A geometric bridge reduces the exact hits of the shared
    ``contact_pairs`` search. A ``hydrogen_bond`` bridge (the water-bridge
    criterion) reduces the shared triplet detector's hits in which the
    bridge entity donates: two different hydrogens of one entity donate to
    acceptors of the two targets. Then a target residue is eligible only with
    an acceptor, and a bridge entity only with two donated hydrogens.
    """

    context = ("roles", "hydrogens")

    def __init__(self, table, target, partner, options, *, allowance, roles=None, hydrogens=None):
        if np.intersect1d(target, partner).size:
            raise ValueError("Bridge targets and bridge partners must be disjoint")
        if options["chemistry"] not in {"geometric", "hydrogen_bond"}:
            raise ValueError("Shared-entity bridges are geometric or hydrogen-bond qualified")
        self.arms = options["chemistry"] == "hydrogen_bond"
        self.target_entity, code, names, counts = _axis(table, target, "residue", ())
        self.partner_entity, partner_code, types, partners = _axis(
            table, partner, "molecular_type", options.get("axis_groups", ((), ()))[1])
        if self.arms:
            # Eligible populations: target residues with an acceptor, bridge entities with two hydrogens.
            accepting = (roles[0] & ACCEPTOR) > 0
            counts = Counter(dict(zip(self.target_entity[accepting].tolist(),
                                      np.asarray(names)[code[accepting]].tolist())).values())
            arms = Counter(self.partner_entity[np.isin(partner, hydrogens)].tolist())
            label = dict(zip(self.partner_entity.tolist(), np.asarray(types)[partner_code].tolist()))
            partners = Counter(label[entity] for entity, n in arms.items() if n >= 2)
        self.label = dict(zip(self.target_entity.tolist(), np.asarray(names)[code].tolist()))
        self.type = dict(zip(self.partner_entity.tolist(), np.asarray(types)[partner_code].tolist()))
        size = _group_total(names, types)
        if not size:
            raise ValueError("Bridges need at least two target residues and one bridge type")
        # Target pairs grow quadratically: reserve the grid before building it.
        allowance.reserve(f"{size} eligible bridge groups", size * GROUP_BYTES, _NARROW)
        self.groups = tuple((a, b, t) for a in names for b in names if a < b for t in types)
        self.index = {group: i for i, group in enumerate(self.groups)}
        self.eligible = np.array([counts[a] and counts[b] and partners[t] for a, b, t in self.groups], dtype=bool)
        self.span = int(table.atom_index.size) + 1
        if self.span ** (2 + self.arms) >= 1 << 62:
            raise ValueError("Bridge identity codes exceed 64-bit integers")
        # A frame's accumulated contacts and its join expansion are live together within one batch.
        self.allowance = allowance

    def tally(self):
        """Empty frame accumulator of distinct (target entity, partner entity) codes."""
        return [np.empty(0, np.int64)]

    def add(self, tally, ti, pi, arm=None):
        """Accumulate one chunk of exact hits, given as positions into target and partner.

        A hydrogen-bond bridge also receives each hit's donated hydrogen when
        the bridge entity donates, and -1 when it accepts, which never bridges.
        """
        code = self.target_entity[ti] * self.span + self.partner_entity[pi]
        if self.arms:
            donates = arm >= 0
            code = code[donates] * self.span + arm[donates]
        tally[0] = np.unique(np.concatenate([tally[0], code]))

    observed = "bridge contacts"

    @staticmethod
    def tally_rows(tally):
        return len(tally[0])

    def counts(self, tally, free):
        """Sorted group columns with a shared bridge partner in this frame.

        ``free`` is what the frame's live tallies leave of ``spare``: the join
        expansion and its row columns are refused before allocation beyond it.
        """
        code, arm = (np.divmod(tally[0], self.span) if self.arms else (tally[0], None))
        rows = np.column_stack([*np.divmod(code, self.span), *([] if arm is None else [arm])])
        joined = bridge_presence(rows, max_joins=max(0, free - rows.nbytes) // JOIN_BYTES, arms=self.arms,
                                 allowance=self.allowance)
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
