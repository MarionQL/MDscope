"""Exact geometric hits and grouped atom, entity and eligibility reductions."""

from collections import Counter
import json

import numpy as np

from ...contracts.measurements import estimator_definition
from ...contracts.outputs import EvidenceBatch, ObservationState
from ...core.periodic import PeriodicCell

_NEGATIVE = {("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2")}
_POSITIVE = {("LYS", "NZ"), ("ARG", "NH1"), ("ARG", "NH2")}


def contact_pairs(cell, positions, left, right, *, cutoff, inclusive, tile, unordered=False):
    """Yield exact eligible atom hits without materializing a distance matrix."""
    square = cutoff ** 2
    for atom in left:
        for offset in range(0, len(right), tile):
            partners = right[offset:offset + tile]
            vectors = cell.minimum_image(positions[partners] - positions[atom])
            distances = np.einsum("ij,ij->i", vectors, vectors)
            supported = distances <= square if inclusive else distances < square
            supported &= partners > atom if unordered else partners != atom
            for partner in partners[supported]:
                yield int(atom), int(partner)


def _axis(table, atoms, kind, requested):
    molecular = kind == "molecular_type"
    identities = table.molecule_id if molecular else table.residue_index
    entities = {}
    for atom in atoms:
        identity = int(identities[atom])
        if identity < 0:
            raise ValueError("Contact molecular-type axes require bonded ownership")
        group = (str(table.molecule_type[atom]) if molecular
                 else f"{table.chain_id[atom] or '_'}:{identity}")
        entities[int(atom)] = (identity, group)
    population = Counter(dict(entities.values()).values())
    if requested and (not molecular or set(population) - set(requested)):
        raise ValueError("Declared contact groups must cover all bound molecular types")
    if len(set(requested)) != len(requested) or any(not isinstance(label, str) or not label for label in requested):
        raise ValueError("Contact group labels must be unique nonempty names")
    for label in requested:
        population.setdefault(label, 0)
    if not population:
        population["unavailable"] = 0
    return entities, population


class PairReduction:
    """One topology-bound pair population and its exact grouped exposures."""

    def __init__(self, table, left, right, kinds, requested, *, budget_bytes):
        self.left, self.left_counts = _axis(table, left, kinds[0], requested[0])
        self.right, self.right_counts = _axis(table, right, kinds[1], requested[1])
        self.same_kind = kinds[0] == kinds[1]
        same_entities = set(dict(self.left.values())) & set(dict(self.right.values()))
        self.unordered = kinds[0] == kinds[1] and np.array_equal(left, right) and bool(len(left))
        if not self.unordered and (np.intersect1d(left, right).size or (kinds[0] == kinds[1] and same_entities)):
            raise ValueError("Pair populations must be exact identical sets or disjoint physical populations")
        if self.unordered and self.left_counts != self.right_counts:
            raise ValueError("Identical pair populations require identical grouping axes")
        n_left, n_right = len(self.left_counts), len(self.right_counts)
        group_count = n_left * (n_left + 1) // 2 if self.unordered else n_left * n_right
        if group_count * 128 > budget_bytes // 2:
            raise ValueError("Eligible pair groups exceed the frame budget")
        self.groups = tuple((a, b) for a in sorted(self.left_counts) for b in sorted(self.right_counts)
                            if not self.unordered or a <= b)
        self.index = {group: i for i, group in enumerate(self.groups)}
        self.possible = np.array([self.left_counts[a] * (self.left_counts[a] - 1) // 2
                                  if self.unordered and a == b else self.left_counts[a] * self.right_counts[b]
                                  for a, b in self.groups], dtype=np.int64)
        self.max_hits = max(1, (budget_bytes // 2 - len(self.groups) * 128) // 256)

    def reduce(self, hits):
        """Reduce streamed atom hits to exact distinct physical pairs."""
        atoms = np.zeros(len(self.groups), dtype=np.int64)
        molecules = np.zeros_like(atoms)
        seen = set()
        for a, b in hits:
            left_id, left_label = self.left[a]
            right_id, right_label = self.right[b]
            if self.same_kind and left_id == right_id:
                continue
            group = (left_label, right_label)
            identity = (left_id, right_id)
            if self.unordered:
                group = tuple(sorted(group))
                identity = tuple(sorted(identity))
            index = self.index[group]
            atoms[index] += 1
            if identity not in seen:
                if len(seen) == self.max_hits:
                    raise ValueError("Observed physical pair identities exceed the frame budget")
                seen.add(identity)
                molecules[index] += 1
        return atoms, molecules


class ContactPairs:
    """Share one exact source search among requests with the same binding and criterion."""

    coordinate_role = "source"

    def __init__(self, entries, table):
        request, _, first = entries[0]
        self.keys = tuple(r.key for r, _, _ in entries)
        self.entries = entries
        self.left, self.right = (s.atom_indices for s in first.selections)
        self.options = {key: json.loads(value) for key, value in request.criterion_values}
        self.budget = self.options["budget_bytes"]
        if self.options["chemistry"] == "salt_bridge":
            left = {(table.residue_name[i], table.atom_name[i]) for i in self.left}
            right = {(table.residue_name[i], table.atom_name[i]) for i in self.right}
            if not ((left <= _POSITIVE and right <= _NEGATIVE) or (left <= _NEGATIVE and right <= _POSITIVE)):
                raise ValueError("Salt-bridge roles require opposing validated charged protein atom selections")
        self.pairs = PairReduction(table, self.left, self.right, self.options["axis_kinds"],
                                   self.options.get("axis_groups", ((), ())), budget_bytes=self.budget)
        self.rows = []

    def update(self, frame):
        row = None
        if frame.valid and frame.box is not None:
            try:
                cell = PeriodicCell(frame.box)
            except (ValueError, np.linalg.LinAlgError):
                cell = None
            if cell is not None:
                hits = contact_pairs(cell, frame.positions, self.left, self.right,
                                     cutoff=self.options["cutoff_A"], inclusive=self.options["inclusive"],
                                     tile=max(1, self.budget // 512), unordered=self.pairs.unordered)
                row = self.pairs.reduce(hits)
        self.rows.append(row)

    def flush(self, grid):
        """Emit separate counts and sparse presence on their shared eligible axes."""
        groups = self.pairs.groups
        shape = (len(self.rows), len(groups))
        counts = np.zeros(shape, dtype=np.int64)
        atom_counts = np.zeros_like(counts)
        state = np.full(shape, ObservationState.MISSING_OBSERVATION, dtype=np.uint8)
        for index, row in enumerate(self.rows):
            if row is not None:
                atom_counts[index], counts[index] = row
                state[index] = np.where(self.pairs.possible > 0, ObservationState.OBSERVED,
                                        ObservationState.ABSENT_POPULATION)
        self.rows.clear()
        observed = state == ObservationState.OBSERVED
        possible = np.broadcast_to(self.pairs.possible, shape)
        presence = np.argwhere((counts > 0) & observed)
        for request, binding, _ in self.entries:
            estimate = request.key.estimator_id
            payload = {"physical_pair_count": counts, "atom_pair_count": atom_counts,
                       "observed_possible_pairs": possible,
                       "contact_total": np.broadcast_to(counts.sum(axis=1)[:, None], shape),
                       "possible_total": np.full(shape, self.pairs.possible.sum(), dtype=np.int64),
                       "pair_eligibility": observed}
            directed_groups, directed = groups, None
            if estimate == "contact_neighbors_per_entity" and self.pairs.unordered:
                directed_groups = tuple((a, b) for a in sorted(self.pairs.left_counts)
                                        for b in sorted(self.pairs.right_counts))
                directed = [self.pairs.index[tuple(sorted(pair))] for pair in directed_groups]
            if estimate == "contact_neighbors_per_entity":
                payload["incidence_population"] = np.broadcast_to(
                    np.array([self.pairs.left_counts[a] for a, _ in groups]), shape)
                payload["incidence_count"] = counts * np.array(
                    [2 if self.pairs.unordered and a == b else 1 for a, b in groups])
            definition = estimator_definition(estimate)
            state_for_key = state if directed is None else state[:, directed]
            support_for_key = state_for_key == ObservationState.OBSERVED
            for role in definition.required_evidence_roles:
                unit = definition.evidence_role(role).unit
                if role == "pair_presence":
                    sparse = presence if directed is None else np.argwhere((counts[:, directed] > 0) & support_for_key)
                    yield EvidenceBatch(binding, grid, role, unit, directed_groups, np.ones(len(sparse), np.uint8),
                                        state_for_key, support_for_key, sparse_indices=sparse, omitted_zero=True)
                else:
                    values = payload[role]
                    if directed is not None:
                        values = (np.broadcast_to([self.pairs.left_counts[a] for a, _ in directed_groups],
                                                  state_for_key.shape) if role == "incidence_population"
                                  else values[:, directed])
                    yield EvidenceBatch(binding, grid, role, unit, directed_groups, values,
                                        state_for_key, support_for_key)
