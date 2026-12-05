"""Exact periodic contact hits and their grouped physical-pair reductions.

``contact_pairs`` is the one geometric search of the contact family. Grid
candidates are only a superset: every candidate is re-measured in float64
with the canonical minimum image and filtered exactly, so hits found at one
cutoff can be filtered exactly to any smaller cutoff or either equality
convention. ``PairReduction`` keeps atom-pair multiplicity, distinct physical
entity pairs and possible-pair exposures apart on one topology-bound grouping.
"""

from collections import Counter
import json

from MDAnalysis.lib.mdamath import triclinic_box, triclinic_vectors
from MDAnalysis.lib.nsgrid import FastNS
import numpy as np

from ...contracts.measurements import estimator_definition
from ...contracts.outputs import EvidenceBatch, ObservationState
from ...core.periodic import PeriodicCell

_NEGATIVE = {("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2")}
_POSITIVE = {("LYS", "NZ"), ("ARG", "NH1"), ("ARG", "NH2")}


def _guard(cell, positions, cutoff):
    # Grid candidates are computed in float32. The band exceeds that rounding
    # at the coordinate and cell scale; it widens candidates, never hits.
    scale = max(float(np.abs(positions).max(initial=0.)), float(np.abs(cell.box).max()))
    return cutoff * 1e-6 + 1e-3 + 1e-5 * scale


def contact_pairs(cell, positions, left, right, *, cutoff, chunk, unordered=False):
    """Yield every exact minimum-image hit of ``left`` × ``right`` within ``cutoff`` Å.

    ``left`` and ``right`` are ordered topology atom indices. Each yielded
    chunk is ``(li, ri, d2)``: int64 positions into ``left`` and ``right`` and
    float64 squared minimum-image distances in Å², inclusive of ``cutoff``,
    for at most ``chunk`` left atoms. An atom never pairs with itself;
    ``unordered`` keeps each identical-set atom pair once. The search radius
    must stay below half the narrowest cell width, where the minimum image is
    unique. ``cell.box`` must be in the MDAnalysis standard orientation used
    by trajectory readers.
    """
    if not len(left) or not len(right):
        return
    radius = cutoff + _guard(cell, positions, cutoff)
    widths = np.linalg.det(cell.box) / np.linalg.norm(np.cross(cell.box[[1, 2, 0]], cell.box[[2, 0, 1]]), axis=1)
    if radius >= widths.min() / 2:
        raise ValueError(f"A {cutoff} Å contact cutoff needs a periodic cell wider than {2 * radius:.3f} Å")
    dimensions = triclinic_box(*cell.box)
    if not np.allclose(triclinic_vectors(dimensions), cell.box, rtol=0, atol=1e-6 * float(np.abs(cell.box).max())):
        raise ValueError("Contact search requires the standard triclinic cell orientation")
    grid = FastNS(radius, positions[right].astype(np.float32), dimensions.astype(np.float32), pbc=True)
    square = cutoff ** 2
    for start in range(0, len(left), chunk):
        pairs = grid.search(positions[left[start:start + chunk]].astype(np.float32)).get_pairs()
        li = pairs[:, 0].astype(np.int64) + start
        ri = pairs[:, 1].astype(np.int64)
        keep = left[li] < right[ri] if unordered else left[li] != right[ri]
        li, ri = li[keep], ri[keep]
        vectors = cell.minimum_image(positions[right[ri]] - positions[left[li]])
        d2 = np.einsum("ij,ij->i", vectors, vectors)
        keep = d2 <= square
        yield li[keep], ri[keep], d2[keep]


def _axis(table, atoms, kind, requested):
    """Per-atom entity identity and label, and the entity population of each label.

    ``residue`` entities are chain-aware topology residues; ``molecular_type``
    entities are bonded molecules labelled by type; ``union`` is one label
    over residue entities.
    """
    molecular = kind == "molecular_type"
    identities = table.molecule_id[atoms] if molecular else table.residue_index[atoms]
    if np.any(identities < 0):
        raise ValueError("Contact molecular-type axes require bonded ownership")
    labels = (table.molecule_type[atoms].astype(str) if molecular
              else np.full(len(atoms), "union") if kind == "union"
              else np.array([f"{table.chain_id[a] or '_'}:{table.residue_index[a]}" for a in atoms], dtype=str))
    population = Counter(dict(zip(identities.tolist(), labels.tolist())).values())
    if len(set(requested)) != len(requested) or any(not isinstance(label, str) or not label for label in requested):
        raise ValueError("Contact group labels must be unique nonempty names")
    if requested and (not molecular or set(population) - set(requested)):
        raise ValueError("Declared contact groups must cover all bound molecular types")
    for label in requested:
        population.setdefault(label, 0)
    if not population:
        population["unavailable"] = 0
    names = sorted(population)
    codes = np.searchsorted(names, labels).astype(np.int64)
    return identities.astype(np.int64), codes, names, population


class PairReduction:
    """One topology-bound pair population, its criterion and exact grouped exposures.

    Identical left and right sets form unordered pairs: physical self pairs
    are excluded, each unordered pair counts once and a same-type pair has
    ``N(N-1)/2`` possible pairs. Otherwise the populations must be physically
    disjoint and pairs are ordered left × right with ``N_A N_B`` possible pairs.
    ``exclude_neighbors`` removes same-chain residue pairs within that many
    topology residues, from hits and from possible pairs alike.
    """

    def __init__(self, table, left, right, options):
        kinds, requested = tuple(options["axis_kinds"]), options.get("axis_groups", ((), ()))
        exclude_neighbors, budget_bytes = options["exclude_neighbors"], options["budget_bytes"]
        if options["chemistry"] == "salt_bridge":
            _require_salt_bridge(table, left, right)
        self.left_entity, self.left_code, left_names, self.left_counts = _axis(table, left, kinds[0], requested[0])
        self.right_entity, self.right_code, right_names, self.right_counts = _axis(
            table, right, kinds[1], requested[1])
        self.same_kind = kinds[0] == kinds[1]
        self.unordered = self.same_kind and np.array_equal(left, right) and bool(len(left))
        if not self.unordered and (np.intersect1d(left, right).size or (
                self.same_kind and np.intersect1d(self.left_entity, self.right_entity).size)):
            raise ValueError("Pair populations must be exact identical sets or disjoint physical populations")
        if exclude_neighbors and kinds != ("residue", "residue"):
            raise ValueError("Sequence-neighbor exclusions apply to residue × residue axes")
        self.exclude = exclude_neighbors
        self.residue = {}
        if exclude_neighbors:
            _, chain = np.unique(table.chain_id, return_inverse=True)
            self.left_chain, self.right_chain = chain[left], chain[right]
            for names, codes, chains, entities in ((left_names, self.left_code, self.left_chain, self.left_entity),
                                                   (right_names, self.right_code, self.right_chain,
                                                    self.right_entity)):
                self.residue.update(zip((names[c] for c in codes), zip(chains.tolist(), entities.tolist())))
        n_left, n_right = len(left_names), len(right_names)
        if (n_left * (n_left + 1) // 2 if self.unordered else n_left * n_right) * 128 > budget_bytes // 2:
            raise ValueError("Eligible pair groups exceed the frame budget")
        self.groups = tuple((a, b) for a in left_names for b in right_names if not self.unordered or a <= b)
        self.index = {group: i for i, group in enumerate(self.groups)}
        lookup = np.full((n_left, n_right), -1, dtype=np.int64)
        for i, a in enumerate(left_names):
            for j, b in enumerate(right_names):
                lookup[i, j] = self.index.get((a, b), self.index.get((b, a), -1))
        self.lookup = lookup
        self.possible = np.array([self._possible(a, b) for a, b in self.groups], dtype=np.int64)
        self.span = int(table.atom_index.size) + 1
        self.max_pairs = max(1, (budget_bytes // 2 - len(self.groups) * 128) // 64)

    def _possible(self, a, b):
        n_a, n_b = self.left_counts[a], self.right_counts[b]
        if self.unordered and a == b:
            return n_a * (n_a - 1) // 2
        if self.exclude and n_a and n_b and self._excluded(*self.residue[a], *self.residue[b]):
            return 0
        return n_a * n_b

    def _excluded(self, chain_a, a, chain_b, b):
        return (chain_a == chain_b) & (np.abs(a - b) <= self.exclude)

    def tally(self):
        """Empty frame accumulator: atom-pair counts and distinct (pair code, group) rows."""
        return [np.zeros(len(self.groups), dtype=np.int64), np.empty(0, np.int64), np.empty(0, np.int64)]

    def add(self, tally, li, ri):
        """Accumulate one chunk of exact hits, given as positions into left and right."""
        a, b = self.left_entity[li], self.right_entity[ri]
        ga, gb = self.left_code[li], self.right_code[ri]
        keep = a != b if self.same_kind else np.ones(len(a), dtype=bool)
        if self.exclude:
            keep &= ~self._excluded(self.left_chain[li], a, self.right_chain[ri], b)
        a, b, ga, gb = a[keep], b[keep], ga[keep], gb[keep]
        if self.unordered:
            swap = a > b
            a, b = np.where(swap, b, a), np.where(swap, a, b)
            ga, gb = np.where(swap, gb, ga), np.where(swap, ga, gb)
        groups = self.lookup[ga, gb]
        tally[0] += np.bincount(groups, minlength=len(self.groups))
        codes, first = np.unique(np.concatenate([tally[1], a * self.span + b]), return_index=True)
        if len(codes) > self.max_pairs:
            raise ValueError("Observed physical pair identities exceed the frame budget")
        tally[1], tally[2] = codes, np.concatenate([tally[2], groups])[first]

    def counts(self, tally):
        """Atom-pair multiplicity and distinct physical pairs per group."""
        return tally[0], np.bincount(tally[2], minlength=len(self.groups))

    def batches(self, entries, rows, grid):
        """Emit each pair estimator's roles on its shared eligible pair axes."""
        return _batches(self, entries, rows, grid)


def _require_salt_bridge(table, left, right):
    roles = [{(table.residue_name[i], table.atom_name[i]) for i in atoms} for atoms in (left, right)]
    if not ((roles[0] <= _POSITIVE and roles[1] <= _NEGATIVE) or (roles[0] <= _NEGATIVE and roles[1] <= _POSITIVE)):
        raise ValueError("Salt-bridge roles require opposing validated charged protein atom selections")


class ContactSearch:
    """One exact source search per frame shared by every reduction on the same two atom populations.

    ``entries`` are ``(request, binding, bound, reduction)`` for requests on
    identical left and right atoms; ``reduction`` is the bound reduction
    class (``PairReduction``, ``coordination.CoordinationReduction`` or
    ``bridges.BridgeReduction``). Each implements ``tally``, ``add``,
    ``counts`` and ``batches``. One
    reduction serves all requests with its exact criterion. Each filters the
    shared hits, searched at the largest cutoff, at its own cutoff and
    equality convention.
    """

    coordinate_role = "source"

    def __init__(self, entries, table):
        self.left, self.right = (selection.atom_indices for selection in entries[0][2].selections[:2])
        members = {}
        for request, binding, bound, reduction in entries:
            members.setdefault((request.criterion_values, reduction), []).append((request, binding, bound))
        self.reductions = []
        for (criterion, reduction), grouped in members.items():
            options = {key: json.loads(value) for key, value in criterion}
            self.reductions.append((options, reduction(table, self.left, self.right, options), grouped, []))
        self.keys = tuple(request.key for _, _, grouped, _ in self.reductions for request, _, _ in grouped)
        self.cutoff = max(options["cutoff_A"] for options, *_ in self.reductions)
        self.chunk = max(1, min(options["budget_bytes"] for options, *_ in self.reductions) // 4096)
        self.unordered = np.array_equal(self.left, self.right)

    def update(self, frame):
        """Search once at the largest cutoff and reduce each criterion's exact hits."""
        cell = None
        if frame.valid and frame.box is not None:
            try:
                cell = PeriodicCell(frame.box)
            except (ValueError, np.linalg.LinAlgError):
                pass
        if cell is None:
            for *_, rows in self.reductions:
                rows.append(None)
            return
        tallies = [reduction.tally() for _, reduction, _, _ in self.reductions]
        for li, ri, qualification in self._hits(cell, frame.positions):
            for (options, reduction, _, _), tally in zip(self.reductions, tallies):
                keep = self._qualifies(options, qualification)
                reduction.add(tally, li[keep], ri[keep])
        for (_, reduction, _, rows), tally in zip(self.reductions, tallies):
            rows.append(reduction.counts(tally))

    def _hits(self, cell, positions):
        """Exact left × right hits at the largest cutoff, with squared distances."""
        return contact_pairs(cell, positions, self.left, self.right, cutoff=self.cutoff, chunk=self.chunk,
                             unordered=self.unordered)

    @staticmethod
    def _qualifies(options, d2):
        square = options["cutoff_A"] ** 2
        return d2 <= square if options["inclusive"] else d2 < square

    def flush(self, grid):
        """Emit every reduction's evidence for the rows since the last flush."""
        for _, reduction, grouped, rows in self.reductions:
            yield from reduction.batches(grouped, rows, grid)
            rows.clear()


def _batches(pairs, entries, rows, grid):
    groups = pairs.groups
    shape = (len(rows), len(groups))
    counts = np.zeros(shape, dtype=np.int64)
    atom_counts = np.zeros_like(counts)
    state = np.full(shape, ObservationState.MISSING_OBSERVATION, dtype=np.uint8)
    for index, row in enumerate(rows):
        if row is not None:
            atom_counts[index], counts[index] = row
            state[index] = np.where(pairs.possible > 0, ObservationState.OBSERVED, ObservationState.ABSENT_POPULATION)
    # A same-type unordered pair or triplet is incident on both of its entities.
    incident = np.array([2 if pairs.unordered and a == b else 1 for a, b in groups])
    payload = {"physical_pair_count": counts, "atom_pair_count": atom_counts, "triplet_count": atom_counts,
               "observed_possible_pairs": np.broadcast_to(pairs.possible, shape),
               "contact_total": np.broadcast_to(counts.sum(axis=1)[:, None], shape),
               "possible_total": np.full(shape, pairs.possible.sum(), dtype=np.int64),
               "incidence_count": counts * incident, "triplet_incidence": atom_counts * incident}
    for request, binding, _ in entries:
        estimator = request.key.estimator_id
        roles = estimator_definition(estimator).required_evidence_roles
        columns, keys = slice(None), groups
        if "incidence_population" in roles and pairs.unordered:
            # Directed reference × partner incidences of the unordered pairs.
            keys = tuple((a, b) for a in sorted(pairs.left_counts) for b in sorted(pairs.right_counts))
            columns = [pairs.index[min(a, b), max(a, b)] for a, b in keys]
        role_state = state[:, columns]
        support = role_state == ObservationState.OBSERVED
        for role in roles:
            unit = estimator_definition(estimator).evidence_role(role).unit
            if role == "pair_presence":
                sparse = np.argwhere((counts[:, columns] > 0) & support)
                yield EvidenceBatch(binding, grid, role, unit, keys, np.ones(len(sparse), np.uint8),
                                    role_state, support, sparse_indices=sparse, omitted_zero=True)
                continue
            values = (np.broadcast_to([pairs.left_counts[a] for a, _ in keys], shape[:1] + (len(keys),))
                      if role == "incidence_population" else support if role == "pair_eligibility"
                      else payload[role][:, columns])
            yield EvidenceBatch(binding, grid, role, unit, keys, values, role_state, support)
