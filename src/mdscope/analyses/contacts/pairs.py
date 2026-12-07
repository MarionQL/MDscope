"""Exact periodic contact hits and their grouped physical-pair reductions.

``contact_pairs`` is the one geometric search of the contact family. Grid
candidates are only a superset: every candidate is re-measured in float64
with the canonical minimum image and filtered exactly, so hits found at one
cutoff can be filtered exactly to any smaller cutoff or either equality
convention. ``PairReduction`` keeps atom-pair multiplicity, distinct physical
entity pairs and possible-pair exposures apart on one topology-bound grouping.

Scratch is bounded before allocation. One search owns its budget and
divides it among the allocations that are live together (``budget_shares``):
the grid candidates and each chunk's transient hits, the search's per-site
structures, the frame rows retained until a flush with their flush payload,
and an equal share for each reduction's groups, accumulators and own
scratch. Every share is checked before the allocation it covers.
``candidate_bounds`` gives every left atom an upper bound on its grid
candidates from a periodic bin census of the right atoms, and the search
proceeds in chunks whose summed bound fits the candidate share.
"""

from collections import Counter
import json

from MDAnalysis.lib.mdamath import triclinic_box, triclinic_vectors
from MDAnalysis.lib.nsgrid import FastNS
import numpy as np

from ...contracts.measurements import estimator_definition
from ...contracts.outputs import EvidenceBatch, ObservationState
from ...core.molecules import residue_keys
from ...core.periodic import PeriodicCell

_NEGATIVE = {("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2")}
_POSITIVE = {("LYS", "NZ"), ("ARG", "NH1"), ("ARG", "NH2")}


def _guard(cell, positions, cutoff, atoms):
    # Grid candidates are computed in float32. The band exceeds that rounding
    # at the searched atoms' coordinate and cell scale; it widens candidates,
    # never hits. Only the searched atoms are read, never the whole frame.
    scale = max(*(float(np.abs(positions[a]).max(initial=0.)) for a in atoms), float(np.abs(cell.box).max()))
    return cutoff * 1e-6 + 1e-3 + 1e-5 * scale


# Bytes held per grid candidate: FastNS pair indices and distance, the exact
# float64 re-measurement and the reduction's transient copies (search
# temporaries are released before reductions run). FastNS's native result
# buffers (about 90 B per pair, untraced and released when its search
# returns) are estimated here, not enforced.
CANDIDATE_BYTES = 160
# Bytes per searched atom: fractional coordinates, bin indices, candidate
# bounds and their running sum, the bin census and the native grid's float32
# coordinates and cell lists.
SITE_BYTES = 384
# Bytes per reduction group (labels, lookup, possible pairs, self-pair
# counts) and per accumulated identity row (its int64 code and the
# concatenation and deduplication copies made when a chunk is added).
GROUP_BYTES, ROW_BYTES = 256, 64
# Bytes per group per retained frame: its row until the flush and the flush
# payload built from it (counts, states, eligibility and per-role copies).
FRAME_BYTES = 96


def budget_shares(budget_bytes, n_reductions):
    """One search's budget, divided among the allocations that are live together.

    ``candidates`` (a quarter) holds the grid candidates and each chunk's
    transient hits; ``sites`` (an eighth) the per-atom search structures;
    ``retained`` (an eighth) every reduction's frame rows until a flush and
    the flush payload; each of ``n_reductions`` reductions gets an equal part
    of the remaining half for its groups, accumulators and own scratch.
    """
    return {"candidates": budget_bytes // 4, "sites": budget_bytes // 8, "retained": budget_bytes // 8,
            "reduction": budget_bytes // 2 // max(1, n_reductions)}


def retained_frames(shares, group_counts):
    """Frames whose rows and flush payload fit the retained share, refusing if not even one does."""
    per_frame = FRAME_BYTES * max(1, sum(group_counts))
    frames = shares["retained"] // per_frame
    if frames < 1:
        raise ValueError(f"One frame of contact evidence needs {per_frame} bytes; the retained share of the budget "
                         f"is {shares['retained']}. Raise budget_bytes")
    return frames


def retain(rows, row, limit):
    """Keep one frame row unless the retained share is already full."""
    if len(rows) >= limit:
        raise ValueError(f"Retaining more than {limit} frames of contact evidence before a flush exceeds the "
                         f"budget; lower trajectory.chunk_frames to at most {limit} or raise budget_bytes")
    rows.append(row)


def _widths(box):
    return np.linalg.det(box) / np.linalg.norm(np.cross(box[[1, 2, 0]], box[[2, 0, 1]]), axis=1)


def candidate_bounds(cell, positions, left, right, radius):
    """Upper bound on each left atom's grid candidates within ``radius`` Å.

    Right atoms are counted in a periodic fractional bin grid whose bins are
    at least ``radius`` wide along every cell normal, so each neighbor of a
    left atom lies in the 3×3×3 bin block around it. The census holds at
    most ``max(len(right), 27)`` bins; coarser bins only loosen the bound.
    """
    bins = np.maximum(1, np.floor(_widths(cell.box) / radius)).astype(np.int64)
    limit = max(len(right), 27)
    while np.prod(bins) > limit:
        bins[np.argmax(bins)] //= 2
    inverse = np.linalg.inv(cell.box)

    def bin_of(atoms):
        # Only the searched atoms are binned, never the whole frame.
        fractional = positions[atoms] @ inverse
        return np.minimum(((fractional - np.floor(fractional)) * bins).astype(np.int64), bins - 1)

    census = np.zeros(bins, dtype=np.int64)
    np.add.at(census, tuple(bin_of(right).T), 1)
    for axis, size in enumerate(bins):
        census = (np.repeat(census.sum(axis=axis, keepdims=True), size, axis=axis) if size < 3 else
                  census + np.roll(census, 1, axis=axis) + np.roll(census, -1, axis=axis))
    return census[tuple(bin_of(left).T)]


def contact_pairs(cell, positions, left, right, *, cutoff, scratch_bytes, unordered=False):
    """Yield every exact minimum-image hit of ``left`` × ``right`` within ``cutoff`` Å.

    ``left`` and ``right`` are ordered topology atom indices. Each yielded
    chunk is ``(li, ri, d2)``: int64 positions into ``left`` and ``right`` and
    float64 squared minimum-image distances in Å², inclusive of ``cutoff``.
    Chunks are sized before the search so that their candidate bound fits
    ``scratch_bytes``; a single atom whose bound exceeds it is refused. An
    atom never pairs with itself; ``unordered`` keeps each identical-set atom
    pair once. The search radius must stay below half the narrowest cell
    width, where the minimum image is unique. ``cell.box`` must be in the
    MDAnalysis standard orientation used by trajectory readers.
    """
    if not len(left) or not len(right):
        return
    radius = cutoff + _guard(cell, positions, cutoff, (left, right))
    if radius >= _widths(cell.box).min() / 2:
        raise ValueError(f"A {cutoff} Å contact cutoff needs a periodic cell wider than {2 * radius:.3f} Å")
    dimensions = triclinic_box(*cell.box)
    if not np.allclose(triclinic_vectors(dimensions), cell.box, rtol=0, atol=1e-6 * float(np.abs(cell.box).max())):
        raise ValueError("Contact search requires the standard triclinic cell orientation")
    capacity = scratch_bytes // CANDIDATE_BYTES
    # The census radius adds the float32 slack of the grid's own distance test.
    bounds = candidate_bounds(cell, positions, left, right, radius * (1 + 1e-4) + 1e-3)
    if bounds.max() > capacity:
        raise ValueError(f"A contact site has {int(bounds.max())} grid candidates; the contact scratch budget "
                         f"allows {capacity}. Raise budget_bytes or narrow the selections")
    grid = FastNS(radius, positions[right].astype(np.float32), dimensions.astype(np.float32), pbc=True)
    square = cutoff ** 2
    start, total = 0, np.cumsum(bounds)
    while start < len(left):
        stop = int(np.searchsorted(total, (total[start - 1] if start else 0) + capacity, side="right"))
        pairs = grid.search(positions[left[start:stop]].astype(np.float32)).get_pairs()
        li = pairs[:, 0].astype(np.int64) + start
        ri = pairs[:, 1].astype(np.int64)
        del pairs
        keep = left[li] < right[ri] if unordered else left[li] != right[ri]
        li, ri = li[keep], ri[keep]
        vectors = cell.minimum_image(positions[right[ri]] - positions[left[li]])
        d2 = np.einsum("ij,ij->i", vectors, vectors)
        del vectors
        keep = d2 <= square
        li, ri, d2 = li[keep], ri[keep], d2[keep]
        del keep
        # Only the chunk's exact hits stay alive while reductions consume them.
        yield li, ri, d2
        start = stop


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
    if molecular:
        labels = table.molecule_type[atoms].astype(str)
    elif kind == "union":
        labels = np.full(len(atoms), "union")
    else:
        keys = residue_keys(table, identities)
        labels = np.array([keys[int(r)] for r in identities], dtype=str)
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

    A residue × molecular-type pair is a self pair when the residue belongs
    to that bonded molecule. Self pairs are excluded from hits and possible
    pairs alike, so each residue counts only other molecules of a type.

    ``exclude_neighbors`` removes residue pairs of one labelled chain whose
    biological resids differ by at most that many, from hits and possible
    pairs alike. It needs unique resids without insertion codes per chain.
    """

    def __init__(self, table, left, right, options, *, budget_bytes):
        kinds, requested = tuple(options["axis_kinds"]), options.get("axis_groups", ((), ()))
        exclude_neighbors = options["exclude_neighbors"]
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
            sequence_positions(table, np.union1d(left, right))
            self.left_chain, self.left_number = sequence_positions(table, left)
            self.right_chain, self.right_number = sequence_positions(table, right)
            for names, codes, chains, numbers in ((left_names, self.left_code, self.left_chain, self.left_number),
                                                  (right_names, self.right_code, self.right_chain,
                                                   self.right_number)):
                self.residue.update(zip((names[c] for c in codes), zip(chains.tolist(), numbers.tolist())))
        self.self_pairs = Counter()
        if not self.same_kind:
            self.left_owner, self.right_owner = table.molecule_id[left], table.molecule_id[right]
            owners = [_owners(owner, entity, codes, names) for owner, entity, codes, names in (
                (self.left_owner, self.left_entity, self.left_code, left_names),
                (self.right_owner, self.right_entity, self.right_code, right_names))]
            for molecule in owners[0].keys() & owners[1].keys():
                self.self_pairs.update((a, b) for a in owners[0][molecule] for b in owners[1][molecule])
        n_left, n_right = len(left_names), len(right_names)
        if (n_left * (n_left + 1) // 2 if self.unordered else n_left * n_right) * GROUP_BYTES > budget_bytes:
            raise ValueError("Eligible pair groups exceed the reduction's share of the frame budget")
        self.groups = tuple((a, b) for a in left_names for b in right_names if not self.unordered or a <= b)
        self.index = {group: i for i, group in enumerate(self.groups)}
        lookup = np.full((n_left, n_right), -1, dtype=np.int64)
        for i, a in enumerate(left_names):
            for j, b in enumerate(right_names):
                lookup[i, j] = self.index.get((a, b), self.index.get((b, a), -1))
        self.lookup = lookup
        self.possible = np.array([self._possible(a, b) for a, b in self.groups], dtype=np.int64)
        self.span = int(table.atom_index.size) + 1
        self.max_pairs = max(1, (budget_bytes - len(self.groups) * GROUP_BYTES) // ROW_BYTES)

    def _possible(self, a, b):
        n_a, n_b = self.left_counts[a], self.right_counts[b]
        if self.unordered and a == b:
            return n_a * (n_a - 1) // 2
        if self.exclude and n_a and n_b and self._excluded(*self.residue[a], *self.residue[b]):
            return 0
        return n_a * n_b - self.self_pairs[a, b]

    def _excluded(self, chain_a, a, chain_b, b):
        return (chain_a == chain_b) & (np.abs(a - b) <= self.exclude)

    def tally(self):
        """Empty frame accumulator: atom-pair counts and distinct (pair code, group) rows."""
        return [np.zeros(len(self.groups), dtype=np.int64), np.empty(0, np.int64), np.empty(0, np.int64)]

    def add(self, tally, li, ri):
        """Accumulate one chunk of exact hits, given as positions into left and right."""
        a, b = self.left_entity[li], self.right_entity[ri]
        ga, gb = self.left_code[li], self.right_code[ri]
        if self.same_kind:
            keep = a != b
        else:
            owner = self.left_owner[li]
            keep = (owner < 0) | (owner != self.right_owner[ri])
        if self.exclude:
            keep &= ~self._excluded(self.left_chain[li], self.left_number[li],
                                    self.right_chain[ri], self.right_number[ri])
        a, b, ga, gb = a[keep], b[keep], ga[keep], gb[keep]
        if self.unordered:
            swap = a > b
            a, b = np.where(swap, b, a), np.where(swap, a, b)
            ga, gb = np.where(swap, gb, ga), np.where(swap, ga, gb)
        groups = self.lookup[ga, gb]
        tally[0] += np.bincount(groups, minlength=len(self.groups))
        codes, first = np.unique(np.concatenate([tally[1], a * self.span + b]), return_index=True)
        if len(codes) > self.max_pairs:
            raise ValueError("Observed physical pair identities exceed the reduction's share of the frame budget")
        tally[1], tally[2] = codes, np.concatenate([tally[2], groups])[first]

    def counts(self, tally):
        """Atom-pair multiplicity and distinct physical pairs per group."""
        return tally[0], np.bincount(tally[2], minlength=len(self.groups))

    def batches(self, entries, rows, grid):
        """Emit each pair estimator's roles on its shared eligible pair axes."""
        return _batches(self, entries, rows, grid)


def sequence_positions(table, atoms):
    """Per-atom chain label and biological resid for sequence-neighbor exclusions.

    Every residue needs a chain or segment label and a resid without an
    insertion code, and one chain/resid identifies one topology residue, so
    sequence separation never falls back to topology order.
    """
    keys = table.residue_key[atoms]
    if any(key.startswith("?:") for key in keys.tolist()):
        raise ValueError("Sequence-neighbor exclusions need chain or segment labels on every residue")
    if any(not key.rsplit(":", 1)[-1].lstrip("-").isdigit() for key in set(keys.tolist())):
        raise ValueError("Sequence-neighbor exclusions need resids without insertion codes")
    chains, numbers = table.chain_id[atoms], table.residue_number[atoms]
    owners = {}
    for residue, chain, number in zip(table.residue_index[atoms].tolist(), chains.tolist(), numbers.tolist()):
        if owners.setdefault((chain, number), residue) != residue:
            raise ValueError("Sequence-neighbor exclusions need one biological resid per residue in each chain")
    return chains, numbers


def _owners(owner, entity, codes, names):
    """Labels of each bonded molecule's axis entities; an entity lies in one molecule."""
    seen, owners = {}, {}
    for molecule, item, code in zip(owner.tolist(), entity.tolist(), codes.tolist()):
        if seen.setdefault(item, molecule) != molecule:
            raise ValueError("A residue contact entity must lie within one bonded molecule")
        if molecule >= 0:
            owners.setdefault(molecule, {})[item] = names[code]
    return {molecule: list(items.values()) for molecule, items in owners.items()}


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
        left, self.right, *reference = (selection.atom_indices for selection in entries[0][2].selections)
        # A matched local reference region is searched with its target in one pass.
        self.reference = reference[0] if reference else None
        self.left = left if self.reference is None else np.union1d(left, self.reference)
        if self.reference is not None and np.intersect1d(left, self.reference).size:
            raise ValueError("A matched local reference region must be disjoint from its target")
        # One search serves every request, so it runs within the smallest declared budget.
        self.budget = min(json.loads(dict(request.resources)["budget_bytes"]) for request, *_ in entries)
        members = {}
        for request, binding, bound, reduction in entries:
            members.setdefault((request.criterion_values, reduction), []).append((request, binding, bound))
        # Every reduction is live during each frame, so they divide the reduction share.
        self.shares = budget_shares(self.budget, len(members))
        if (len(self.left) + len(self.right)) * SITE_BYTES > self.shares["sites"]:
            raise ValueError(f"Contact search structures for {len(self.left) + len(self.right)} atoms exceed the "
                             f"site share ({self.shares['sites']} bytes) of the budget")
        self.reductions = []
        for (criterion, reduction), grouped in members.items():
            options = {key: json.loads(value) for key, value in criterion}
            extra = {} if self.reference is None else {"reference": self.reference}
            self.reductions.append((options, reduction(table, self.left, self.right, options,
                                                       budget_bytes=self.shares["reduction"], **extra), grouped, []))
        self.max_frames = retained_frames(self.shares, [len(r.groups) for _, r, _, _ in self.reductions])
        self.keys = tuple(request.key for _, _, grouped, _ in self.reductions for request, _, _ in grouped)
        self.cutoff = max(options["cutoff_A"] for options, *_ in self.reductions)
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
                retain(rows, None, self.max_frames)
            return
        tallies = [reduction.tally() for _, reduction, _, _ in self.reductions]
        for li, ri, d2 in contact_pairs(cell, frame.positions, self.left, self.right,
                                        cutoff=self.cutoff, scratch_bytes=self.shares["candidates"],
                                        unordered=self.unordered):
            for (options, reduction, _, _), tally in zip(self.reductions, tallies):
                square = options["cutoff_A"] ** 2
                keep = d2 <= square if options["inclusive"] else d2 < square
                reduction.add(tally, li[keep], ri[keep])
        for (_, reduction, _, rows), tally in zip(self.reductions, tallies):
            retain(rows, reduction.counts(tally), self.max_frames)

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
    payload = {"physical_pair_count": counts, "atom_pair_count": atom_counts,
               "observed_possible_pairs": np.broadcast_to(pairs.possible, shape),
               "contact_total": np.broadcast_to(counts.sum(axis=1)[:, None], shape),
               "possible_total": np.full(shape, pairs.possible.sum(), dtype=np.int64),
               "incidence_count": counts * np.array([2 if pairs.unordered and a == b else 1 for a, b in groups])}
    for request, binding, _ in entries:
        estimator = request.key.estimator_id
        columns, keys = slice(None), groups
        if estimator == "contact_neighbors_per_entity" and pairs.unordered:
            # Directed reference × partner incidences of the unordered pairs.
            keys = tuple((a, b) for a in sorted(pairs.left_counts) for b in sorted(pairs.right_counts))
            columns = [pairs.index[min(a, b), max(a, b)] for a, b in keys]
        role_state = state[:, columns]
        support = role_state == ObservationState.OBSERVED
        for role in estimator_definition(estimator).required_evidence_roles:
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
