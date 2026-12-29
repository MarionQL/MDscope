"""Exact periodic contact hits and their grouped physical-pair reductions.

``contact_pairs`` is the one geometric search of the contact family. Grid
candidates are only a superset: every candidate is re-measured in float64
with the canonical minimum image and filtered exactly, so hits found at one
cutoff can be filtered exactly to any smaller cutoff or either equality
convention. ``PairReduction`` keeps atom-pair multiplicity, distinct physical
entity pairs and possible-pair exposures apart on one topology-bound grouping.

Memory is sized from the process allowance (``core.resources.Allowance``),
shared with every other live observer. Each candidate chunk is one
computational batch: ``candidate_bounds`` gives every left atom an upper
bound on its grid candidates from a periodic bin census of the right atoms,
and the search proceeds in chunks whose summed bound fits the batch. The
eligible-group tables a reduction keeps for the whole stream are reserved
before they are built. Frame rows are retained until the stream flushes
them, which it does as often as the rows of all live observers together
require (``frame_bytes``).
"""

from collections import Counter
import functools
import json

from MDAnalysis.lib.mdamath import triclinic_box, triclinic_vectors
from MDAnalysis.lib.nsgrid import FastNS
import numpy as np

from ...contracts.measurements import estimator_definition
from ...contracts.outputs import EvidenceBatch, ObservationState
from ...core.molecules import residue_keys
from ...core.periodic import PeriodicCell
from ...core.resources import MemoryLimitError

_NEGATIVE = {("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2")}
_POSITIVE = {("LYS", "NZ"), ("ARG", "NH1"), ("ARG", "NH2")}


class UndefinedGeometry(ValueError):
    """A frame's coordinates leave a contact criterion undefined; the frame stays a missing observation."""


def guard_band(cutoff, scale):
    """The candidate band beyond ``cutoff`` at a coordinate and cell ``scale`` in Å."""
    return cutoff * 1e-6 + 1e-3 + 1e-5 * scale


def _guard(cell, cutoff):
    # Grid candidates are computed in float32 from primary-cell coordinates
    # (``PeriodicCell.wrap``), so the band exceeds that rounding at the cell's
    # own scale whatever the stored image; it widens candidates, never hits.
    return guard_band(cutoff, float(np.abs(cell.box).sum(axis=0).max()))


# Bytes held per grid candidate: FastNS pair indices and distance, the exact
# float64 re-measurement and the reduction's transient copies (search
# temporaries are released before reductions run). FastNS's native result
# buffers (about 90 B per pair, released when its search returns) are
# within this estimate.
CANDIDATE_BYTES = 160
# Bytes per searched atom of the candidate census and grid; RDF still sizes its own search with it.
SITE_BYTES = 384
# Bytes per reduction group kept for the stream (labels, lookup, possible
# pairs, self-pair counts) and per accumulated identity row of one frame (its
# int64 code and the concatenation and deduplication copies).
GROUP_BYTES, ROW_BYTES = 256, 64
# Bytes per excluded entity pair while possible pairs are counted at
# construction (positions, gathered labels, role classes, masks).
EXCLUSION_BYTES = 64
# Bytes per group per retained frame: its row until the flush and the flush
# payload built from it (counts, states, eligibility and per-role copies).
FRAME_BYTES = 96
_NARROW = "Run with more memory, or narrow the selections or the declared group axes."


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


def contact_pairs(cell, positions, left, right, *, cutoff, scratch_bytes, limit_bytes=None, unordered=False,
                  remedy="Run with more memory, or narrow the selections or the cutoff"):
    """Yield every exact minimum-image hit of ``left`` × ``right`` within ``cutoff`` Å.

    ``left`` and ``right`` are ordered topology atom indices. Each yielded
    chunk is ``(li, ri, d2)``: int64 positions into ``left`` and ``right`` and
    float64 squared minimum-image distances in Å², inclusive of ``cutoff``.
    Chunks are sized before the search so that their candidate bound fits
    ``scratch_bytes``. Work divides only between atoms, so a single atom whose
    bound exceeds it is searched alone, in a chunk of its own, when that fits
    ``limit_bytes`` (what one indivisible batch may use now, or a callable
    returning it, evaluated before each such chunk so that it can deduct what
    the caller holds live; ``scratch_bytes`` if omitted), and is refused,
    before allocation, otherwise. Other atoms are still packed within
    ``scratch_bytes``. An
    atom never pairs with itself; ``unordered`` keeps each identical-set atom
    pair once. The search radius must stay below half the narrowest cell
    width, where the minimum image is unique. ``cell.box`` must be in the
    MDAnalysis standard orientation used by trajectory readers.
    """
    if not len(left) or not len(right):
        return
    radius = cutoff + _guard(cell, cutoff)
    if radius >= _widths(cell.box).min() / 2:
        raise ValueError(f"A {cutoff} Å contact cutoff needs a periodic cell wider than {2 * radius:.3f} Å")
    dimensions = triclinic_box(*cell.box)
    if not np.allclose(triclinic_vectors(dimensions), cell.box, rtol=0, atol=1e-6 * float(np.abs(cell.box).max())):
        raise ValueError("Contact search requires the standard triclinic cell orientation")
    capacity = scratch_bytes // CANDIDATE_BYTES
    # The census radius adds the float32 slack of the grid's own distance test.
    bounds = candidate_bounds(cell, positions, left, right, radius * (1 + 1e-4) + 1e-3)

    def alone(candidates):
        # An oversized site's own chunk, refused unless it fits what one batch may use now.
        limit = (scratch_bytes if limit_bytes is None else limit_bytes() if callable(limit_bytes)
                 else limit_bytes) // CANDIDATE_BYTES
        if candidates > limit:
            raise MemoryLimitError(f"A contact site has {candidates} grid candidates; one candidate batch holds "
                                   f"{max(capacity, limit)}. {remedy}")

    if int(bounds.max()) > capacity:
        alone(int(bounds.max()))
    # Every searched coordinate enters the float32 grid in the primary cell: equivalent images (wrapped,
    # whole, lattice-translated or far unwrapped) give the same candidates. Hits are re-measured below from
    # the stored float64 differences.
    grid = FastNS(radius, cell.wrap(positions[right]).astype(np.float32), dimensions.astype(np.float32), pbc=True)
    square = cutoff ** 2
    start, total = 0, np.cumsum(bounds)
    while start < len(left):
        stop = int(np.searchsorted(total, (total[start - 1] if start else 0) + capacity, side="right"))
        if stop == start:
            # This site alone exceeds the packing share: it is searched by itself.
            alone(int(bounds[start]))
            stop = start + 1
        pairs = grid.search(cell.wrap(positions[left[start:stop]]).astype(np.float32)).get_pairs()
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


# Optional per-atom role bits: an entity pair can interact only when one side
# donates (bit 1) to an acceptor (bit 2) of the other. Without roles every
# entity is class 0 and every pair of classes is compatible.
DONOR, ACCEPTOR = 1, 2
_CLASSES = np.arange(4)
FACING = ((((_CLASSES[:, None] & DONOR) > 0) & ((_CLASSES & ACCEPTOR) > 0))
          | (((_CLASSES[:, None] & ACCEPTOR) > 0) & ((_CLASSES & DONOR) > 0)))
_ANY = np.ones((4, 4), dtype=bool)


def _entity_kind(kind):
    return "molecule" if kind == "molecular_type" else "residue"


def _entities(table, atoms, entity, code, bits):
    """Distinct entities: label code, role class (union of their atoms' bits), owner molecule and an atom row."""
    ids, first, inverse = np.unique(entity, return_index=True, return_inverse=True)
    classes = np.zeros(len(ids), dtype=np.int64)
    np.bitwise_or.at(classes, inverse.ravel(), bits)
    owner = table.molecule_id[atoms]
    if np.unique(np.column_stack([entity, owner]), axis=0).shape[0] != len(ids):
        raise ValueError("A residue contact entity must lie within one bonded molecule")
    return ids, code[first], classes, owner[first], first


def merge_codes(held, codes):
    """Sorted distinct union of sorted distinct ``held`` and the new ``codes``.

    Searching the held codes instead of re-deduplicating them keeps one
    frame's accumulation linear in its identities, however many candidate
    batches the allowance splits that frame into.
    """
    codes = np.unique(codes)
    at = np.searchsorted(held, codes)
    new = (at == len(held)) | (held[np.minimum(at, len(held) - 1)] != codes) if len(held) else np.ones(len(codes), bool)
    return np.insert(held, at[new], codes[new])


def _pair_shape(left, right, kinds):
    """How the axes combine: ``(identical atoms, participation profile, right axis kind, unordered pairs)``."""
    identical = np.array_equal(left, right) and bool(len(left))
    participation = identical and kinds[1] == "union"
    right_kind = kinds[0] if participation else kinds[1]
    return identical, participation, right_kind, identical and kinds[0] == right_kind


def _group_total(n_left, n_right, participation, unordered):
    return n_left if participation else n_left * (n_left + 1) // 2 if unordered else n_left * n_right


def pair_group_count(table, left, right, options):
    """The number of groups ``PairReduction`` keeps evidence for, counted without building them."""
    kinds, requested = tuple(options["axis_kinds"]), options.get("axis_groups", ((), ()))
    _, participation, right_kind, unordered = _pair_shape(left, right, kinds)
    names = [_axis(table, atoms, kind, labels)[2]
             for atoms, kind, labels in zip((left, right), (kinds[0], right_kind), requested)]
    return _group_total(len(names[0]), len(names[1]), participation, unordered)


def coarser_axes(table, left, right, options, limit):
    """Axis kinds that ``PairReduction`` accepts for these atoms with few enough groups, or ``None``.

    Residue axes become molecular types: both pair axes of identical sets,
    which must stay alike, and otherwise the axis with more residues first,
    until at most about ``limit`` groups remain. A sequence exclusion is
    defined only between residues, so it leaves nothing to coarsen.
    """
    kinds = list(options["axis_kinds"])
    if options["exclude_neighbors"]:
        return None
    if _pair_shape(left, right, kinds)[0]:
        return ["molecular_type", "union" if kinds[1] == "union" else "molecular_type"]
    sizes = [np.unique(table.residue_index[atoms]).size if kind == "residue" else 1
             for atoms, kind in zip((left, right), kinds)]
    for side in sorted((0, 1), key=lambda side: -sizes[side]):
        if sizes[0] * sizes[1] > limit:
            kinds[side], sizes[side] = "molecular_type", 1
    return kinds


class PairReduction:
    """One topology-bound pair population, its criterion and exact grouped exposures.

    Identical left and right sets form unordered pairs: physical self pairs
    are excluded, each unordered pair counts once and a same-type pair has
    ``N(N-1)/2`` possible pairs. Otherwise the populations must be physically
    disjoint and pairs are ordered left × right with ``N_A N_B`` possible pairs.
    A ``union`` axis is one label over residue entities.

    A ``union`` partner axis on identical sets is a participation profile:
    groups are ``(label, "union")`` and each pair is incident once on each
    distinct label it touches, so a pair between two reported labels counts
    for both and the profile does not sum to the selection-wide total.

    A residue × molecular-type pair is a self pair when the residue belongs
    to that bonded molecule. Self pairs are excluded from hits and possible
    pairs alike, so each residue counts only other molecules of a type.

    ``exclude_neighbors`` removes residue pairs of one labelled chain whose
    biological resids differ by at most that many, from hits and possible
    pairs alike. It needs unique resids without insertion codes per chain.

    ``roles`` (per-atom bits of left and right) restrict possible pairs to
    entity pairs with a donor facing an acceptor in either direction; a
    group with none is unavailable rather than a measured zero.
    """

    context = ("roles",)

    def __init__(self, table, left, right, options, *, allowance, roles=None):
        kinds, requested = tuple(options["axis_kinds"]), options.get("axis_groups", ((), ()))
        exclude_neighbors = options["exclude_neighbors"]
        if options["chemistry"] == "salt_bridge":
            _require_salt_bridge(table, left, right)
        identical, self.participation, right_kind, self.unordered = _pair_shape(left, right, kinds)
        self.left_entity, self.left_code, left_names, self.left_counts = _axis(table, left, kinds[0], requested[0])
        self.right_entity, self.right_code, right_names, self.right_counts = _axis(
            table, right, right_kind, requested[1])
        self.same_kind = _entity_kind(kinds[0]) == _entity_kind(right_kind)
        if not self.unordered and (np.intersect1d(left, right).size or (
                self.same_kind and np.intersect1d(self.left_entity, self.right_entity).size)):
            raise ValueError("Pair populations must be exact identical sets or disjoint physical populations")
        if exclude_neighbors and not (self.same_kind and _entity_kind(kinds[0]) == "residue"):
            raise ValueError("Sequence-neighbor exclusions apply to residue entities on both axes")
        self.exclude = exclude_neighbors
        if exclude_neighbors:
            sequence_positions(table, np.union1d(left, right))
            self.left_chain, self.left_number = sequence_positions(table, left)
            self.right_chain, self.right_number = sequence_positions(table, right)
        self.left_owner, self.right_owner = table.molecule_id[left], table.molecule_id[right]
        n_left, n_right = len(left_names), len(right_names)
        size = _group_total(n_left, n_right, self.participation, self.unordered)
        allowance.reserve(f"{size} eligible pair groups", size * GROUP_BYTES, _NARROW)
        if self.participation:
            self.groups = tuple((a, "union") for a in left_names)
        else:
            self.groups = tuple((a, b) for a in left_names for b in right_names if not self.unordered or a <= b)
            self.index = {group: i for i, group in enumerate(self.groups)}
            lookup = np.full((n_left, n_right), -1, dtype=np.int64)
            for i, a in enumerate(left_names):
                for j, b in enumerate(right_names):
                    lookup[i, j] = self.index.get((a, b), self.index.get((b, a), -1))
            self.lookup = lookup
        self.span = int(table.atom_index.size) + 1
        if self.span * self.span * max(1, len(self.groups)) >= 1 << 62:
            raise ValueError("Physical pair identity codes exceed 64-bit integers")
        bits = roles if roles is not None else (np.zeros(len(left), np.int64), np.zeros(len(right), np.int64))
        self.possible = self._possible(table, (left, right), bits, FACING if roles is not None else _ANY,
                                       (n_left, n_right), allowance)
        self.allowance = allowance

    def _incident(self, ga, gb, code):
        """Each pair's group and identity code; a participation pair also counts for its partner's distinct label."""
        if not self.participation:
            return self.lookup[ga, gb], code
        other = gb != ga
        return np.concatenate([ga, gb[other]]), np.concatenate([code, code[other]])

    def _possible(self, table, atoms, bits, compatible, sizes, allowance):
        """Exact possible entity pairs per group: compatible role classes, less self and neighbor exclusions.

        Counts come from each label's census of entity role classes; only the
        excluded entity pairs are enumerated, in chunks sized to one batch of
        ``allowance`` before they are allocated.
        """
        sides = [_entities(table, a, e, c, b) for a, e, c, b in (
            (atoms[0], self.left_entity, self.left_code, bits[0]),
            (atoms[1], self.right_entity, self.right_code, bits[1]))]
        census = []
        for (_, codes, classes, _, _), size in zip(sides, sizes):
            census.append(np.zeros((size, 4), dtype=np.int64))
            np.add.at(census[-1], (codes, classes), 1)
        # Label × role-class censuses: the directed reference populations are derived from them on use.
        self._census, self._compatible = census, compatible
        weight = census[0] @ compatible.astype(np.int64)
        # Same-label unordered pairs of distinct entities.
        same = ((weight * census[0]).sum(axis=1) - census[0] @ np.diag(compatible).astype(np.int64)) // 2
        if self.participation:
            possible = (weight * (census[1].sum(axis=0) - census[0])).sum(axis=1) + same
        else:
            order = [{name: i for i, name in enumerate(sorted(counts))} for counts in (self.left_counts,
                                                                                    self.right_counts)]
            ga = np.array([order[0][a] for a, _ in self.groups], dtype=np.int64)
            gb = np.array([order[1][b] for _, b in self.groups], dtype=np.int64)
            possible = (weight[ga] * census[1][gb]).sum(axis=1)
            if self.unordered:
                possible = np.where(ga == gb, same[ga], possible)
        possible = possible.astype(np.int64)
        # Excluded entity pairs that would otherwise be possible.
        (_, l_codes, l_class, _, _), (_, r_codes, r_class, _, _) = sides
        for i, j in self._exclusion_pairs(sides, allowance):
            keep = compatible[l_class[i], r_class[j]]
            groups, _ = self._incident(l_codes[i][keep], r_codes[j][keep], np.zeros(int(keep.sum()), np.int64))
            possible -= np.bincount(groups, minlength=len(self.groups))
            del i, j, keep, groups
        return possible

    def _exclusion_pairs(self, sides, allowance):
        """Yield ``(left, right)`` entity positions removed by self or sequence exclusions, in bounded chunks.

        A residue × molecule axis pair excludes a residue and its own
        molecule; a sequence exclusion pairs each left residue with at most
        ``2 exclude_neighbors + 1`` right residues. Chunk sizes are fixed from
        these counts before any pair array is built.
        """
        if self.same_kind and not self.exclude:
            return
        (l_ids, _, _, l_owner, l_first), (r_ids, _, _, r_owner, r_first) = sides
        fixed = (len(l_ids) + len(r_ids)) * EXCLUSION_BYTES
        # An indivisible unit may use the whole batch; chunks take a bounded share of it.
        limit = (allowance.batch - fixed) // EXCLUSION_BYTES
        capacity = allowance.scratch(fixed) // EXCLUSION_BYTES
        if not self.same_kind:
            order = np.argsort(r_owner, kind="stable")
            ranked = r_owner[order]
            lo = np.searchsorted(ranked, l_owner, "left")
            size = np.where(l_owner >= 0, np.searchsorted(ranked, l_owner, "right") - lo, 0)
            if size.max(initial=0) > limit:
                allowance.refuse(f"Self-pair exclusions of {int(size.max())} entities of one molecule",
                                 EXCLUSION_BYTES * (int(size.max()) + len(l_ids) + len(r_ids)), _NARROW)
            allowance.require_batch("Self-pair exclusions", EXCLUSION_BYTES * (int(size.max(initial=0)) + len(l_ids)
                                                                + len(r_ids)), _NARROW)
            capacity = max(capacity, int(size.max(initial=0)))
            ends = np.cumsum(size)
            start = 0 if ends.size and ends[-1] else len(size)
            while start < len(size):
                stop = max(start + 1, int(np.searchsorted(ends, (ends[start - 1] if start else 0) + capacity,
                                                          "right")))
                counts = size[start:stop]
                i = np.repeat(np.arange(start, stop), counts)
                offset = np.arange(len(i)) - np.repeat(np.cumsum(counts) - counts, counts)
                yield i, order[np.repeat(lo[start:stop], counts) + offset]
                start = stop
            return
        if limit < 1:
            allowance.refuse("Sequence-neighbor exclusions", EXCLUSION_BYTES * (len(l_ids) + len(r_ids) + 1), _NARROW)
        allowance.require_batch("Sequence-neighbor exclusions", fixed + EXCLUSION_BYTES, _NARROW)
        capacity = max(1, capacity)
        # Residues keyed by (chain, resid): one biological residue per key (sequence_positions).
        chains, chain_code = np.unique(np.r_[self.left_chain[l_first], self.right_chain[r_first]],
                                       return_inverse=True)
        numbers = np.r_[self.left_number[l_first], self.right_number[r_first]].astype(np.int64)
        width = int(numbers.max() - numbers.min()) + 2 * self.exclude + 1
        key = chain_code.ravel().astype(np.int64) * width + (numbers - numbers.min() + self.exclude)
        l_key, r_key = key[:len(l_ids)], key[len(l_ids):]
        order = np.argsort(r_key, kind="stable")
        ranked = r_key[order]
        for offset in range(-self.exclude, self.exclude + 1):
            for start in range(0, len(l_ids), capacity):
                i = np.arange(start, min(start + capacity, len(l_ids)))
                query = l_key[i] + offset
                at = np.minimum(np.searchsorted(ranked, query), len(ranked) - 1)
                j = order[at]
                keep = (ranked[at] == query) & (l_ids[i] != r_ids[j])
                if self.unordered:
                    keep &= l_ids[i] < r_ids[j]
                yield i[keep], j[keep]

    @functools.cached_property
    def reference(self):
        """Directed reference populations, ``(left label, right label)``: entities of the left label with a
        compatible partner entity of the right label other than themselves.

        Only type × type incidence estimators read it, so it is built on first
        use as one label × label matrix (within the groups' share), never for
        participation profiles.
        """
        left, right = self._census
        reach = right @ self._compatible.T.astype(np.int64)
        reference = left @ (reach > 0).T.astype(np.int64)
        if self.unordered:
            # A same-label entity is not its own partner: discount its own compatible class.
            own = (reach - np.diag(self._compatible).astype(np.int64)) > 0
            reference[np.diag_indices_from(reference)] = (left * own).sum(axis=1)
        return reference

    def _excluded(self, chain_a, a, chain_b, b):
        return (chain_a == chain_b) & (np.abs(a - b) <= self.exclude)

    def tally(self):
        """Empty frame accumulator: pair multiplicity per group and distinct (pair, group) identity codes."""
        return [np.zeros(len(self.groups), dtype=np.int64), np.empty(0, np.int64)]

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
        groups, codes = self._incident(ga, gb, a * self.span + b)
        tally[0] += np.bincount(groups, minlength=len(self.groups))
        tally[1] = merge_codes(tally[1], codes * len(self.groups) + groups)

    observed = "physical pair identities"

    @staticmethod
    def tally_rows(tally):
        """Identity rows a frame's tally holds (its group multiplicities are fixed and small)."""
        return len(tally[1])

    def counts(self, tally, free=None):
        """Pair multiplicity and distinct physical pairs per group."""
        return tally[0], np.bincount(tally[1] % len(self.groups), minlength=len(self.groups))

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

    Memory comes from ``allowance``, shared with every other live
    observer: the reductions reserve their group tables from it, one frame's
    search (its per-atom census and grid, then each candidate chunk) is one
    batch of it, and ``frame_bytes`` tells the stream how much one retained
    frame of every reduction's rows and flush payload holds.
    """

    coordinate_role = "source"

    def __init__(self, entries, table, allowance):
        selections = {item.selection.id: item.atom_indices for item in entries[0][2].selections}
        left, self.right = selections["left"], selections["right"]
        # A matched local reference region is searched with its target in one pass.
        self.reference = selections.get("reference")
        self.left = left if self.reference is None else np.union1d(left, self.reference)
        if self.reference is not None and np.intersect1d(left, self.reference).size:
            raise ValueError("A matched local reference region must be disjoint from its target")
        extra = self._bind(table, selections)
        members = {}
        for request, binding, bound, reduction in entries:
            members.setdefault((request.criterion_values, reduction), []).append((request, binding, bound))
        # A frame's per-atom search structures and at least one site's candidates form one batch.
        sites = (len(self.left) + len(self.right)) * SITE_BYTES
        allowance.require_batch(f"The contact search over {len(self.left) + len(self.right)} atoms",
                                sites + CANDIDATE_BYTES, "Run with more memory or narrow the selections.")
        self.allowance = allowance
        self.reductions = []
        for (criterion, reduction), grouped in members.items():
            options = {key: json.loads(value) for key, value in criterion}
            # Each reduction receives the search context it declares.
            context = {name: value for name, value in extra.items() if name in reduction.context}
            self.reductions.append((options, reduction(table, self.left, self.right, options,
                                                       allowance=allowance, **context), grouped, []))
        self.site_bytes, self.live = sites, 0
        self.frame_bytes = FRAME_BYTES * sum(len(reduction.groups) for _, reduction, _, _ in self.reductions)
        self.keys = tuple(request.key for _, _, grouped, _ in self.reductions for request, _, _ in grouped)
        self.cutoff = max(options["cutoff_A"] for options, *_ in self.reductions)
        self.unordered = np.array_equal(self.left, self.right)

    def _bind(self, table, selections):
        """Keyword arguments every reduction of this search receives."""
        return {} if self.reference is None else {"reference": self.reference}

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
        self.live = 0
        try:
            for li, ri, qualification in self._hits(cell, frame.positions):
                for (options, reduction, _, _), tally in zip(self.reductions, tallies):
                    keep = self._qualifies(options, qualification)
                    self._reduce(reduction, tally, li[keep], ri[keep], qualification, keep)
                    self._bound(tallies, reduction, tally)
        except UndefinedGeometry:
            # Coordinates that cannot define the criterion leave the frame unobserved.
            for *_, rows in self.reductions:
                rows.append(None)
            return
        for (_, reduction, _, rows), tally in zip(self.reductions, tallies):
            # Every criterion's tally stays live until the frame is counted: a join expansion takes what is left.
            free = self.allowance.spare - ROW_BYTES * sum(r.tally_rows(t) for (_, r, _, _), t
                                                           in zip(self.reductions, tallies))
            rows.append(reduction.counts(tally, free))

    def _bound(self, tallies, reduction, tally):
        """Refuse a frame whose tallies, over every criterion of this search together, outgrow ``spare``."""
        live = self.live = ROW_BYTES * sum(r.tally_rows(t) for (_, r, _, _), t in zip(self.reductions, tallies))
        if live > self.allowance.spare:
            rows = reduction.tally_rows(tally)
            others = live - ROW_BYTES * rows
            self.allowance.refuse(f"One frame's {rows} observed {reduction.observed}"
                                  + (f" (with {others / 1024:.1f} KiB held by the search's other criteria)"
                                     if others else ""), live, _NARROW)

    def _hits(self, cell, positions):
        """Exact left × right hits at the largest cutoff, with squared distances."""
        return contact_pairs(cell, positions, self.left, self.right, cutoff=self.cutoff,
                             scratch_bytes=self.candidate_bytes(), limit_bytes=self.candidate_limit,
                             unordered=self.unordered)

    def candidate_limit(self):
        """What one oversized site's candidates may use now: the batch less the sites and the live tallies."""
        return self.allowance.batch - self.site_bytes - self.live

    def candidate_bytes(self):
        """Candidate chunks of this frame: a bounded share of what the retained rows and tables leave."""
        return max(CANDIDATE_BYTES, self.allowance.scratch(self.site_bytes))

    @staticmethod
    def _reduce(reduction, tally, li, ri, qualification, keep):
        reduction.add(tally, li, ri)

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
    payload = {"physical_pair_count": counts, "atom_pair_count": atom_counts, "triplet_count": atom_counts,
               "observed_possible_pairs": np.broadcast_to(pairs.possible, shape),
               "contact_total": np.broadcast_to(counts.sum(axis=1)[:, None], shape),
               "possible_total": np.broadcast_to(pairs.possible.sum(dtype=np.int64), shape),
               "incidence_count": counts, "triplet_incidence": atom_counts}
    left, right = ({name: i for i, name in enumerate(sorted(counts))} for counts in (pairs.left_counts,
                                                                                    pairs.right_counts))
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
            values = (np.broadcast_to([pairs.reference[left[a], right[b]] for a, b in keys], shape[:1] + (len(keys),))
                      if role == "incidence_population" else support if role == "pair_eligibility"
                      else payload[role][:, columns])
            if role in ("incidence_count", "triplet_incidence") and pairs.unordered and not pairs.participation:
                # A same-type unordered pair or triplet is incident on both entities.
                values = values * [2 if a == b else 1 for a, b in keys]
            yield EvidenceBatch(binding, grid, role, unit, keys, values, role_state, support)
