"""Unique partners, touched target sites and matched local composition from exact contacts.

One reduction per target/partner criterion serves coordination counts and
occupancy, connected partner fractions, residue occlusion and composition
enrichment. It counts distinct partner entities per target group (a partner
touching several sites counts once) and distinct touched target sites per
partner group, both from the exact hits of the shared ``contact_pairs``
search, and keeps the eligible populations each ratio needs.
"""

import numpy as np

from ...contracts.measurements import estimator_definition
from ...contracts.outputs import EvidenceBatch, ObservationState
from .pairs import _ANY, FACING, GROUP_BYTES, ROW_BYTES, _axis, _require_salt_bridge, sequence_positions

REGION = "contact"
# Bytes per class-pair element of the exclusion eligibility: the exclusion
# mask and the comparison and reduction temporaries built from it. A class
# row spans its partner classes (three elements each: masks, the sequence
# difference and its absolute value), partner entities and present partner
# types (four: the type mask, its weighted counts and the broadcast indices).
ELIGIBILITY_BYTES = 8
# Bytes per target or partner atom of the eligibility class tables: the
# stacked class columns, np.unique's sorted copies and the inverse index.
CLASS_BYTES = 192
# Bytes per target unit × declared partner group retained for the whole run:
# the unit's eligible partner count (its connected-fraction denominator).
UNIT_BYTES = 8
# Bytes per target unit × declared partner group of one per-frame count chunk:
# distinct partners, connected fractions and their masks and cast temporaries.
# Units are counted in chunks of a size fixed at construction.
COUNT_BYTES = 64


class CoordinationReduction:
    """One bound target × partner-type grouping and its contact criterion.

    Targets group as ``union``, per ``residue`` or per bonded
    ``molecular_type`` population; partners are bonded ``molecular_type``
    entities or a ``union`` of residue entities. A target atom never counts
    its own partner entity (its own molecule, or its own residue for residue
    partners), and ``exclude_neighbors`` also drops partner residues of one
    labelled chain within that biological resid separation. Target and
    partner atoms may overlap only with ``exclude_neighbors``.

    Each target group is one target unit, except a population
    (``molecular_type``) target, whose units are its bonded entities.
    Denominators are the exact eligible populations after exclusions: a
    partner entity is eligible for a unit only if some pair of their atoms
    is not excluded. A group's eligible partners are those of any of its
    units, its eligible target population counts its units with at least
    one eligible partner (one for an eligible union or residue), and its
    eligible sites are the target atoms some partner can reach (for a
    population target, its eligible entities). Per frame it saves the sum of
    its units' distinct partners (a population target's distinct
    target-entity × partner-entity pairs), its occupied units, the sum of
    its units' connected fractions (each over that unit's own eligible
    partners) and its distinct touched target sites. With ``reference``
    atoms (matched local-reference composition), targets form the
    ``contact`` and ``reference`` regions. ``roles`` (per-atom bits of target
    and partner, as for ``pairs.PairReduction``) restrict eligible atom pairs
    to a donor facing an acceptor in either direction.

    Every allocation is charged to the reduction's share before it is made:
    its groups, then the per-unit denominators kept for the run and one
    per-frame count chunk of units, then the construction-time class tables,
    unit × partner-entity reach and chunked exclusion scratch (freed before
    the first frame), and finally the accumulated frame identities. Declared
    partner groups without any molecule count in the per-unit arrays but are
    never widened per class row.
    """

    context = ("reference", "roles")

    def __init__(self, table, target, partner, options, *, budget_bytes, reference=None, roles=None):
        target_kind, partner_kind = options["axis_kinds"]
        if options["chemistry"] == "salt_bridge":
            _require_salt_bridge(table, target, partner)
        target_entity, self.target_code, self.targets, _ = _axis(table, target, target_kind, ())
        if reference is not None:
            if target_kind != "union" or not np.isin(reference, target).all():
                raise ValueError("A matched local reference needs a union target region")
            self.target_code = np.isin(target, reference).astype(np.int64)
            self.targets = ["contact", "reference"]
            if np.unique(self.target_code).size != 2:
                raise ValueError("A matched local reference needs nonempty disjoint target and reference regions")
        self.partner_entity, self.partner_code, self.partners, population = _axis(
            table, partner, partner_kind, options.get("axis_groups", ((), ()))[1])
        self.symmetric = np.array_equal(target, partner)
        self.exclude = options["exclude_neighbors"]
        if np.intersect1d(target, partner).size and self.exclude is None:
            raise ValueError("Overlapping target and partner atoms require exclude_neighbors")
        # The partner-entity identity of each target atom: a target never counts itself.
        self.target_self = (table.molecule_id if partner_kind == "molecular_type" else table.residue_index)[target]
        if self.exclude is not None:
            sequence_positions(table, np.union1d(target, partner))
            self.sites = {"target": sequence_positions(table, target), "partner": sequence_positions(table, partner)}
        n_targets, n_partners = len(self.targets), len(self.partners)
        free = budget_bytes - n_targets * n_partners * GROUP_BYTES
        if free < 0:
            raise ValueError(f"{n_targets * n_partners} eligible coordination groups exceed the reduction's share "
                             f"({budget_bytes} bytes) of the frame budget; raise budget_bytes or declare fewer groups")
        self.groups = tuple((t, p) for t in self.targets for p in self.partners)
        self.population = target_kind == "molecular_type"
        self.compatible = _ANY if roles is None else FACING
        self.roles = roles if roles is not None else (np.zeros(len(target), np.int64),
                                                      np.zeros(len(partner), np.int64))
        # Target units, sorted by group then entity: a population target's entities, otherwise its groups.
        keys = np.column_stack([self.target_code, target_entity if self.population else self.target_code])
        units, self.unit = np.unique(keys, axis=0, return_inverse=True) if len(target) else (
            np.empty((0, 2), np.int64), np.empty(0, np.int64))
        self.unit = self.unit.ravel().astype(np.int64)
        self.unit_code = units[:, 0].astype(np.int64)
        # The run's per-unit denominators and one per-frame count chunk of at least one unit.
        retained = len(units) * n_partners * UNIT_BYTES
        if retained + n_partners * COUNT_BYTES > free:
            raise ValueError(f"Per-target denominators for {len(units)} target units × {n_partners} partner groups "
                             f"exceed the reduction's share of the frame budget; raise budget_bytes or narrow the "
                             "target selection or declared partner groups")
        free -= retained
        self.count_units = max(1, min(len(units), (free // 4) // (n_partners * COUNT_BYTES)))
        free -= self.count_units * n_partners * COUNT_BYTES
        self.span = int(table.atom_index.size) + 1
        if max(1, len(units) * n_partners) * self.span >= 1 << 62:
            raise ValueError("Coordination identity codes exceed 64-bit integers")
        (self.site_population, self.partner_population, self.target_population,
         self.unit_partners) = self._eligible(table, target, partner, population, free)
        self.eligible = (self.site_population > 0) & (self.partner_population > 0)
        self.max_rows = max(1, free // ROW_BYTES)

    def _eligible(self, table, target, partner, population, scratch):
        """Exact eligible sites, partners and target units of every group, and each unit's eligible partners.

        ``scratch`` is in bytes. Exclusions depend only on each atom's unit,
        own entity, sequence position and role bits, so pairs are evaluated
        on those classes, in target row chunks whose scratch is sized before
        allocation after the class tables and the unit × partner-entity
        reach are charged.
        """
        n_targets, n_partners, n_units = len(self.targets), len(self.partners), len(self.unit_code)
        empty = np.zeros(n_targets * n_partners, dtype=np.int64)
        if not len(target) or not len(partner):
            # An empty population has no eligible group: every group is published as absent.
            return empty, empty.copy(), empty.copy(), np.zeros((n_units, n_partners), dtype=np.int64)
        classes = (len(target) + len(partner)) * CLASS_BYTES
        if classes > scratch:
            raise ValueError(f"Coordination eligibility classes for {len(target) + len(partner)} atoms exceed the "
                             "reduction's share of the frame budget; raise budget_bytes or narrow the selections")
        zeros = (np.zeros(len(target), np.int64), np.zeros(len(partner), np.int64))
        if self.exclude is not None:
            chains = {chain: i for i, chain in enumerate(np.unique(table.chain_id[np.union1d(target, partner)]))}
            (tc, tr), (pc, pr) = self.sites["target"], self.sites["partner"]
            t_seq = (np.array([chains[c] for c in tc.tolist()], np.int64), tr.astype(np.int64))
            p_seq = (np.array([chains[c] for c in pc.tolist()], np.int64), pr.astype(np.int64))
        else:
            t_seq, p_seq = (zeros[0], zeros[0]), (zeros[1], zeros[1])
        t_rows, t_class = np.unique(np.column_stack([self.unit, self.target_self, *t_seq, self.roles[0]]),
                                    axis=0, return_inverse=True)
        t_count = np.bincount(t_class.ravel(), minlength=len(t_rows))
        del t_class
        p_rows = np.unique(np.column_stack([self.partner_code, self.partner_entity, *p_seq, self.roles[1]]), axis=0)
        # Partner classes are sorted by type, then entity, so both reductions are contiguous.
        entity_start = np.flatnonzero(np.r_[True, np.diff(p_rows[:, 1]) != 0])
        entity_type = p_rows[entity_start, 0]
        type_start = np.flatnonzero(np.r_[True, np.diff(entity_type) != 0])
        types = entity_type[type_start]
        # Each unit's reach over partner entities is kept until every class row is seen.
        reach = n_units * len(entity_start)
        # Only present partner types are widened per class row; declared absent types stay zero.
        width = 3 * len(p_rows) + len(entity_start) + 4 * len(type_start)
        # Each target class row holds ``width`` booleans and their comparison temporaries.
        capacity = (scratch - classes - reach) // ELIGIBILITY_BYTES
        if width > capacity:
            raise ValueError(f"Coordination exclusion eligibility for {n_units} target units × {len(entity_start)} "
                             "partner entities exceeds the reduction's share of the frame budget; raise "
                             "budget_bytes or narrow the selections")
        reached = np.zeros((n_units, len(entity_start)), dtype=bool)
        sites = np.zeros((n_targets, n_partners), dtype=np.int64)
        chunk = max(1, capacity // width)
        for start in range(0, len(t_rows), chunk):
            rows = t_rows[start:start + chunk]
            excluded = ((rows[:, 1, None] >= 0) & (rows[:, 1, None] == p_rows[None, :, 1])
                        | ~self.compatible[rows[:, 4, None], p_rows[None, :, 4]])
            if self.exclude is not None:
                excluded |= (rows[:, 2, None] == p_rows[None, :, 2]) & (
                    np.abs(rows[:, 3, None] - p_rows[None, :, 3]) <= self.exclude)
            entity_ok = np.logical_or.reduceat(~excluded, entity_start, axis=1)
            del excluded
            type_ok = np.logical_or.reduceat(entity_ok, type_start, axis=1)
            # Class rows are sorted by unit, so each unit's rows are contiguous.
            first = np.flatnonzero(np.r_[True, np.diff(rows[:, 0]) != 0])
            reached[rows[first, 0]] |= np.logical_or.reduceat(entity_ok, first, axis=0)
            del entity_ok
            np.add.at(sites, (self.unit_code[rows[:, 0]][:, None], types[None, :]),
                      type_ok * t_count[start:start + chunk, None])
            del type_ok
        # Eligible partner entities per unit and partner group (each unit's own denominator),
        # counted one partner type's column block at a time without widening the reach.
        bounds = np.r_[type_start, len(entity_start)]
        unit_partners = np.zeros((n_units, n_partners), dtype=np.int64)
        # A group's eligible partners are those of any of its units (units are sorted by group).
        code_start = np.flatnonzero(np.r_[True, np.diff(self.unit_code) != 0])
        codes = self.unit_code[code_start]
        partners = np.zeros((n_targets, n_partners), dtype=np.int64)
        targets = np.zeros((n_targets, n_partners), dtype=np.int64)
        for kind, lo, hi in zip(types, bounds[:-1], bounds[1:]):
            block = reached[:, lo:hi]
            unit_partners[:, kind] = np.count_nonzero(block, axis=1)
            # Per present type only: declared absent types keep zero partners and targets.
            np.add.at(targets[:, kind], self.unit_code, unit_partners[:, kind] > 0)
            partners[codes, kind] = (np.count_nonzero(np.logical_or.reduceat(block, code_start, axis=0), axis=1)
                                     if self.population else unit_partners[code_start, kind])
        del reached
        if self.population:
            # A population target's sites are its entities that some partner of the type can reach.
            sites = targets.copy()
        return sites.ravel(), partners.ravel(), targets.ravel(), unit_partners

    def tally(self):
        """Empty frame accumulator: distinct (unit, partner group, partner entity) and (target site, partner group) codes."""
        return [np.empty(0, np.int64), np.empty(0, np.int64)]

    def add(self, tally, ti, pi):
        """Accumulate one chunk of exact hits, given as positions into target and partner."""
        if self.symmetric:
            ti, pi = np.concatenate([ti, pi]), np.concatenate([pi, ti])
        own = self.target_self[ti]
        keep = (own < 0) | (own != self.partner_entity[pi])
        del own
        if self.exclude is not None:
            (tc, tr), (pc, pr) = self.sites["target"], self.sites["partner"]
            keep &= ~((tc[ti] == pc[pi]) & (np.abs(tr[ti] - pr[pi]) <= self.exclude))
        ti, pi = ti[keep], pi[keep]
        del keep
        code = (self.unit[ti] * len(self.partners) + self.partner_code[pi]) * self.span + self.partner_entity[pi]
        tally[0] = np.unique(np.concatenate([tally[0], code]))
        del code
        tally[1] = np.unique(np.concatenate([tally[1], ti * len(self.partners) + self.partner_code[pi]]))
        if sum(map(len, tally)) > self.max_rows:
            raise ValueError("Observed coordination identities exceed the reduction's share of the frame budget; "
                             "raise budget_bytes")

    def counts(self, tally):
        """Per group: summed distinct partners, occupied units, summed connected fractions and touched sites.

        Units are reduced ``count_units`` at a time, so per-unit scratch never
        exceeds the chunk charged at construction. Accumulated codes are
        sorted by unit, so each chunk's codes are one contiguous slice.
        """
        n_targets, n_partners = len(self.targets), len(self.partners)
        partners = np.zeros((n_targets, n_partners), dtype=np.int64)
        occupied = np.zeros_like(partners)
        fractions = np.zeros((n_targets, n_partners))
        width = n_partners * self.span
        for lo in range(0, len(self.unit_code), self.count_units):
            hi = min(lo + self.count_units, len(self.unit_code))
            first, last = np.searchsorted(tally[0], [lo * width, hi * width])
            # Distinct partners of each unit and partner group of the chunk in this frame.
            per_unit = np.bincount(tally[0][first:last] // self.span - lo * n_partners,
                                   minlength=(hi - lo) * n_partners).reshape(hi - lo, n_partners)
            codes = self.unit_code[lo:hi]
            np.add.at(partners, codes, per_unit)
            np.add.at(occupied, codes, per_unit > 0)
            denominator = self.unit_partners[lo:hi]
            fraction = np.zeros(per_unit.shape)
            np.divide(per_unit, denominator, out=fraction, where=denominator > 0)
            np.add.at(fractions, codes, fraction)
            del per_unit, fraction
        touched = self.unit_code[self.unit[tally[1] // n_partners]] * n_partners + tally[1] % n_partners
        return (partners.ravel(), np.bincount(touched, minlength=len(self.groups)), occupied.ravel(),
                fractions.ravel())

    def batches(self, entries, rows, grid):
        """Emit each estimator's numerators and matched eligible populations."""
        shape = (len(rows), len(self.groups))
        partners = np.zeros(shape, dtype=np.int64)
        touched, occupied = np.zeros_like(partners), np.zeros_like(partners)
        fractions = np.zeros(shape)
        state = np.full(shape, ObservationState.MISSING_OBSERVATION, dtype=np.uint8)
        for index, row in enumerate(rows):
            if row is not None:
                partners[index], touched[index], occupied[index], fractions[index] = row
                state[index] = np.where(self.eligible, ObservationState.OBSERVED, ObservationState.ABSENT_POPULATION)
        support = state == ObservationState.OBSERVED
        payload = {"unique_partner_count": partners, "touched_site_count": touched,
                   "occupied_target_count": occupied, "connected_fraction_sum": fractions,
                   "target_population": np.broadcast_to(self.target_population, shape),
                   "site_population": np.broadcast_to(self.site_population, shape),
                   "partner_population": np.broadcast_to(self.partner_population, shape)}
        for request, binding, _ in entries:
            definition = estimator_definition(request.key.estimator_id)
            if definition.id == "composition_enrichment":
                n = len(self.partners)
                if len(self.targets) == 2:
                    # Matched local reference: the reference region's frame counts are the availability.
                    yield from reduce_composition(partners[:, :n], partners[:, n:],
                                                  np.maximum(state[:, :n], state[:, n:]), binding, grid,
                                                  self.partners)
                else:
                    yield from reduce_composition(partners, self.partner_population, state, binding, grid,
                                                  self.partners)
                continue
            for role in definition.required_evidence_roles:
                yield EvidenceBatch(binding, grid, role, definition.evidence_role(role).unit, self.groups,
                                    payload[role], state, support)


def reduce_composition(local, available, state, binding, grid, types):
    """Matched local and available counts per type, with the totals of each frame.

    ``C_s`` counts distinct contacting molecules of type ``s`` within the
    union target's contact region. ``A_s`` is either the eligible molecules of
    that type in the same population (global reference, one row) or the
    distinct molecules of that type contacting the matched local reference
    region in the same frame. Both totals cover every observed type. A zero
    count, including a matched reference region without that type in one
    frame, is a measured zero: inference pools the frames' matched counts
    and judges the fold ``(ΣC_s/ΣΣC)/(ΣA_s/ΣΣA)`` defined or undefined on
    those pooled counts (``statistics/composition.py``), so no frame is
    dropped for its own zero denominator.
    """
    definition = estimator_definition("composition_enrichment")
    groups = tuple((t, REGION) for t in types)
    available = np.broadcast_to(available, local.shape)
    observed = state == ObservationState.OBSERVED
    local_total = np.where(observed, local, 0).sum(axis=1)[:, None]
    available_total = np.where(observed, available, 0).sum(axis=1)[:, None]
    totals = {"local_count": local, "available_count": available,
              "local_total": np.broadcast_to(local_total, local.shape),
              "available_total": np.broadcast_to(available_total, local.shape)}
    for role in definition.required_evidence_roles:
        yield EvidenceBatch(binding, grid, role, definition.evidence_role(role).unit, groups, totals[role],
                            state, observed)
