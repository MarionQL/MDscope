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
# mask and the comparison and reduction temporaries built from it.
ELIGIBILITY_BYTES = 8


class CoordinationReduction:
    """One bound target × partner-type grouping and its contact criterion.

    Targets group as ``union``, per ``residue`` or per bonded
    ``molecular_type`` population; partners are bonded ``molecular_type``
    entities or a ``union`` of residue entities. A target atom never counts
    its own partner entity (its own molecule, or its own residue for residue
    partners), and ``exclude_neighbors`` also drops partner residues of one
    labelled chain within that biological resid separation. Target and
    partner atoms may overlap only with ``exclude_neighbors``.

    Denominators are the exact eligible populations after these exclusions:
    a partner entity counts for a target group only if some pair of their
    atoms is not excluded, and a target site only if some partner of that
    type can reach it. A population (``molecular_type``) target counts
    distinct target-entity × partner-entity pairs, so the site-normalized
    count is the explicit per-entity mean. With ``reference`` atoms (matched
    local-reference composition), targets form the ``contact`` and
    ``reference`` regions. ``roles`` (per-atom bits of target and partner, as
    for ``pairs.PairReduction``) restrict eligible atom pairs to a donor
    facing an acceptor in either direction.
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
        # The reduction's share holds its groups, then its accumulated identities;
        # construction-time eligibility scratch is freed before the first frame.
        free = budget_bytes - n_targets * n_partners * GROUP_BYTES
        if free < 0:
            raise ValueError("Eligible coordination groups exceed the reduction's share of the frame budget")
        self.groups = tuple((t, p) for t in self.targets for p in self.partners)
        self.population = target_kind == "molecular_type"
        # A population target counts entity pairs; others count distinct partners per group.
        self.target_entity = target_entity if self.population else np.zeros(len(target), np.int64)
        self.compatible = _ANY if roles is None else FACING
        self.roles = roles if roles is not None else (np.zeros(len(target), np.int64),
                                                      np.zeros(len(partner), np.int64))
        self.site_population, self.partner_population = self._eligible(
            table, target, partner, population, free)
        self.eligible = (self.site_population > 0) & (self.partner_population > 0)
        self.span = int(table.atom_index.size) + 1
        if len(self.groups) * self.span ** (2 + self.population) >= 1 << 62:
            raise ValueError("Coordination identity codes exceed 64-bit integers")
        self.max_rows = max(1, free // ROW_BYTES)

    def _eligible(self, table, target, partner, population, scratch):
        """Exact eligible site and partner-entity populations of every group after exclusions.

        ``scratch`` is in bytes.

        Exclusions depend only on each atom's group, own entity, sequence
        position and role bits, so pairs are evaluated on those classes, in
        target row chunks whose scratch is sized before allocation.
        """
        n_targets, n_partners = len(self.targets), len(self.partners)
        if not len(target) or not len(partner):
            # An empty population has no eligible group: every group is published as absent.
            empty = np.zeros(n_targets * n_partners, dtype=np.int64)
            return empty, empty.copy()
        zeros = (np.zeros(len(target), np.int64), np.zeros(len(partner), np.int64))
        if self.exclude is not None:
            chains = {chain: i for i, chain in enumerate(np.unique(table.chain_id[np.union1d(target, partner)]))}
            (tc, tr), (pc, pr) = self.sites["target"], self.sites["partner"]
            t_seq = (np.array([chains[c] for c in tc.tolist()], np.int64), tr.astype(np.int64))
            p_seq = (np.array([chains[c] for c in pc.tolist()], np.int64), pr.astype(np.int64))
        else:
            t_seq, p_seq = (zeros[0], zeros[0]), (zeros[1], zeros[1])
        t_rows, t_class = np.unique(np.column_stack([self.target_code, self.target_entity, self.target_self, *t_seq,
                                                     self.roles[0]]), axis=0, return_inverse=True)
        t_count = np.bincount(t_class.ravel(), minlength=len(t_rows))
        p_rows = np.unique(np.column_stack([self.partner_code, self.partner_entity, *p_seq, self.roles[1]]), axis=0)
        # Partner classes are sorted by type, then entity, so both reductions are contiguous.
        entity_start = np.flatnonzero(np.r_[True, np.diff(p_rows[:, 1]) != 0])
        entity_type = p_rows[entity_start, 0]
        type_start = np.flatnonzero(np.r_[True, np.diff(entity_type) != 0])
        types = entity_type[type_start]
        width = 2 * len(p_rows) + len(entity_start) + len(type_start)
        # Each target class row holds ``width`` booleans and their comparison temporaries.
        capacity = scratch // ELIGIBILITY_BYTES
        if width > capacity:
            raise ValueError("Coordination exclusion eligibility exceeds the reduction's share of the frame budget")
        reached = np.zeros((n_targets, len(entity_start)), dtype=bool)
        sites = np.zeros((n_targets, n_partners), dtype=np.int64)
        entity_sites = {}
        chunk = max(1, capacity // width)
        for start in range(0, len(t_rows), chunk):
            rows = t_rows[start:start + chunk]
            excluded = ((rows[:, 2, None] >= 0) & (rows[:, 2, None] == p_rows[None, :, 1])
                        | ~self.compatible[rows[:, 5, None], p_rows[None, :, 4]])
            if self.exclude is not None:
                excluded |= (rows[:, 3, None] == p_rows[None, :, 2]) & (
                    np.abs(rows[:, 4, None] - p_rows[None, :, 3]) <= self.exclude)
            entity_ok = np.logical_or.reduceat(~excluded, entity_start, axis=1)
            type_ok = np.zeros((len(rows), n_partners), dtype=bool)
            type_ok[:, types] = np.logical_or.reduceat(entity_ok, type_start, axis=1)
            for code in np.unique(rows[:, 0]):
                reached[code] |= entity_ok[rows[:, 0] == code].any(axis=0)
            np.add.at(sites, rows[:, 0], type_ok * t_count[start:start + chunk, None])
            if self.population:
                for (code, entity), ok in zip(rows[:, :2].tolist(), type_ok):
                    entity_sites[code, entity] = entity_sites.get((code, entity), False) | ok
        partners = np.zeros((n_targets, n_partners), dtype=np.int64)
        np.add.at(partners.T, entity_type, reached.T)
        if self.population:
            # A population target's sites are its entities that some partner of the type can reach.
            sites[:] = 0
            for (code, _), ok in entity_sites.items():
                sites[code] += ok
        return sites.ravel(), partners.ravel()

    def tally(self):
        """Empty frame accumulator: distinct (group, partner entity) and (target site, partner group) codes."""
        return [np.empty(0, np.int64), np.empty(0, np.int64)]

    def add(self, tally, ti, pi):
        """Accumulate one chunk of exact hits, given as positions into target and partner."""
        if self.symmetric:
            ti, pi = np.concatenate([ti, pi]), np.concatenate([pi, ti])
        own = self.target_self[ti]
        keep = (own < 0) | (own != self.partner_entity[pi])
        if self.exclude is not None:
            (tc, tr), (pc, pr) = self.sites["target"], self.sites["partner"]
            keep &= ~((tc[ti] == pc[pi]) & (np.abs(tr[ti] - pr[pi]) <= self.exclude))
        ti, pi = ti[keep], pi[keep]
        group = self.target_code[ti] * len(self.partners) + self.partner_code[pi]
        if self.population:
            group = group * self.span + self.target_entity[ti]
        tally[0] = np.unique(np.concatenate([tally[0], group * self.span + self.partner_entity[pi]]))
        tally[1] = np.unique(np.concatenate([tally[1], ti * len(self.partners) + self.partner_code[pi]]))
        if sum(map(len, tally)) > self.max_rows:
            raise ValueError("Observed coordination identities exceed the reduction's share of the frame budget")

    def counts(self, tally):
        """Distinct partner entities and distinct touched target sites per group."""
        n_partners = len(self.partners)
        touched = self.target_code[tally[1] // n_partners] * n_partners + tally[1] % n_partners
        scale = self.span * self.span if self.population else self.span
        return (np.bincount(tally[0] // scale, minlength=len(self.groups)),
                np.bincount(touched, minlength=len(self.groups)))

    def batches(self, entries, rows, grid):
        """Emit each estimator's numerators and matched eligible populations."""
        shape = (len(rows), len(self.groups))
        partners = np.zeros(shape, dtype=np.int64)
        touched = np.zeros_like(partners)
        state = np.full(shape, ObservationState.MISSING_OBSERVATION, dtype=np.uint8)
        for index, row in enumerate(rows):
            if row is not None:
                partners[index], touched[index] = row
                state[index] = np.where(self.eligible, ObservationState.OBSERVED, ObservationState.ABSENT_POPULATION)
        support = state == ObservationState.OBSERVED
        payload = {"unique_partner_count": partners, "touched_site_count": touched,
                   "target_presence": (partners > 0).astype(np.uint8),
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

    The local composition fold ``(C_s/ΣC)/(A_s/ΣA)`` is recomputed from these
    counts in inference. ``C_s`` counts distinct contacting molecules of type
    ``s`` within the union target's contact region. ``A_s`` is either the
    eligible molecules of that type in the same population (global
    reference, one row) or the distinct molecules of that type contacting
    the matched local reference region in the same frame. Both totals cover
    every observed type before any ratio is judged, so a type whose own
    reference count is zero (an invalid denominator for that type alone)
    still belongs to the other types' local and available totals.
    """
    definition = estimator_definition("composition_enrichment")
    groups = tuple((t, REGION) for t in types)
    available = np.broadcast_to(available, local.shape)
    observed = state == ObservationState.OBSERVED
    local_total = np.where(observed, local, 0).sum(axis=1)[:, None]
    available_total = np.where(observed, available, 0).sum(axis=1)[:, None]
    state = np.where(observed & ((available == 0) | (available_total == 0)),
                     ObservationState.INVALID_DENOMINATOR, state).astype(np.uint8)
    support = state == ObservationState.OBSERVED
    totals = {"local_count": local, "available_count": available,
              "local_total": np.broadcast_to(local_total, local.shape),
              "available_total": np.broadcast_to(available_total, local.shape)}
    for role in definition.required_evidence_roles:
        yield EvidenceBatch(binding, grid, role, definition.evidence_role(role).unit, groups, totals[role],
                            state, support)
