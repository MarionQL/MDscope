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
from .pairs import _axis, _require_salt_bridge

REGION = "contact"


class CoordinationReduction:
    """One bound target × partner-type grouping and its contact criterion.

    Targets group as ``union`` or per ``residue``; partners are bonded
    ``molecular_type`` entities or a ``union`` of residue entities. Target and
    partner atoms may overlap only with ``exclude_neighbors``, which drops
    hits between same-chain residues within that topology-residue separation
    (zero drops same-residue hits).
    """

    def __init__(self, table, target, partner, options):
        target_kind, partner_kind = options["axis_kinds"]
        if options["chemistry"] == "salt_bridge":
            _require_salt_bridge(table, target, partner)
        _, self.target_code, self.targets, _ = _axis(table, target, target_kind, ())
        self.partner_entity, self.partner_code, self.partners, population = _axis(
            table, partner, partner_kind, options.get("axis_groups", ((), ()))[1])
        self.symmetric = np.array_equal(target, partner)
        self.exclude = options["exclude_neighbors"]
        if np.intersect1d(target, partner).size and self.exclude is None:
            raise ValueError("Overlapping target and partner atoms require exclude_neighbors")
        if self.exclude is not None:
            _, chain = np.unique(table.chain_id, return_inverse=True)
            self.sites = {side: (chain[atoms], table.residue_index[atoms]) for side, atoms in
                          (("target", target), ("partner", partner))}
        n_targets, n_partners = len(self.targets), len(self.partners)
        if n_targets * n_partners * 128 > options["budget_bytes"] // 2:
            raise ValueError("Eligible coordination groups exceed the frame budget")
        self.groups = tuple((t, p) for t in self.targets for p in self.partners)
        self.site_population = np.repeat(np.bincount(self.target_code, minlength=n_targets), n_partners)
        self.partner_population = np.tile([population[p] for p in self.partners], n_targets)
        self.eligible = (self.site_population > 0) & (self.partner_population > 0)
        self.span = int(table.atom_index.size) + 1
        self.max_rows = max(1, (options["budget_bytes"] // 2 - len(self.groups) * 128) // 64)

    def tally(self):
        """Empty frame accumulator: distinct (group, partner entity) and (target site, partner group) codes."""
        return [np.empty(0, np.int64), np.empty(0, np.int64)]

    def add(self, tally, ti, pi):
        """Accumulate one chunk of exact hits, given as positions into target and partner."""
        if self.symmetric:
            ti, pi = np.concatenate([ti, pi]), np.concatenate([pi, ti])
        if self.exclude is not None:
            (tc, tr), (pc, pr) = self.sites["target"], self.sites["partner"]
            keep = ~((tc[ti] == pc[pi]) & (np.abs(tr[ti] - pr[pi]) <= self.exclude))
            ti, pi = ti[keep], pi[keep]
        group = self.target_code[ti] * len(self.partners) + self.partner_code[pi]
        tally[0] = np.unique(np.concatenate([tally[0], group * self.span + self.partner_entity[pi]]))
        tally[1] = np.unique(np.concatenate([tally[1], ti * len(self.partners) + self.partner_code[pi]]))
        if max(map(len, tally)) > self.max_rows:
            raise ValueError("Observed coordination identities exceed the frame budget")

    def counts(self, tally):
        """Distinct partner entities and distinct touched target sites per group."""
        n_partners = len(self.partners)
        touched = self.target_code[tally[1] // n_partners] * n_partners + tally[1] % n_partners
        return (np.bincount(tally[0] // self.span, minlength=len(self.groups)),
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
                yield from reduce_composition(partners, self.partner_population, state, binding, grid,
                                              [p for _, p in self.groups])
                continue
            for role in definition.required_evidence_roles:
                yield EvidenceBatch(binding, grid, role, definition.evidence_role(role).unit, self.groups,
                                    payload[role], state, support)


def reduce_composition(local, available, state, binding, grid, types):
    """Matched local and available counts per type, with the totals of each frame.

    The local composition fold ``(C_s/ΣC)/(A_s/ΣA)`` is recomputed from these
    counts in inference; ``C_s`` counts distinct contacting molecules of type
    ``s`` within the union target's contact region and is a subset of the
    ``A_s`` available molecules of that type in the same population.
    """
    definition = estimator_definition("composition_enrichment")
    groups = tuple((t, REGION) for t in types)
    support = state == ObservationState.OBSERVED
    totals = {"local_count": local, "available_count": np.broadcast_to(available, local.shape),
              "local_total": np.broadcast_to(np.where(support, local, 0).sum(axis=1)[:, None], local.shape),
              "available_total": np.full(local.shape, int(available.sum()), dtype=np.int64)}
    for role in definition.required_evidence_roles:
        yield EvidenceBatch(binding, grid, role, definition.evidence_role(role).unit, groups, totals[role],
                            state, support)
