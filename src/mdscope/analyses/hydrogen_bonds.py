"""Donor–hydrogen–acceptor triplets reduced by the shared physical-pair and partner reducers.

A triplet qualifies when its donor–acceptor minimum-image distance is within
``cutoff_A`` and its D–H···A angle at the hydrogen is at least ``angle_deg``,
both under the request's equality convention. The donor of each declared
hydrogen is its single bonded heavy atom in the topology, never a distance
guess. Each distinct triplet is one left × right row, whichever side donates:
``PairReduction`` keeps triplet multiplicity apart from distinct physical
pairs and participation profiles, and ``CoordinationReduction`` counts
distinct H-bonded partners. Both receive the donor and acceptor role of every
atom, so only physical entity pairs with a donor facing an acceptor, outside
their self and intramolecular exclusions, are eligible.
"""

import numpy as np

from .contacts.bridges import BridgeReduction
from .contacts.pairs import ACCEPTOR, CANDIDATE_BYTES, DONOR, ContactSearch, UndefinedGeometry, contact_pairs


# Element symbols, compared case-insensitively, that may donate or accept.
DONOR_ELEMENTS = frozenset({"N", "O", "S"})
ACCEPTOR_ELEMENTS = frozenset({"N", "O", "S", "F", "CL"})
# A D–H or H···A arm no longer than this (Å) has no defined direction.
ARM_TOLERANCE_A = 1e-6
# Bytes per expanded triplet: its three indices, three gathered positions,
# both minimum-image arms with their intermediates, the arm lengths and angle,
# and up to two directional rows of a partially overlapping search.
TRIPLET_BYTES = 320


def hydrogen_bond_triplets(cell, positions, donors, hydrogens, acceptors, *, cutoff, scratch_bytes, limit_bytes=None):
    """Yield every D–H···A triplet whose donor–acceptor distance is within ``cutoff`` Å, inclusive.

    ``donors`` and ``hydrogens`` are aligned topology indices of validated
    D–H bonds (a donor repeats once per hydrogen); ``acceptors`` are
    topology indices. Each chunk is ``(donor, hydrogen, acceptor, d2,
    angle)``: atom indices, float64 squared minimum-image D···A distances in
    Å² and D–H···A angles at the hydrogen in degrees, each triplet once. A
    donor never accepts its own hydrogen. The donor–acceptor search and the
    expansion of its hits to every bonded hydrogen fit ``scratch_bytes``
    together: search chunks are sized for the donor with the most hydrogens
    before any candidate is expanded; one donor whose candidates exceed that
    share is searched alone when it fits ``limit_bytes``. A D–H bond or candidate H···A arm of
    at most ``ARM_TOLERANCE_A`` has no angle: the frame raises
    ``UndefinedGeometry``.
    """
    bonds = np.linalg.norm(cell.minimum_image(positions[donors] - positions[hydrogens]), axis=1)
    if (bonds <= ARM_TOLERANCE_A).any():
        raise UndefinedGeometry("A donor and its hydrogen coincide; the D–H···A angle is undefined")
    order = np.argsort(donors, kind="stable")
    sites, first, size = np.unique(donors[order], return_index=True, return_counts=True)
    expansion = int(size.max(initial=1))
    share = CANDIDATE_BYTES / (CANDIDATE_BYTES + expansion * TRIPLET_BYTES)
    search = int(scratch_bytes * share)
    limit = (None if limit_bytes is None else (lambda: int(limit_bytes() * share)) if callable(limit_bytes)
             else int(limit_bytes * share))
    for si, ai, d2 in contact_pairs(cell, positions, sites, acceptors, cutoff=cutoff, scratch_bytes=search,
                                    limit_bytes=limit):
        # Expand each donor–acceptor hit to the donor's bonded hydrogens.
        rows = np.repeat(np.arange(len(si)), size[si])
        offset = np.arange(len(rows)) - np.repeat(np.cumsum(size[si]) - size[si], size[si])
        hydrogen = hydrogens[order[first[si][rows] + offset]]
        donor, acceptor = sites[si][rows], acceptors[ai][rows]
        to_donor = cell.minimum_image(positions[donor] - positions[hydrogen])
        to_acceptor = cell.minimum_image(positions[acceptor] - positions[hydrogen])
        arm = np.linalg.norm(to_acceptor, axis=1)
        if (arm <= ARM_TOLERANCE_A).any():
            raise UndefinedGeometry("A hydrogen coincides with an acceptor; the D–H···A angle is undefined")
        cosine = np.einsum("ij,ij->i", to_donor, to_acceptor) / (np.linalg.norm(to_donor, axis=1) * arm)
        yield donor, hydrogen, acceptor, d2[rows], np.degrees(np.arccos(np.clip(cosine, -1., 1.)))


def chemical_roles(table, left, right, hydrogens, acceptors):
    """Validated donor, hydrogen and acceptor topology indices within the left and right populations.

    ``hydrogens`` and ``acceptors`` declare chemistry and may cover more
    atoms than the populations; only the atoms of a population take part.
    Every taking-part hydrogen must have the topology element H and exactly
    one bond, to a donor of an element in ``DONOR_ELEMENTS`` within its own
    population; every acceptor must have an element in ``ACCEPTOR_ELEMENTS``.
    Atom names never stand in for missing elements.
    """
    size = table.atom_index.size
    element = np.char.upper(np.char.strip(table.atom_element.astype(str)))
    population = np.union1d(left, right)
    hydrogens = np.intersect1d(hydrogens, population).astype(np.int64)
    acceptors = np.intersect1d(acceptors, population).astype(np.int64)
    if (element[np.r_[hydrogens, acceptors]] == "").any():
        raise ValueError("Unverified hydrogen-bond roles: declared hydrogens and acceptors need topology elements")
    if (element[hydrogens] != "H").any():
        raise ValueError("Unverified hydrogen-bond roles: declared hydrogens must have element H")
    if not np.isin(element[acceptors], sorted(ACCEPTOR_ELEMENTS)).all():
        raise ValueError(f"Unverified hydrogen-bond roles: acceptors must be {sorted(ACCEPTOR_ELEMENTS)} atoms")
    ends = np.concatenate([table.bonds, table.bonds[:, ::-1]])
    ends = ends[np.isin(ends[:, 0], hydrogens)]
    if (np.bincount(ends[:, 0], minlength=size)[hydrogens] != 1).any():
        raise ValueError("Each hydrogen-bond hydrogen needs exactly one bonded donor in the topology")
    donor_of = np.full(size, -1, dtype=np.int64)
    donor_of[ends[:, 0]] = ends[:, 1]
    donors = donor_of[hydrogens]
    if not np.isin(element[donors], sorted(DONOR_ELEMENTS)).all():
        raise ValueError(f"Unverified hydrogen-bond roles: a hydrogen's bonded donor must be "
                         f"{sorted(DONOR_ELEMENTS)}")
    sided = (np.isin(hydrogens, left) & np.isin(donors, left)) | (np.isin(hydrogens, right) & np.isin(donors, right))
    if not sided.all():
        raise ValueError("A donor and its hydrogen must belong to the same population")
    return donors, hydrogens, acceptors


class HydrogenBondSearch(ContactSearch):
    """One triplet search per frame shared by every H-bond request on the same chemical populations.

    ``entries`` are as for ``ContactSearch``, on selections ``left``,
    ``right``, ``hydrogens`` and ``acceptors``. Each criterion filters the
    shared triplets, searched at the largest D–A cutoff, at its own
    distance, angle and equality convention. Reductions receive each atom's
    donor/acceptor role, so groups without an eligible facing entity pair
    are unavailable, never measured zeros.
    """

    def _bind(self, table, selections):
        self.donors, self.hydrogens, self.acceptors = chemical_roles(
            table, self.left, self.right, selections["hydrogens"], selections["acceptors"])
        roles = np.zeros(table.atom_index.size, dtype=np.int64)
        roles[self.donors] |= DONOR
        roles[self.acceptors] |= ACCEPTOR
        self.slot = {}
        for side, atoms in (("left", self.left), ("right", self.right)):
            self.slot[side] = np.full(table.atom_index.size, -1, dtype=np.int64)
            self.slot[side][atoms] = np.arange(len(atoms))
        return {"roles": (roles[self.left], roles[self.right]), "hydrogens": self.hydrogens}

    def _hits(self, cell, positions):
        """Triplets as left × right rows in each chemical direction that maps; one-sided triplets are not pairs.

        Each row also carries its hydrogen when the right (partner) side
        donates, and -1 when the left side donates. On identical populations
        both directions always map, and each triplet is one row (donor left):
        their reductions count it once as an unordered pair or symmetrize it
        themselves. On partially overlapping populations, a triplet between
        two atoms in both is a row for each target, so each counts its
        connected partner; only partner reductions, which count distinct
        target × partner identities, accept such populations (pair and bridge
        reductions refuse them), so no triplet or physical pair is counted
        twice.
        """
        for donor, hydrogen, acceptor, d2, angle in hydrogen_bond_triplets(
                cell, positions, self.donors, self.hydrogens, self.acceptors, cutoff=self.cutoff,
                scratch_bytes=self.candidate_bytes(), limit_bytes=self.candidate_limit):
            forward = (self.slot["left"][donor] >= 0) & (self.slot["right"][acceptor] >= 0)
            reverse = (self.slot["left"][acceptor] >= 0) & (self.slot["right"][donor] >= 0)
            if self.unordered:
                reverse &= ~forward
            li = np.concatenate([self.slot["left"][donor[forward]], self.slot["left"][acceptor[reverse]]])
            ri = np.concatenate([self.slot["right"][acceptor[forward]], self.slot["right"][donor[reverse]]])
            yield li, ri, (np.concatenate([d2[forward], d2[reverse]]),
                           np.concatenate([angle[forward], angle[reverse]]),
                           np.concatenate([np.full(int(forward.sum()), -1, np.int64), hydrogen[reverse]]))

    @staticmethod
    def _reduce(reduction, tally, li, ri, qualification, keep):
        # Only the water-bridge criterion reads which partner hydrogen donated.
        if isinstance(reduction, BridgeReduction):
            reduction.add(tally, li, ri, arm=qualification[2][keep])
        else:
            reduction.add(tally, li, ri)

    @staticmethod
    def _qualifies(options, qualification):
        d2, angle, _ = qualification
        square = options["cutoff_A"] ** 2
        if options["inclusive"]:
            return (d2 <= square) & (angle >= options["angle_deg"])
        return (d2 < square) & (angle > options["angle_deg"])
