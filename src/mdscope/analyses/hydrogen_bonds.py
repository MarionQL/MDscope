"""Donor–hydrogen–acceptor triplets reduced by the shared physical-pair and partner reducers.

A triplet qualifies when its donor–acceptor minimum-image distance is within
``cutoff_A`` and its D–H···A angle at the hydrogen is at least ``angle_deg``,
both under the request's equality convention. The donor of each declared
hydrogen is its single bonded heavy atom in the topology, never a distance
guess. Each distinct triplet is one left × right row, whichever side donates:
``PairReduction`` keeps triplet multiplicity apart from distinct physical
pairs, and ``CoordinationReduction`` counts distinct H-bonded partners.
"""

import numpy as np

from .contacts.pairs import ContactSearch, PairReduction, contact_pairs

_DONOR, _ACCEPTOR = 1, 2


def hydrogen_bond_triplets(cell, positions, donors, hydrogens, acceptors, *, cutoff, chunk):
    """Yield every D–H···A triplet whose donor–acceptor distance is within ``cutoff`` Å, inclusive.

    ``donors`` and ``hydrogens`` are aligned topology indices of validated
    D–H bonds (a donor repeats once per hydrogen); ``acceptors`` are
    topology indices. Each chunk is ``(donor, hydrogen, acceptor, d2,
    angle)``: atom indices, float64 squared minimum-image D···A distances in
    Å² and D–H···A angles at the hydrogen in degrees, each triplet once. A
    donor never accepts its own hydrogen.
    """
    order = np.argsort(donors, kind="stable")
    sites, first, size = np.unique(donors[order], return_index=True, return_counts=True)
    for si, ai, d2 in contact_pairs(cell, positions, sites, acceptors, cutoff=cutoff, chunk=chunk):
        # Expand each donor–acceptor hit to the donor's bonded hydrogens.
        rows = np.repeat(np.arange(len(si)), size[si])
        offset = np.arange(len(rows)) - np.repeat(np.cumsum(size[si]) - size[si], size[si])
        hydrogen = hydrogens[order[first[si][rows] + offset]]
        donor, acceptor = sites[si][rows], acceptors[ai][rows]
        to_donor = cell.minimum_image(positions[donor] - positions[hydrogen])
        to_acceptor = cell.minimum_image(positions[acceptor] - positions[hydrogen])
        norms = np.linalg.norm(to_donor, axis=1) * np.linalg.norm(to_acceptor, axis=1)
        cosine = np.einsum("ij,ij->i", to_donor, to_acceptor) / np.where(norms > 0, norms, np.inf)
        yield donor, hydrogen, acceptor, d2[rows], np.degrees(np.arccos(np.clip(cosine, -1., 1.)))


def chemical_roles(table, left, right, hydrogens, acceptors):
    """Validated donor, hydrogen and acceptor topology indices within the left and right populations.

    ``hydrogens`` and ``acceptors`` declare chemistry and may cover more
    atoms than the populations; only the atoms of a population take part.
    Each taking-part hydrogen must be bonded to exactly one heavy donor in
    its own population, and every acceptor must be heavy. Hydrogen identity
    uses the element, else the atom name.
    """
    size = table.atom_index.size
    element = np.where(table.atom_element != "", table.atom_element, table.atom_name)
    is_hydrogen = np.char.startswith(np.char.upper(element.astype(str)), "H")
    population = np.union1d(left, right)
    hydrogens, acceptors = np.intersect1d(hydrogens, population), np.intersect1d(acceptors, population)
    if not is_hydrogen[hydrogens].all() or is_hydrogen[acceptors].any():
        raise ValueError("Unverified hydrogen-bond roles: hydrogens must be H and acceptors heavy atoms")
    ends = np.concatenate([table.bonds, table.bonds[:, ::-1]])
    ends = ends[np.isin(ends[:, 0], hydrogens)]
    if (np.bincount(ends[:, 0], minlength=size)[hydrogens] != 1).any():
        raise ValueError("Each hydrogen-bond hydrogen needs exactly one bonded donor in the topology")
    donor_of = np.full(size, -1, dtype=np.int64)
    donor_of[ends[:, 0]] = ends[:, 1]
    donors = donor_of[hydrogens]
    if is_hydrogen[donors].any():
        raise ValueError("Unverified hydrogen-bond roles: a hydrogen's bonded donor must be a heavy atom")
    sided = (np.isin(hydrogens, left) & np.isin(donors, left)) | (np.isin(hydrogens, right) & np.isin(donors, right))
    if not sided.all():
        raise ValueError("A donor and its hydrogen must belong to the same population")
    return donors, hydrogens.astype(np.int64), acceptors.astype(np.int64)


def _label_roles(codes, roles, n):
    """Per-label union of donor and acceptor role bits."""
    labels = np.zeros(n, dtype=np.int64)
    np.bitwise_or.at(labels, codes, roles)
    return labels


def _facing(left, right):
    """Label pairs where either side has a donor facing an acceptor on the other."""
    return (((left[:, None] & _DONOR) > 0) & ((right & _ACCEPTOR) > 0)) | (
        ((left[:, None] & _ACCEPTOR) > 0) & ((right & _DONOR) > 0))


class HydrogenBondSearch(ContactSearch):
    """One triplet search per frame shared by every H-bond request on the same chemical populations.

    ``entries`` are as for ``ContactSearch``, on selections ``left``,
    ``right``, ``hydrogens`` and ``acceptors``. Each criterion filters the
    shared triplets, searched at the largest D–A cutoff, at its own
    distance, angle and equality convention. Groups with no donor facing an
    acceptor in either direction are unavailable, never measured zeros.
    """

    def __init__(self, entries, table):
        super().__init__(entries, table)
        _, _, hydrogens, acceptors = (selection.atom_indices for selection in entries[0][2].selections)
        self.donors, self.hydrogens, self.acceptors = chemical_roles(table, self.left, self.right,
                                                                     hydrogens, acceptors)
        self.slot = {}
        for side, atoms in (("left", self.left), ("right", self.right)):
            self.slot[side] = np.full(table.atom_index.size, -1, dtype=np.int64)
            self.slot[side][atoms] = np.arange(len(atoms))
        roles = np.zeros(table.atom_index.size, dtype=np.int64)
        roles[self.donors] |= _DONOR
        roles[self.acceptors] |= _ACCEPTOR
        for _, reduction, _, _ in self.reductions:
            if isinstance(reduction, PairReduction):
                facing = _facing(_label_roles(reduction.left_code, roles[self.left], reduction.lookup.shape[0]),
                                 _label_roles(reduction.right_code, roles[self.right], reduction.lookup.shape[1]))
                feasible = np.zeros(len(reduction.groups), dtype=bool)
                np.logical_or.at(feasible, reduction.lookup.ravel(), facing.ravel())
                reduction.possible = np.where(feasible, reduction.possible, 0)
            else:
                facing = _facing(_label_roles(reduction.target_code, roles[self.left], len(reduction.targets)),
                                 _label_roles(reduction.partner_code, roles[self.right], len(reduction.partners)))
                reduction.eligible = reduction.eligible & facing.ravel()

    def _hits(self, cell, positions):
        """Triplets as left × right rows in either chemical direction; one-sided triplets are not pairs."""
        for donor, _, acceptor, d2, angle in hydrogen_bond_triplets(
                cell, positions, self.donors, self.hydrogens, self.acceptors, cutoff=self.cutoff, chunk=self.chunk):
            forward = self.slot["left"][donor], self.slot["right"][acceptor]
            reverse = self.slot["left"][acceptor], self.slot["right"][donor]
            # On identical populations both directions map; take the donor-left one once.
            use = (forward[0] >= 0) & (forward[1] >= 0)
            keep = use | ((reverse[0] >= 0) & (reverse[1] >= 0))
            li = np.where(use, forward[0], reverse[0])[keep]
            ri = np.where(use, forward[1], reverse[1])[keep]
            yield li, ri, (d2[keep], angle[keep])

    @staticmethod
    def _qualifies(options, qualification):
        d2, angle = qualification
        square = options["cutoff_A"] ** 2
        if options["inclusive"]:
            return (d2 <= square) & (angle >= options["angle_deg"])
        return (d2 < square) & (angle > options["angle_deg"])
