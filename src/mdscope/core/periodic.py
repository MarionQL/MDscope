"""Euclidean minimum images in a periodic lattice, including skew cells, and the reconstruction policy.

Reconstruction policy (``RECONSTRUCTION``): every bonded topology fragment
holding a selected site is made whole along its topology bonds, each bond
taken as its unique minimum image, and the fragments are assembled around
the first fragment at the unique minimum image of their selected-site
centers. An image is unique only below half the narrowest cell width; a
bond or a fragment placement at or beyond it leaves the frame unsupported.
A bond that closes a ring through the traversed paths gives a second route
between its atoms: the reconstructed ring must close on that bond's own
minimum image, otherwise the bonded graph spans a periodic image and the
frame is unsupported. Unbonded sites are single-site fragments, so a
selection without bonds must be compact around its first site.
"""

from math import ceil, floor, sqrt

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import breadth_first_order, connected_components

RECONSTRUCTION = "bonded-whole-fragments/compact-assembly"
# Displacement continuity (``analyses.displacement``): every stored frame's coordinates are wrapped into its
# own primary cell, and every step between consecutive stored frames is the minimum image, in the destination
# frame's cell, of the change in those wrapped coordinates, summed over all stored frames between sampled
# frames; a step whose image is not unique (at or beyond half the narrowest cell width) starts a new continuity
# block. The earlier policy differenced the stored images themselves, which depends on the stored image when
# the cell changes; its evidence carries the earlier identity and is refused.
DISPLACEMENT_RECONSTRUCTION = "native-frame-primary-cell-minimum-image-steps/destination-cell"


def orthorhombic_lengths(box):
    """Positive axis-aligned Cartesian periods, allowing roundoff in right angles."""
    if box is None or not np.isfinite(box).all():
        return None
    lengths = np.diag(box)
    if np.any(lengths <= 0) or np.any(np.abs(box - np.diag(lengths)) > lengths.max() * 1e-7):
        return None
    return lengths


class PeriodicCell:
    """Row-vector cell and its factorization for exact nearest lattice images."""

    def __init__(self, box):
        self.box = np.asarray(box, dtype=float)
        if self.box.shape != (3, 3) or not np.isfinite(self.box).all() or np.linalg.det(self.box) <= 0:
            raise ValueError("A finite right-handed periodic cell is required")
        self.inverse = np.linalg.inv(self.box)
        self.q, self.r = np.linalg.qr(self.box.T)
        self.orthogonal = np.count_nonzero(self.box @ self.box.T
                                           - np.diag(np.sum(self.box ** 2, axis=1))) == 0
        # Narrowest distance between opposite cell faces; below half of it an image is unique.
        self.width = float(np.linalg.det(self.box)
                           / np.linalg.norm(np.cross(self.box[[1, 2, 0]], self.box[[2, 0, 1]]), axis=1).max())

    def wrap(self, positions):
        """Positions translated by whole lattice vectors into the primary cell, in float64.

        Equivalent periodic images map to the same primary-cell coordinates
        (up to roundoff at the faces), so quantities computed from them are
        bounded by the cell's own scale, never by how far a trajectory was
        unwrapped.
        """
        positions = np.asarray(positions, dtype=float)
        return positions - np.floor(positions @ self.inverse) @ self.box

    def minimum_image(self, vectors):
        """Use exact bounded lattice enumeration when fractional rounding differs.

        In a skew cell the rounded fractional image is already the nearest
        when it is shorter than half the narrowest width: every nonzero
        lattice vector is at least that width long, so any other image is
        farther. Only longer vectors are searched.
        """
        vectors = np.asarray(vectors, dtype=float)
        fractions = vectors @ self.inverse
        reduced = vectors - np.rint(fractions) @ self.box
        if self.orthogonal:
            return reduced
        rows = reduced.reshape(-1, 3)
        for index in np.flatnonzero(np.einsum("ij,ij->i", rows, rows) >= (self.width / 2) ** 2).tolist():
            rows[index] = self._nearest(rows[index])
        return reduced

    def _nearest(self, vector):
        # The rounded fractional image supplies an initial search radius.
        # QR maps the lattice to an upper-triangular sphere search. Any
        # omitted integer has a partial squared residual above the incumbent.
        rhs = vector @ self.q
        best = float(vector @ vector)
        chosen = np.zeros(3)
        answer = vector

        def descend(axis, residual):
            nonlocal answer, best
            if axis < 0:
                if residual < best:
                    best = residual
                    answer = vector - chosen @ self.box
                return
            diagonal = self.r[axis, axis]
            shift = rhs[axis] - self.r[axis, axis + 1:] @ chosen[axis + 1:]
            center = shift / diagonal
            radius = sqrt(max(0., best - residual)) / abs(diagonal)
            for n in range(ceil(center - radius), floor(center + radius) + 1):
                cost = residual + (shift - n * diagonal) ** 2
                if cost <= best:
                    chosen[axis] = n
                    descend(axis - 1, cost)

        descend(2, 0.)
        return answer


class SelectionImage:
    """The reconstruction policy bound to one ordered site selection of one topology.

    ``bonds`` are the topology's (atom, atom) bond rows. Within each bonded
    fragment, only the breadth-first tree paths joining its selected sites
    are traversed, from its first selected site, so each frame needs one
    minimum-image call for those bonds and one vectorized step per depth.
    Every ring that shares a traversed bond is traversed too, to a fixed
    point, and its closing bond is checked after placement.
    """

    def __init__(self, bonds, atoms, n_atoms):
        self.atoms = np.asarray(atoms, dtype=np.int64)
        bonds = np.asarray(bonds, dtype=np.int64).reshape(-1, 2)
        graph = coo_matrix((np.ones(len(bonds)), (bonds[:, 0], bonds[:, 1])), shape=(n_atoms, n_atoms)).tocsr()
        _, label = connected_components(graph, directed=False)
        # Fragments in order of their first selected site, which is also their traversal root.
        unique, first = np.unique(label[self.atoms], return_index=True)
        rank = np.argsort(np.argsort(first))
        self.fragment = rank[np.searchsorted(unique, label[self.atoms])]
        self.n_fragments = len(unique)
        keep = np.zeros(n_atoms, dtype=bool)
        nodes, parents, closures = [], [], []
        for index, root in enumerate(self.atoms[np.sort(first)].tolist()):
            members = self.atoms[self.fragment == index]
            if len(members) == 1:
                nodes.append(root)
                parents.append(-1)
                continue
            order, predecessor = breadth_first_order(graph, root, directed=False, return_predecessors=True)
            for atom in members.tolist():
                while atom >= 0 and not keep[atom]:
                    keep[atom] = True
                    atom = int(predecessor[atom])
            closures.extend(_rings(bonds[label[bonds[:, 0]] == label[root]], order, predecessor, keep))
            kept = order[keep[order]]
            nodes.extend(kept.tolist())
            parents.extend(np.where(kept == root, -1, predecessor[kept]).tolist())
        self.nodes = np.asarray(nodes, dtype=np.int64)
        local = np.full(n_atoms, -1, dtype=np.int64)
        local[self.nodes] = np.arange(len(self.nodes))
        parent = np.where(np.asarray(parents) >= 0, local[np.asarray(parents, dtype=np.int64)], -1)
        depth = np.zeros(len(self.nodes), dtype=np.int64)
        for child in np.flatnonzero(parent >= 0).tolist():  # parents precede children in traversal order
            depth[child] = depth[parent[child]] + 1
        edge = np.flatnonzero(parent >= 0)
        edge = edge[np.argsort(depth[edge], kind="stable")]
        self.child, self.parent = edge, parent[edge]
        bounds = np.searchsorted(depth[edge], np.arange(1, depth.max(initial=0) + 2))
        self.levels = [slice(a, b) for a, b in zip(bounds[:-1], bounds[1:])]
        self.selected = local[self.atoms]
        self.closures = local[np.asarray(closures, dtype=np.int64).reshape(-1, 2)]

    def place(self, cell, positions):
        """The selection's float64 sites in one coherent image, or ``None`` when an image is ambiguous."""
        whole = positions[self.nodes].astype(np.float64)
        limit = (cell.width / 2) ** 2
        bond = cell.minimum_image(whole[self.child] - whole[self.parent])
        if np.any(np.einsum("ij,ij->i", bond, bond) >= limit):
            return None
        for level in self.levels:
            whole[self.child[level]] = whole[self.parent[level]] + bond[level]
        # Below half the narrowest width a ring bond is its own unique minimum image.
        ring = whole[self.closures[:, 1]] - whole[self.closures[:, 0]]
        if np.any(np.einsum("ij,ij->i", ring, ring) >= limit):
            return None
        sites = whole[self.selected]
        if self.n_fragments > 1:
            counts = np.bincount(self.fragment, minlength=self.n_fragments)[:, None]
            centers = np.stack([np.bincount(self.fragment, sites[:, k], self.n_fragments) for k in range(3)],
                               axis=1) / counts
            offsets = cell.minimum_image(centers - centers[0])
            if np.any(np.einsum("ij,ij->i", offsets, offsets) >= limit):
                return None
            sites += (centers[0] + offsets - centers)[self.fragment]
        return sites


def _ring_path(a, b, depth, predecessor):
    """Tree atoms from ``a`` and ``b`` up to, not including, their lowest common ancestor."""
    path, x, y = [], a, b
    while x != y:
        if depth[x] < depth[y]:
            x, y = y, x
        path.append(x)
        x = int(predecessor[x])
    return path


def _rings(bonds, order, predecessor, keep):
    """Ring-closing bonds whose ring shares a kept tree bond; marks their rings kept, to a fixed point.

    ``bonds`` are the fragment's own bond rows. A non-tree bond ``(a, b)``
    closes the ring formed with the tree paths from ``a`` and ``b`` to their
    lowest common ancestor. The ring is relevant when one of its tree bonds is
    kept; a kept atom's tree path to the root is kept, so the marked rings
    stay connected to the traversal.
    """
    depth = {int(order[0]): 0}
    for atom in order[1:].tolist():
        depth[atom] = depth[int(predecessor[atom])] + 1
    pending = [(a, b) for a, b in bonds.tolist()
               if a != b and predecessor[a] != b and predecessor[b] != a]
    closures, changed = [], True
    while changed:
        changed, remaining = False, []
        for a, b in pending:
            # Each path atom names its tree bond to its parent; the ancestor is not on the path.
            path = _ring_path(a, b, depth, predecessor)
            if keep[path].any():
                keep[path] = True
                closures.append((a, b))
                changed = True
            else:
                remaining.append((a, b))
        pending = remaining
    return closures
