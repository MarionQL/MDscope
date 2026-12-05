"""Euclidean minimum images in a periodic lattice, including skew cells."""

from math import ceil, floor, sqrt

import numpy as np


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

    def minimum_image(self, vectors):
        """Use exact bounded lattice enumeration when fractional rounding differs."""
        vectors = np.asarray(vectors, dtype=float)
        fractions = vectors @ self.inverse
        reduced = (fractions - np.rint(fractions)) @ self.box
        if self.orthogonal:
            return reduced
        for row in reduced.reshape(-1, 3):
            row[:] = self._nearest(row)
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

    def reconstruct(self, positions):
        """Place a compact selection in the periodic image of its first site."""
        return positions[0] + self.minimum_image(positions - positions[0])
