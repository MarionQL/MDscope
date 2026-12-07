"""Source-frame Cartesian number and selected-site mass densities."""

import numpy as np

from ...contracts.outputs import ObservationState
from ..membrane import LEAFLETS, periodic_face, resolve_leaflets
from . import ProfileBuffer, orthorhombic_lengths


def weighted_cartesian_bins(positions, edges, weights=None):
    """Ordered bin weights in an explicit physical grid, excluding out-of-grid sites.

    Bins are left-closed and right-open, with the final edge included.
    The 1D path uses the historical density accumulator's histogram. The
    multidimensional path uses the same NumPy bin semantics as lipid maps
    and the historical solvation grid.
    """
    if len(edges) == 1:
        return np.histogram(positions[:, 0], bins=edges[0], weights=weights)[0].astype(float, copy=False)
    return np.histogramdd(positions, bins=edges, weights=weights)[0]


def density_histogram(frame, selection, request, *, positions, edges, weights=None):
    """Bin the bound selection's already projected source-frame positions.

    Projection, group assignment and physical support are shared within
    the configured run. This grain lets each histogram borrow a group
    projection without resolving the box or marker partition again.
    """
    if frame.coordinate_role != request.coordinate_role or len(selection) != len(positions):
        raise ValueError("Incompatible density source or projected selection")
    return weighted_cartesian_bins(positions, edges, weights)


def _circular_mean(heights, period):
    """Historical periodic circular mean in one leaflet."""
    angle = heights * (2 * np.pi / period)
    return np.arctan2(np.sin(angle).mean(), np.cos(angle).mean()) * period / (2 * np.pi)


class CartesianDensity(ProfileBuffer):
    """Measure one ordered grid per group using exact source-frame bin measures."""

    def __init__(self, request, binding, bound, table, stripe_bytes):
        super().__init__(request, binding)
        self.request = request
        self.atoms = bound.selections[0].atom_indices
        self.rank = len(self.edges)
        self.axis = "xyz".index(self.options["axis"])
        self.membrane = self.options["reference"] == "membrane"
        self.leaflets = "leaflet" in request.grouping
        self.by_type = "molecular_type" in request.grouping
        self.markers = (table.anchor_indices if self.by_type else bound.selections[1].atom_indices
                        if self.membrane else self.atoms[:0])
        self.mass = self.options["weighting"] == "mass"
        marker_width = table.molecule_type.dtype.itemsize
        # NumPy histogram padding, projection/partition temporaries and selected-site maps.
        self.require_space(384 * (len(self.atoms) + len(self.markers))
                           + (256 + marker_width * 4) * len(table.absent_species)
                           + (256 + marker_width * 4) * len(self.atoms) + 224 * self.cells,
                           "density projection and grouping")
        self.weights = table.atom_mass[self.atoms] if self.mass else None
        if self.mass and (not np.isfinite(self.weights).all() or np.any(self.weights <= 0)):
            raise ValueError("Mass density requires positive finite topology masses for every selected site")
        if self.by_type:
            self.marker_rows = np.searchsorted(self.markers, self.atoms)
            if (not table.bonded_population_bound or not len(self.markers)
                    or np.any(self.marker_rows >= len(self.markers))
                    or not np.array_equal(self.markers[self.marker_rows], self.atoms)):
                raise ValueError("Molecular density requires selected sites to be bound one-per-lipid markers")
            types = table.molecule_type[self.atoms]
            names = sorted(set(types) | set(table.absent_species))
            if not names:
                raise ValueError("Molecular density requires a present or declared absent species")
            self.members = [np.flatnonzero(types == name) for name in names]
            groups = tuple((str(name), side) for name in names for side in LEAFLETS) if self.leaflets else tuple(
                (str(name),) for name in names)
        else:
            self.members = [slice(None)]
            groups = (("population",),)
        self.rotation = None
        if "direction_xy" in self.options:
            direction = np.array(self.options["direction_xy"])
            x, y = direction / np.linalg.norm(direction)
            self.rotation = np.array([[x, -y], [y, x]])
        measures = []
        for axis, edge in enumerate(self.edges):
            shape = [1] * self.rank
            shape[axis] = -1
            measures.append((np.diff(edge) * .1).reshape(shape))
        self.measure = measures[0]
        for width in measures[1:]:
            self.measure = self.measure * width
        if not np.isfinite(self.measure).all() or np.any(self.measure <= 0):
            raise ValueError("Density bin areas or volumes must be positive and representable")
        self.require_space(384 * (len(self.atoms) + len(self.markers)) + 224 * self.cells
                           + 512 * len(groups), "density frame")
        self.prepare(groups, (("bin_weight", "Da" if self.mass else "sites", "float64"),
                              ("bin_measure", "nm²" if self.rank == 2 else "nm³", "float64")), stripe_bytes)

    def _projection(self, frame):
        face = periodic_face(frame.box, self.axis) if self.rank == 1 or self.membrane or self.leaflets else None
        if self.rank == 1 and face is None:
            return None
        partition = None
        if self.membrane or self.leaflets:
            partition = resolve_leaflets(face, frame.positions[self.markers])
            if partition is None:
                return None
        xyz = frame.positions[self.atoms].astype(float)
        height = None
        if self.membrane:
            period = face.spacing
            lower = _circular_mean(partition.height[~partition.upper], period)
            upper = _circular_mean(partition.height[partition.upper], period)
            width = (upper - lower + period / 2) % period - period / 2
            if np.isclose(abs(width), period / 2):
                return None
            height = partition.origin + lower + width / 2
        if self.rank == 1:
            lengths = np.array([face.spacing])
            origin = face.spacing / 2 if height is None else height
            projected = ((xyz @ face.normal - origin + face.spacing / 2) % face.spacing - face.spacing / 2)[:, None]
            area_nm2 = np.linalg.det(face.cell.box) / face.spacing * .01
            return projected, lengths, area_nm2 * self.measure, partition

        lengths = orthorhombic_lengths(frame.box)
        if lengths is None:
            return None
        origin = lengths / 2
        if height is not None:
            origin[self.axis] = height
        projected = ((xyz - origin + lengths / 2) % lengths - lengths / 2)[:, :self.rank]
        if self.rotation is not None:
            projected = projected @ self.rotation
        return projected, lengths[:self.rank], self.measure, partition

    def _covered(self, lengths):
        if self.rotation is not None:
            x, y = (edge[:-1] + np.diff(edge) / 2 for edge in self.edges)
            dx, dy = (np.diff(edge) / 2 for edge in self.edges)
            matrix = self.rotation.T
            bounds = []
            for (a, b), period in zip(matrix.T, lengths, strict=True):
                bounds.append(np.abs(a * x[:, None] + b * y) + abs(a) * dx[:, None] + abs(b) * dy <= period / 2)
            return bounds[0] & bounds[1]
        covered = np.ones(tuple(map(len, self.axes)), dtype=bool)
        for i, (edge, length) in enumerate(zip(self.edges, lengths, strict=True)):
            shape = [1] * self.rank
            shape[i] = -1
            covered &= ((edge[:-1] >= -length / 2) & (edge[1:] <= length / 2)).reshape(shape)
        return covered

    def update(self, frame):
        row = self.reserve_row()
        row[-1] = ObservationState.MISSING_OBSERVATION
        self.rows.append(row)
        if not frame.valid:
            return
        # Topology absence remains distinct even if this frame lacks a usable box.
        n_sides = 2 if self.leaflets else 1
        for i, members in enumerate(self.members):
            if (isinstance(members, slice) and not len(self.atoms)) or (
                not isinstance(members, slice) and not len(members)
            ):
                row[-1, i * n_sides:(i + 1) * n_sides] = ObservationState.ABSENT_POPULATION
        result = self._projection(frame)
        if result is None:
            return
        projected, lengths, measure, partition = result
        covered = self._covered(lengths)
        if self.leaflets:
            upper = partition.upper[self.marker_rows]
        for i, members in enumerate(self.members):
            for side in range(n_sides):
                group = i * n_sides + side
                if row[-1, group].flat[0] == ObservationState.ABSENT_POPULATION:
                    continue
                active = members[upper[members] == bool(side)] if self.leaflets else members
                row[0, group] = density_histogram(frame, self.atoms[active], self.request, positions=projected[active],
                                                  edges=self.edges,
                                                  weights=None if self.weights is None else self.weights[active])
                row[1, group] = measure
                row[-1, group] = np.where(covered, ObservationState.OBSERVED, ObservationState.INVALID_DENOMINATOR)
