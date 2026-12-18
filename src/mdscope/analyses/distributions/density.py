"""Source-frame Cartesian number and selected-site mass densities."""

import numpy as np

from ...contracts.measurements import cartesian_bin_measure
from ...contracts.outputs import ObservationState
from ...core.grids import covered_bins, in_plane_rotation
from ...core.periodic import PeriodicCell
from ..membrane import HALF_PERIOD_TOLERANCE, LEAFLETS, periodic_face, resolve_leaflets
from . import ProfileBuffer
from ...core.periodic import orthorhombic_lengths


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


def _membrane_markers(table, markers):
    """Require bound markers or an explicit comparable one-anchor-per-residue selection."""
    if len(markers) < 4:
        raise ValueError("Membrane density requires at least four compatible anchors")
    if table.bonded_population_bound:
        if np.setdiff1d(markers, table.anchor_indices, assume_unique=True).size:
            raise ValueError("Membrane density requires the bound one-per-lipid markers")
    elif (np.unique(table.residue_index[markers]).size != len(markers)
          or np.unique(table.atom_name[markers]).size != 1
          or not table.atom_name[markers[0]]
          or np.unique(table.atom_element[markers]).size != 1):
        raise ValueError("Membrane density requires comparable markers of one atom per topology residue")


def _compact_cluster(positions, lengths):
    """Circular-mean fractional center and minimum-image fractional offsets of a compact periodic cluster.

    ``None`` when the mean phasor vanishes or the offsets span half a period
    or more along any axis: there the cluster has no unique image.
    """
    fractions = (positions.astype(float) / lengths) % 1.
    phasor = np.exp(2j * np.pi * fractions).mean(axis=0)
    if np.any(np.abs(phasor) < 1e-6):
        return None
    center = np.angle(phasor) / (2 * np.pi)
    wrapped = (fractions - center + .5) % 1. - .5
    if np.any(np.ptp(wrapped, axis=0) >= .5 - HALF_PERIOD_TOLERANCE):
        return None
    return center, wrapped


def _domain_center(positions, lengths):
    """Historical periodic center, with explicit refusal of a noncompact endpoint."""
    cluster = _compact_cluster(positions, lengths)
    return None if cluster is None else (cluster[0] % 1.) * lengths


def selection_center(positions, lengths):
    """The ``SELECTION_CENTER`` origin: the geometric centroid of a compact selection's coherent image.

    The selection is placed as one image about its circular mean, so a
    selection crossing a periodic boundary has the centroid of its unwrapped
    sites; ``None`` marks a selection without a unique image (``_compact_cluster``).
    """
    cluster = _compact_cluster(positions, lengths)
    if cluster is None:
        return None
    center, wrapped = cluster
    return ((center + wrapped.mean(axis=0)) % 1.) * lengths


def _domain_frame(frame, domains, lengths):
    """The periodic midpoint and ordered lateral axes of two compact domains."""
    first, second = (_domain_center(frame.positions[atoms], lengths) for atoms in domains)
    if first is None or second is None:
        return None
    cell = PeriodicCell(np.diag(lengths))
    vector = cell.minimum_image(second - first)
    if np.any(np.abs(vector) >= lengths * (.5 - HALF_PERIOD_TOLERANCE)):
        return None
    lateral = np.linalg.norm(vector[:2])
    if lateral < 1e-6:
        return None
    x, y = vector[:2] / lateral
    return first + .5 * vector, np.array([[x, -y], [y, x]])


class CartesianDensity(ProfileBuffer):
    """Measure one ordered grid per group using exact source-frame bin measures."""

    def __init__(self, request, binding, bound, table, allowance, stripe_bytes):
        super().__init__(request, binding, allowance)
        self.request = request
        self.atoms = bound.selections[0].atom_indices
        self.rank = len(self.edges)
        self.axis = "xyz".index(self.options["axis"])
        self.membrane = self.options["reference"] == "membrane"
        self.domains = tuple(selection.atom_indices for selection in bound.selections[1:]) if (
            self.options["reference"] == "domain_pair"
        ) else ()
        self.center = bound.selections[1].atom_indices if self.options["reference"] == "selection" else None
        domain_bytes = 256 * (sum(map(len, self.domains)) + (0 if self.center is None else len(self.center)))
        self.leaflets = "leaflet" in request.grouping
        self.by_type = "molecular_type" in request.grouping
        self.markers = (table.anchor_indices if self.by_type else bound.selections[1].atom_indices
                        if self.membrane else self.atoms[:0])
        self.mass = self.options["weighting"] == "mass"
        marker_width = table.molecule_type.dtype.itemsize
        # NumPy histogram padding, projection/partition temporaries and selected-site maps.
        self.require_space(domain_bytes + 384 * (len(self.atoms) + len(self.markers))
                           + (256 + marker_width * 4) * len(table.absent_species)
                           + (256 + marker_width * 4) * len(self.atoms) + 224 * self.cells,
                           "density projection and grouping")
        if self.domains and np.intersect1d(*self.domains, assume_unique=True).size:
            raise ValueError("Protein-relative 2D density requires disjoint ordered domains")
        if self.membrane or self.leaflets:
            _membrane_markers(table, self.markers)
        self.weights = table.atom_mass[self.atoms] if self.mass else None
        if self.by_type:
            self.marker_rows = np.searchsorted(self.markers, self.atoms)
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
            self.rotation = in_plane_rotation(self.options["direction_xy"])
        self.measure = cartesian_bin_measure(self.edges)
        if not np.isfinite(self.measure).all() or np.any(self.measure <= 0):
            raise ValueError("Density bin areas or volumes must be positive and representable")
        self.require_space(domain_bytes + 384 * (len(self.atoms) + len(self.markers)) + 224 * self.cells
                           + 512 * len(groups), "density frame")
        roles = (("bin_weight", "Da" if self.mass else "sites", "float64"),
                 ("bin_measure", "nm²" if self.rank == 2 else "nm³", "float64"))
        if self.rank == 1:
            roles += (("bin_cross_section", "nm²", "float64"),)
        self.prepare(groups, roles, stripe_bytes)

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
        if self.center is not None:
            if self.rank == 1:
                lengths = np.array([face.spacing])
                heights = frame.positions[self.center].astype(float) @ face.normal
                center = selection_center(heights[:, None], lengths)
            else:
                lengths = orthorhombic_lengths(frame.box)
                center = None if lengths is None else selection_center(frame.positions[self.center][:, :self.rank],
                                                                       lengths[:self.rank])
            if center is None:
                return None  # no box, or no unique image of the center: the frame is unavailable
            height = center[0] if self.rank == 1 else None
        if self.rank == 1:
            lengths = np.array([face.spacing])
            origin = face.spacing / 2 if height is None else height
            projected = ((xyz @ face.normal - origin + face.spacing / 2) % face.spacing - face.spacing / 2)[:, None]
            area_nm2 = np.linalg.det(face.cell.box) / face.spacing * .01
            return projected, lengths, area_nm2 * self.measure, partition, None, area_nm2

        lengths = orthorhombic_lengths(frame.box)
        if lengths is None:
            return None
        origin = lengths / 2
        rotation = self.rotation
        if self.domains:
            domain_frame = _domain_frame(frame, self.domains, lengths)
            if domain_frame is None:
                return None
            origin, rotation = domain_frame
        if height is not None:
            origin[self.axis] = height
        if self.center is not None:
            origin[:self.rank] = center
        projected = ((xyz - origin + lengths / 2) % lengths - lengths / 2)[:, :self.rank]
        if rotation is not None:
            projected = projected @ rotation
        return projected, lengths[:self.rank], self.measure, partition, rotation, None

    def _covered(self, lengths, rotation):
        return covered_bins(self.edges, lengths, rotation)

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
        projected, lengths, measure, partition, rotation, cross_section = result
        covered = self._covered(lengths, rotation)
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
                if cross_section is not None:
                    row[2, group] = cross_section
                row[-1, group] = np.where(covered, ObservationState.OBSERVED, ObservationState.INVALID_DENOMINATOR)
