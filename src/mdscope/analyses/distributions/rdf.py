"""Ordered radial pair counts and matched periodic reference exposures."""

import numpy as np
from MDAnalysis.lib.mdamath import triclinic_box, triclinic_vectors

from ...contracts.measurements import radial_shell_volumes
from ...contracts.outputs import ObservationState
from ...core.periodic import PeriodicCell
from ..contacts.pairs import CANDIDATE_BYTES, SITE_BYTES, _guard, contact_pairs, guard_band
from . import ProfileBuffer
from ...core.periodic import orthorhombic_lengths


def rdf_cell(box):
    """The periodic cell the RDF search admits for a frame's ``[3, 3]`` Å box, or ``None``.

    The cell must be finite and right-handed, and representable by its
    lengths and angles (the convention the search reconstructs it from).
    """
    if box is None:
        return None
    try:
        cell = PeriodicCell(box)
    except (ValueError, np.linalg.LinAlgError):
        return None
    dimensions = triclinic_box(*cell.box)
    if not np.allclose(triclinic_vectors(dimensions), cell.box, rtol=0,
                       atol=1e-6 * float(np.abs(cell.box).max())):
        return None
    return cell


# Relative margin kept inside the supported radius, so a cutoff resolved from it
# also passes the search's own floating-point admission test.
RADIUS_MARGIN = 1e-12


def supported_radius(cell):
    """The radius below which every cutoff passes the search's periodic admission in ``cell``.

    A frame is searched only while ``cutoff + guard < width / 2``: below half
    the narrowest cell width, with the candidate band (``guard_band``) at the
    scale of the largest coordinate of the cell's primary image. Searched
    coordinates farther out (unwrapped) widen the band and can leave a frame
    unsupported, as for any explicit cutoff.
    """
    scale = float(np.abs(cell.box).sum(axis=0).max())
    offset = guard_band(0., scale)
    return (cell.width / 2 - offset) / (1 + guard_band(1., scale) - offset) * (1 - RADIUS_MARGIN)


def radial_exposure(edges_A, reference_density_A3, eligible_target_count):
    """Expected ordered pairs from full spherical shells in the configured reference."""
    return radial_shell_volumes(edges_A) * (reference_density_A3 * eligible_target_count)


def aqueous_slab_density(positions, membrane, lengths, half_width_A, axis):
    """Selected aqueous sites and geometric volume outside a periodic membrane slab.

    Return the selected count and geometric volume used to form the density.
    The circular center and strict outside-slab count preserve the historical
    orthorhombic rule and distinguish missing geometry from invalid support.
    """
    length = lengths[axis]
    if not 0 < half_width_A < length / 2:
        return 0, 0., ObservationState.INVALID_DENOMINATOR
    angles = 2 * np.pi * membrane[:, axis] / length
    center_vector = np.mean(np.exp(1j * angles))
    if abs(center_vector) < 1e-5:
        return 0, 0., ObservationState.MISSING_OBSERVATION
    center = (np.angle(center_vector) % (2 * np.pi)) * length / (2 * np.pi)
    distance = (positions[:, axis] - center + length / 2) % length - length / 2
    count = int(np.count_nonzero(np.abs(distance) > half_width_A))
    volume = float(np.prod(lengths) * (1 - 2 * half_width_A / length))
    if not count or not 0 < volume < np.inf:
        return 0, 0., ObservationState.INVALID_DENOMINATOR
    return count, volume, ObservationState.OBSERVED


def rdf_histogram(frame, target, partner, request, *, cell, edges, scratch_bytes, limit_bytes=None):
    """Accumulate matched target-to-partner distances with bounded exact search.

    Every non-self ordered pair is counted once. For overlapping selections
    each orientation has its own target when both atoms qualify for both roles.
    The final edge is inclusive, as in the historical radial histogram.
    """
    if frame.coordinate_role != request.coordinate_role:
        raise ValueError("Incompatible RDF source phase")
    counts = np.zeros(len(edges) - 1, dtype=np.int64)
    for _, _, square in contact_pairs(cell, frame.positions, target, partner, cutoff=edges[-1],
                                      scratch_bytes=scratch_bytes, limit_bytes=limit_bytes, remedy="Run with more memory, or narrow the selections"):
        counts += np.histogram(np.sqrt(square), bins=edges)[0]
    return counts


class RadialDistribution(ProfileBuffer):
    """Source-phase radial histograms with explicit full-cell or aqueous normalization."""

    def __init__(self, request, binding, bound, allowance, stripe_bytes):
        super().__init__(request, binding, allowance)
        self.request = request
        self.target, self.partner = (selection.atom_indices for selection in bound.selections[:2])
        self.aqueous = self.options["reference"] == "aqueous"
        self.membrane = bound.selections[2].atom_indices if self.aqueous else self.target[:0]
        if self.aqueous:
            self.axis = "xyz".index(self.options["axis"])
        self.radius = float(self.edges[0][-1])
        self.fixed_charge = (SITE_BYTES * (len(self.target) + len(self.partner) + 27)
                             + 128 * len(self.membrane) + 192 * self.cells)
        self.require_space(self.fixed_charge + CANDIDATE_BYTES, "RDF setup and candidate search")
        self.overlap = binding.radial_population[2]
        if self.aqueous and self.overlap:
            raise ValueError("Aqueous RDF requires disjoint target and partner sites for the matched reference")
        self.shells = radial_shell_volumes(self.edges[0])
        if not np.isfinite(self.shells).all() or np.any(self.shells <= 0):
            raise ValueError("RDF shell volumes must be positive and representable")
        self.prepare(((self.options["reference"], self.options["partner_name"]),),
                     (("radial_pair_count", "pairs", "int64"),
                      ("radial_expected_pairs", "pairs", "float64"),
                      ("radial_target_count", "sites", "int64"),
                      ("radial_reference_density", "sites/Å³", "float64"),
                      ("radial_reference_count", "sites", "int64"),
                      ("radial_reference_volume", "Å³", "float64")), stripe_bytes)

    def update(self, frame):
        row = self.reserve_row()
        row[-1] = ObservationState.MISSING_OBSERVATION
        self.rows.append(row)
        if not frame.valid:
            return
        if not len(self.partner):
            row[-1] = ObservationState.ABSENT_POPULATION
            return
        cell = rdf_cell(frame.box)
        if cell is None:
            return
        guard = _guard(cell, frame.positions, self.radius, (self.target, self.partner))
        if self.radius + guard >= cell.width / 2:
            return
        if self.aqueous:
            lengths = orthorhombic_lengths(frame.box)
            if lengths is None:
                return
            reference_count, reference_volume, state = aqueous_slab_density(frame.positions[self.partner], frame.positions[self.membrane],
                                              lengths, self.options["half_width_A"], self.axis)
            if state != ObservationState.OBSERVED:
                row[-1] = state
                return
        else:
            reference_count = len(self.partner)
            reference_volume = np.linalg.det(cell.box)
        # Each overlapping target excludes itself from the matched ideal
        # reference as well as the measured ordered pair population.
        rho = (reference_count - self.overlap / len(self.target)) / reference_volume
        exposure = self.shells * (rho * len(self.target))
        if not np.isfinite(exposure).all() or np.any(exposure <= 0):
            row[-1] = ObservationState.INVALID_DENOMINATOR
            return
        row[0, 0] = rdf_histogram(frame, self.target, self.partner, self.request, cell=cell,
                                  edges=self.edges[0],
                                  scratch_bytes=max(CANDIDATE_BYTES, self.allowance.scratch(8192 + self.fixed_charge)),
                                  limit_bytes=self.allowance.batch - 8192 - self.fixed_charge)
        row[1, 0] = exposure
        row[2, 0] = len(self.target)
        row[3, 0] = rho
        row[4, 0] = reference_count
        row[5, 0] = reference_volume
        row[-1] = ObservationState.OBSERVED
