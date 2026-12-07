"""Ordered radial pair counts and matched periodic reference exposures."""

import numpy as np
from MDAnalysis.lib.mdamath import triclinic_box, triclinic_vectors

from ...contracts.measurements import radial_shell_volumes
from ...contracts.outputs import ObservationState
from ...core.periodic import PeriodicCell
from ..contacts.pairs import CANDIDATE_BYTES, SITE_BYTES, _guard, contact_pairs
from . import ProfileBuffer, orthorhombic_lengths


def radial_exposure(edges_A, reference_density_A3, eligible_target_count):
    """Expected ordered pairs from full spherical shells in the configured reference."""
    return radial_shell_volumes(edges_A) * (reference_density_A3 * eligible_target_count)


def aqueous_slab_density(positions, membrane, lengths, half_width_A, axis):
    """Selected aqueous sites per geometric volume outside a periodic membrane slab.

    The caller requires axis-aligned orthorhombic geometry. The circular
    reference and strict outside-slab count are the historical solvation
    rule. Missing center and empty or collapsed references are distinct.
    """
    length = lengths[axis]
    if not 0 < half_width_A < length / 2:
        return None, ObservationState.INVALID_DENOMINATOR
    angles = 2 * np.pi * membrane[:, axis] / length
    center_vector = np.mean(np.exp(1j * angles))
    if abs(center_vector) < 1e-5:
        return None, ObservationState.MISSING_OBSERVATION
    center = (np.angle(center_vector) % (2 * np.pi)) * length / (2 * np.pi)
    distance = (positions[:, axis] - center + length / 2) % length - length / 2
    count = int(np.count_nonzero(np.abs(distance) > half_width_A))
    volume = float(np.prod(lengths) * (1 - 2 * half_width_A / length))
    if not count or not 0 < volume < np.inf:
        return None, ObservationState.INVALID_DENOMINATOR
    return count / volume, ObservationState.OBSERVED


def rdf_histogram(frame, target, partner, request, *, cell, edges, scratch_bytes):
    """Accumulate matched target-to-partner distances with bounded exact search.

    Every non-self ordered pair is counted once. For overlapping selections
    each orientation has its own target when both atoms qualify for both roles.
    The final edge is inclusive, as in the historical radial histogram.
    """
    if frame.coordinate_role != request.coordinate_role:
        raise ValueError("Incompatible RDF source phase")
    counts = np.zeros(len(edges) - 1, dtype=np.int64)
    for _, _, square in contact_pairs(cell, frame.positions, target, partner, cutoff=edges[-1],
                                      scratch_bytes=scratch_bytes):
        counts += np.histogram(np.sqrt(square), bins=edges)[0]
    return counts


class RadialDistribution(ProfileBuffer):
    """Source-phase radial histograms with explicit full-cell or aqueous normalization."""

    def __init__(self, request, binding, bound, stripe_bytes):
        super().__init__(request, binding)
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
        self.search_bytes = self.budget * 3 // 4 - 8192 - self.fixed_charge
        self.overlap = len(np.intersect1d(self.target, self.partner, assume_unique=True))
        if self.aqueous and self.overlap:
            raise ValueError("Aqueous RDF requires disjoint target and partner sites for the matched reference")
        if len(self.target) * len(self.partner) > 2 ** 53:
            raise ValueError("RDF pair count exceeds the exact retained integer range. Narrow the selections")
        shells = radial_exposure(self.edges[0], 1., 1)
        if not np.isfinite(shells).all() or np.any(shells <= 0):
            raise ValueError("RDF shell volumes must be positive and representable")
        self.prepare(((self.options["reference"], self.options["partner_name"]),),
                     (("radial_pair_count", "pairs", "int64"),
                      ("radial_expected_pairs", "pairs", "float64"),
                      ("radial_target_count", "sites", "int64"),
                      ("radial_reference_density", "sites/Å³", "float64")), stripe_bytes)

    def update(self, frame):
        row = self.reserve_row()
        row[-1] = ObservationState.MISSING_OBSERVATION
        self.rows.append(row)
        if not frame.valid:
            return
        if not len(self.partner):
            row[-1] = ObservationState.ABSENT_POPULATION
            return
        if frame.box is None:
            return
        try:
            cell = PeriodicCell(frame.box)
        except (ValueError, np.linalg.LinAlgError):
            return
        dimensions = triclinic_box(*cell.box)
        if not np.allclose(triclinic_vectors(dimensions), cell.box, rtol=0,
                           atol=1e-6 * float(np.abs(cell.box).max())):
            return
        guard = _guard(cell, frame.positions, self.radius, (self.target, self.partner))
        if self.radius + guard >= cell.width / 2:
            return
        if self.aqueous:
            lengths = orthorhombic_lengths(frame.box)
            if lengths is None:
                return
            rho, state = aqueous_slab_density(frame.positions[self.partner], frame.positions[self.membrane],
                                              lengths, self.options["half_width_A"], self.axis)
            if state != ObservationState.OBSERVED:
                row[-1] = state
                return
        else:
            # Each overlapping target excludes itself from the matched ideal
            # reference as well as the measured ordered pair population.
            rho = (len(self.partner) - self.overlap / len(self.target)) / np.linalg.det(cell.box)
        exposure = radial_exposure(self.edges[0], rho, len(self.target))
        if not np.isfinite(exposure).all() or np.any(exposure <= 0):
            row[-1] = ObservationState.INVALID_DENOMINATOR
            return
        row[0, 0] = rdf_histogram(frame, self.target, self.partner, self.request, cell=cell,
                                  edges=self.edges[0], scratch_bytes=self.search_bytes)
        row[1, 0] = exposure
        row[2, 0] = len(self.target)
        row[3, 0] = rho
        row[-1] = ObservationState.OBSERVED
