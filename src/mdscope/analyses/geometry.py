"""Source-frame geometry and complete eligible atom-site proximity."""

import json

import numpy as np

from ..contracts.measurements import estimator_definition
from ..contracts.outputs import EvidenceBatch, ObservationState
from ..core.molecules import residue_keys
from ..core.periodic import PeriodicCell, SelectionImage


_RECONSTRUCTED = {"endpoint_distance", "projected_endpoint_displacement", "relative_position",
                  "orientation_relative_to_reference", "signed_axis_crossing_angle", "spatial_span"}


def signed_crossing(u, v, separation):
    """Signed degrees with handedness (u × v) · separation."""
    cross = np.cross(u, v)
    handed = float(cross @ separation)
    scale = np.linalg.norm(u) * np.linalg.norm(v) * np.linalg.norm(separation)
    if scale == 0 or abs(handed) <= 1e-12 * scale:
        return None
    return float(np.copysign(np.degrees(np.arctan2(np.linalg.norm(cross), u @ v)), handed))


def projected_displacement(displacement, axis, *, planar=False):
    """Project onto an ordered axis or take the magnitude in its plane."""
    norm = np.linalg.norm(axis)
    if norm == 0:
        return None
    unit = axis / norm
    component = float(displacement @ unit)
    return float(np.linalg.norm(displacement - component * unit)) if planar else component


def principal_axis(sites, weights=None):
    """Unit principal axis of reconstructed sites, oriented from the first site toward the last.

    The axis is the covariance eigenvector of the largest eigenvalue, with
    equal (COG) or mass (COM) weights. Selection order is ascending topology
    order, which is sequence order for polymers, so the axis is
    sequence-oriented. A degenerate largest eigenvalue, or a last-minus-first
    displacement with no component along the axis, has no defined axis.
    """
    if len(sites) < 2:
        return None
    weights = np.ones(len(sites)) if weights is None else np.asarray(weights, dtype=float)
    center = np.average(sites, axis=0, weights=weights)
    centered = sites - center
    values, vectors = np.linalg.eigh((centered * weights[:, None]).T @ centered / weights.sum())
    if values[2] <= 0 or values[2] - values[1] <= 1e-12 * values[2]:
        return None
    axis = vectors[:, 2]
    sign = float((sites[-1] - sites[0]) @ axis)
    if abs(sign) <= 1e-12 * max(float(np.linalg.norm(sites[-1] - sites[0])), 1e-300):
        return None
    return axis if sign > 0 else -axis


def nearest_distance(cell, target, partner, *, scratch_bytes, positions=None):
    """Complete minimum over all eligible site pairs with bounded scratch.

    With ``positions``, ``target`` and ``partner`` are atom indices into it and
    coordinates are gathered one tile at a time, so no copy of a whole
    selection is held; otherwise they are coordinates.
    """
    tile = scratch_bytes // 256
    if tile < 1:
        raise ValueError("Nearest distance requires at least 256 scratch bytes")
    if not len(target) or not len(partner):
        return None
    best = np.inf
    gather = (lambda sites: positions[sites]) if positions is not None else np.asarray
    partner = np.asarray(partner)
    for start in range(0, len(target), tile):
        for site in gather(np.asarray(target)[start:start + tile]):
            for offset in range(0, len(partner), tile):
                displacement = cell.minimum_image(gather(partner[offset:offset + tile]) - site)
                best = min(best, np.einsum("ij,ij->i", displacement, displacement).min())
    return float(np.sqrt(best))


def dihedral(cell, points):
    """Ordered periodic torsion in [-180, 180] degrees."""
    bonds = cell.minimum_image(np.diff(points, axis=0))
    # A torsion bond vector is a unique image only below half the narrowest cell width.
    if np.any(np.einsum("ij,ij->i", bonds, bonds) >= (cell.width / 2) ** 2):
        return None
    u, axis, v = bonds
    norm = np.linalg.norm(axis)
    if norm == 0:
        return None
    axis /= norm
    first = -(u - (u @ axis) * axis)
    last = v - (v @ axis) * axis
    if min(np.linalg.norm(first), np.linalg.norm(last)) <= 1e-12:
        return None
    return float(np.degrees(np.arctan2(np.cross(axis, first) @ last, first @ last)))


class Geometry:
    """Bind ordered geometry selections and emit one canonical evidence role."""

    coordinate_role = "source"

    def __init__(self, request, binding, bound, table, allowance):
        self.keys = (request.key,)
        self.binding, self.allowance = binding, allowance
        self.estimator = request.key.estimator_id
        self.role, = estimator_definition(self.estimator).required_evidence_roles
        self.options = {key: json.loads(value) for key, value in request.criterion_values}
        self.axis = np.asarray(self.options.get("axis", (0., 0., 1.)), dtype=float)
        self.sites = tuple(selection.atom_indices for selection in bound.selections)
        self.weights = [None] * len(self.sites)
        # Multi-site endpoints and spans follow the shared reconstruction policy.
        self.images = ([SelectionImage(table.bonds, sites, table.atom_index.size) for sites in self.sites]
                       if self.estimator in _RECONSTRUCTED else [])
        for i, mode in enumerate(self.options.get("endpoints", ())):
            if mode == "atom" and len(self.sites[i]) != 1:
                raise ValueError("An atom endpoint must bind one site")
            if mode == "com":
                mass = table.atom_mass[self.sites[i]]
                if mass.size and (not np.isfinite(mass).all() or np.any(mass <= 0)):
                    raise ValueError("A COM endpoint requires positive topology masses")
                self.weights[i] = mass
        self.rows = []
        tag = request.key.run_id
        if self.estimator == "minimum_distance_proximity":
            # One group per target residue under its canonical cross-replica identity.
            target, partner = self.sites
            residues = table.residue_index[target]
            keys = residue_keys(table, residues)
            self.targets = tuple(target[residues == index] for index in np.unique(residues)) or (target,)
            self.partner = partner
            self.groups = tuple((keys[int(table.residue_index[atoms[0]])] if atoms.size else "unavailable", tag)
                                for atoms in self.targets)
            # One partner tile at a time, sized each frame from what the retained rows leave.
            allowance.require_batch(f"{tag}: nearest-distance tiles", 256, "Run with more memory.")
            if np.intersect1d(target, partner).size:
                raise ValueError("Nearest-distance target and partner selections must be disjoint")
        elif self.estimator == "conformational_categories":
            self.groups = tuple((tag, interval[0]) for interval in self.options["bins"])
        elif self.estimator == "relative_position":
            # One signed component of selection − reference per named orthonormal frame axis.
            self.frame = np.asarray([vector for _, vector in self.options["frame"]], dtype=float)
            self.frame /= np.linalg.norm(self.frame, axis=1)[:, None]
            self.groups = tuple((tag, component) for component, _ in self.options["frame"])
        else:
            self.groups = ((tag,),)
        # One retained row of Python floats per frame, with its share of the flushed arrays.
        self.frame_bytes = 64 + 64 * len(self.groups)
        self.unit = ("dimensionless" if self.options.get("output") == "cosine" else
                     "°" if self.estimator == "orientation_relative_to_reference" or self.role == "circular_angle"
                     else "indicator" if self.role == "eligible_state" else "Å")

    def update(self, frame):
        """Reduce one borrowed frame without retaining coordinates."""
        values = [None] * len(self.groups)
        if frame.valid and frame.box is not None:
            try:
                cell = PeriodicCell(frame.box)
            except (ValueError, np.linalg.LinAlgError):
                cell = None
            if cell is not None:
                values = self._measure(cell, frame.positions)
        self.rows.append(values)

    def _measure(self, cell, positions):
        estimator = self.estimator
        if estimator == "minimum_distance_proximity":
            # Coordinates are gathered tile by tile from the frame: no copy of a whole selection is held.
            scratch = max(256, self.allowance.scratch())
            return [nearest_distance(cell, atoms, self.partner, scratch_bytes=scratch, positions=positions)
                    for atoms in self.targets]
        if any(not sites.size for sites in self.sites):
            return [None] * len(self.groups)
        if estimator in {"dihedral_angle", "conformational_categories"}:
            angle = dihedral(cell, np.stack([positions[sites[0]] for sites in self.sites]))
            if estimator == "dihedral_angle":
                return [angle]
            if angle is None:
                return [None] * len(self.groups)
            angle = (angle + 180.) % 360. - 180.
            return [float(lo <= angle < hi) for _, lo, hi in self.options["bins"]]
        placed = [image.place(cell, positions) for image in self.images]
        if any(points is None for points in placed):
            return [None] * len(self.groups)
        if estimator == "spatial_span":
            return [float(np.ptp(placed[0] @ (self.axis / np.linalg.norm(self.axis))))]
        points = [np.average(sites, axis=0, weights=weights) for sites, weights in zip(placed, self.weights)]
        if estimator == "relative_position":
            # The selection's displacement from its reference, as their exact nearest image.
            return [float(c) for c in self.frame @ cell.minimum_image(points[0] - points[1])]
        vectors, centers = self._vectors(cell, placed, points)
        if any(vector is None for vector in vectors):
            return [None]
        if estimator == "signed_axis_crossing_angle":
            return [signed_crossing(vectors[0], vectors[1], cell.minimum_image(centers[1] - centers[0]))]
        delta = vectors[0]
        if estimator == "endpoint_distance":
            return [float(np.linalg.norm(delta))]
        if estimator == "projected_endpoint_displacement":
            # One declared component per request: the signed axial or the planar component.
            return [projected_displacement(delta, self.axis, planar=self.options.get("planar", False))]
        reference = vectors[1] if len(vectors) > 1 else self.axis
        norm = np.linalg.norm(delta) * np.linalg.norm(reference)
        if norm == 0:
            return [None]
        cosine = float(np.clip(delta @ reference / norm, -1, 1))
        if self.options["convention"] == "axial":
            cosine = abs(cosine)
        return [cosine if self.options["output"] == "cosine" else float(np.degrees(np.arccos(cosine)))]

    def _vectors(self, cell, placed, points):
        """Ordered vectors and their centers: endpoint pairs head − tail, or principal axes of single sites.

        Endpoint vectors are their exact nearest image; a vector's center is
        its tail. For orientation, a site-defined reference vector (two sites)
        follows the measured vector.
        """
        vectors, centers, index = [], [], 0
        principal = self.options.get("vector") == "principal"
        count = 2 if self.estimator == "signed_axis_crossing_angle" else 1
        for slot in range(count + (self.options.get("reference") == "sites")):
            if principal and slot < count:
                vectors.append(principal_axis(placed[index], self.weights[index]))
                centers.append(points[index])
                index += 1
            else:
                vectors.append(cell.minimum_image(points[index + 1] - points[index]))
                centers.append(points[index])
                index += 2
        return vectors, centers

    def flush(self, grid):
        """Publish frame values with explicit unsupported cells."""
        values = np.asarray(self.rows, dtype=float)
        self.rows.clear()
        observed = np.isfinite(values)
        states = np.where(observed, ObservationState.OBSERVED, ObservationState.MISSING_OBSERVATION)
        return (EvidenceBatch(self.binding, grid, self.role, self.unit, self.groups, values,
                              states.astype(np.uint8), observed),)
