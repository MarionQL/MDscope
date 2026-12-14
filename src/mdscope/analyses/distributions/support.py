"""The periodic support of sampled cells for automatic distribution grids (``core.grids``).

Each predicate is the one its kernel admits a frame by: an orthorhombic cell
for 2D and 3D densities (``core.periodic.orthorhombic_lengths``), a periodic
face for 1D densities (``analyses.membrane.periodic_face``) and the RDF
search's cell admission (``rdf.rdf_cell``, ``rdf.supported_radius``). A frame
a kernel would not measure never limits its grid. Only boxes are read; the
accumulator holds a few numbers however many frames are scanned.

The RDF radius is kept twice: over every cell the search admits (bulk
normalization) and over the admitted orthorhombic cells alone, since an
aqueous slab is measured in no other. The scan does not know a run's slab,
so the second radius conservatively includes orthorhombic cells too thin for
it. The largest orthorhombic lengths say whether any sampled cell is thick
enough for a configured slab.

Axis-aligned cells, almost every frame of an orthorhombic simulation, are
evaluated together (``SupportScan.extend``): for a diagonal cell every
predicate is its lengths or a few products of them, computed by the same
floating-point operations as the predicate (each face's cross product has
one nonzero component, so its norm is that component exactly, and its unit
normal is a unit axis), and the recorded extremes are bitwise those the
predicates give frame by frame. Other cells build the predicates' full
factorizations, once per distinct consecutive box.
"""
import numpy as np

from ...core.periodic import orthorhombic_lengths
from ..contacts.pairs import guard_band
from ..membrane import periodic_face
from .rdf import RADIUS_MARGIN, rdf_cell, supported_radius


class SupportScan:
    """The smallest support of the boxes added, in the receipt layout of ``core.grids.REPLICA_SUPPORT``."""

    def __init__(self):
        self.frames = self.orthorhombic = 0
        self.lengths = np.full(3, np.inf)
        self.largest = np.full(3, -np.inf)
        self.spacing = np.full(3, np.inf)
        self.radius = self.orthorhombic_radius = np.inf
        self._last = None

    def add(self, box):
        """Add one sampled frame's ``[3, 3]`` Å box, or ``None`` for a frame without one."""
        lengths = None if box is None else orthorhombic_lengths(box)
        if lengths is not None and not np.any(box - np.diag(lengths)):
            self.extend(lengths[None])
            return
        self.frames += 1
        if box is None:
            return
        if lengths is not None:
            self.orthorhombic += 1
            self.lengths = np.minimum(self.lengths, lengths)
            self.largest = np.maximum(self.largest, lengths)
        if self._last is not None and np.array_equal(box, self._last):
            return
        self._last = np.array(box, dtype=float)
        for axis in range(3):
            face = periodic_face(box, axis)
            if face is not None:
                self.spacing[axis] = min(self.spacing[axis], face.spacing)
        cell = rdf_cell(box)
        if cell is not None:
            radius = supported_radius(cell)
            if radius > 0:
                self.radius = min(self.radius, radius)
                if lengths is not None:
                    self.orthorhombic_radius = min(self.orthorhombic_radius, radius)

    def extend(self, lengths):
        """Add frames whose boxes are the axis-aligned cells ``diag(lengths)`` (``[frame, 3]`` Å, finite, positive).

        Each value is the predicate's own: the orthorhombic lengths and each
        face's spacing (the axis vector along its unit normal) are the
        diagonal; the RDF radius is ``supported_radius`` of the narrowest
        width, determinant over the largest face area, and the largest
        coordinate scale, the longest length.
        """
        lengths = np.asarray(lengths, dtype=np.float64).reshape(-1, 3)
        if not len(lengths):
            return
        if not (np.isfinite(lengths).all() and (lengths > 0).all()):
            raise ValueError("Axis-aligned cells need finite positive lengths")
        self.frames += len(lengths)
        self.orthorhombic += len(lengths)
        self.lengths = np.minimum(self.lengths, lengths.min(axis=0))
        self.largest = np.maximum(self.largest, lengths.max(axis=0))
        self.spacing = np.minimum(self.spacing, lengths.min(axis=0))
        boxes = np.zeros((len(lengths), 3, 3))
        boxes[:, [0, 1, 2], [0, 1, 2]] = lengths
        volume = np.linalg.det(boxes)
        areas = np.abs(lengths[:, [1, 2, 0]] * lengths[:, [2, 0, 1]])  # the face of axis 0, 1 and 2
        scale = lengths.max(axis=1)
        offset = guard_band(0., scale)
        radius = (volume / areas.max(axis=1) / 2 - offset) / (1 + guard_band(1., scale) - offset) * (1 - RADIUS_MARGIN)
        radius = radius[radius > 0]
        if len(radius):
            self.radius = min(self.radius, float(radius.min()))
            self.orthorhombic_radius = min(self.orthorhombic_radius, float(radius.min()))

    def receipt(self):
        def finite(value):
            return float(value) if np.isfinite(value) else None

        return {"frames": self.frames, "orthorhombic_frames": self.orthorhombic,
                "orthorhombic_A": [float(value) for value in self.lengths] if self.orthorhombic else None,
                "orthorhombic_max_A": [float(value) for value in self.largest] if self.orthorhombic else None,
                "spacing_A": [finite(value) for value in self.spacing], "rdf_radius_A": finite(self.radius),
                "rdf_orthorhombic_radius_A": finite(self.orthorhombic_radius)}
