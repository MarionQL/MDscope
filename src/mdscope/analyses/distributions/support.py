"""The periodic support of sampled cells for automatic distribution grids (``core.grids``).

Each predicate is the one its kernel admits a frame by: an orthorhombic cell
for 2D and 3D densities (``core.periodic.orthorhombic_lengths``), a periodic
face for 1D densities (``analyses.membrane.periodic_face``) and the RDF
search's cell admission (``rdf.rdf_cell``, ``rdf.supported_radius``). A frame
a kernel would not measure never limits its grid. Only boxes are read; the
accumulator holds a few numbers however many frames are scanned.
"""
import numpy as np

from ...core.periodic import orthorhombic_lengths
from ..membrane import periodic_face
from .rdf import rdf_cell, supported_radius


class SupportScan:
    """The smallest support of the boxes added, in the receipt layout of ``core.grids.REPLICA_SUPPORT``."""

    def __init__(self):
        self.frames = self.orthorhombic = 0
        self.lengths = np.full(3, np.inf)
        self.spacing = np.full(3, np.inf)
        self.radius = np.inf

    def add(self, box):
        """Add one sampled frame's ``[3, 3]`` Å box, or ``None`` for a frame without one."""
        self.frames += 1
        if box is None:
            return
        lengths = orthorhombic_lengths(box)
        if lengths is not None:
            self.orthorhombic += 1
            self.lengths = np.minimum(self.lengths, lengths)
        for axis in range(3):
            face = periodic_face(box, axis)
            if face is not None:
                self.spacing[axis] = min(self.spacing[axis], face.spacing)
        cell = rdf_cell(box)
        if cell is not None:
            radius = supported_radius(cell)
            if radius > 0:
                self.radius = min(self.radius, radius)

    def receipt(self):
        def finite(value):
            return float(value) if np.isfinite(value) else None

        return {"frames": self.frames, "orthorhombic_frames": self.orthorhombic,
                "orthorhombic_A": [float(value) for value in self.lengths] if self.orthorhombic else None,
                "spacing_A": [finite(value) for value in self.spacing], "rdf_radius_A": finite(self.radius)}
