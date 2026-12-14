"""The periodic support of sampled cells for automatic distribution grids (``core.grids``).

Each predicate is the one its kernel admits a frame by: an orthorhombic cell
for 2D and 3D densities (``core.periodic.orthorhombic_lengths``), a periodic
face for 1D densities (``analyses.membrane.periodic_face``) and the RDF
search's cell admission (``rdf.rdf_cell``, ``rdf.supported_radius``). A frame
a kernel would not measure never limits its grid. Only boxes are read; the
accumulator holds a few numbers however many frames are scanned.

The predicates build full cell factorizations, so a frame is evaluated only
when it could lower a minimum. A box equal to the previous frame's adds
nothing. For an axis-aligned box each predicate's value is, to within ~1e-15
relative, a closed form of its lengths (the length itself for a face spacing;
half the shortest length less the search's guard band for the RDF radius); a
frame whose closed forms all exceed the current minima by ``SKIP_MARGIN``
cannot lower them and is only counted. Every recorded value is a predicate's
own.
"""
import numpy as np

from ...core.periodic import orthorhombic_lengths
from ..contacts.pairs import guard_band
from ..membrane import periodic_face
from .rdf import RADIUS_MARGIN, rdf_cell, supported_radius

# Relative margin above a minimum beyond which an axis-aligned frame's closed forms cannot lower it.
SKIP_MARGIN = 1e-12


class SupportScan:
    """The smallest support of the boxes added, in the receipt layout of ``core.grids.REPLICA_SUPPORT``."""

    def __init__(self):
        self.frames = self.orthorhombic = 0
        self.lengths = np.full(3, np.inf)
        self.spacing = np.full(3, np.inf)
        self.radius = np.inf
        self._last = None

    def add(self, box):
        """Add one sampled frame's ``[3, 3]`` Å box, or ``None`` for a frame without one."""
        self.frames += 1
        if box is None:
            return
        lengths = orthorhombic_lengths(box)
        if lengths is not None:
            self.orthorhombic += 1
            self.lengths = np.minimum(self.lengths, lengths)
        if self._last is not None and np.array_equal(box, self._last):
            return
        self._last = np.array(box, dtype=float)
        aligned = np.all(lengths > 0) and not np.any(box - np.diag(lengths)) if lengths is not None else False
        bound = self.spacing * (1 + SKIP_MARGIN)
        for axis in range(3):
            if aligned and lengths[axis] > bound[axis]:
                continue
            face = periodic_face(box, axis)
            if face is not None:
                self.spacing[axis] = min(self.spacing[axis], face.spacing)
        if aligned:
            shortest, scale = float(lengths.min()), float(lengths.max())
            offset = guard_band(0., scale)
            closed = (shortest / 2 - offset) / (1 + guard_band(1., scale) - offset) * (1 - RADIUS_MARGIN)
            if closed > self.radius * (1 + SKIP_MARGIN):
                return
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
