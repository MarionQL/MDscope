"""Automatic distribution grids: the periodic support every sampled frame of every replica offers.

A distribution axis without explicit boundaries is resolved once for the
whole study (``pipeline.grids``), never per replica, so every system and
replica is measured on one physical grid. Each replica's sampled frames are
scanned for the smallest periodic geometry they offer (``REPLICA_SUPPORT``):

* ``orthorhombic_A``: axis-aligned cell lengths ``[Lx, Ly, Lz]`` of the frames
  with an orthorhombic cell, the only cells 2D and 3D densities measure;
* ``spacing_A``: the periodic face spacing along each axis, which 1D densities
  wrap by (triclinic faces whose normal is not sheared included);
* ``rdf_radius_A``: the radius below which the RDF search admits the cell
  (``analyses.distributions.rdf.supported_radius``).

Every grid coordinate is wrapped about its origin into the half-open periodic
interval of its cell: ``[-L/2, L/2)``. A frame-fixed axis is therefore
supported to ``L/2`` of its smallest cell (``half_extents``); a grid that
rotates in the plane is supported to the half-width the rotation leaves of
both cell axes. ``config.runs`` rounds each supported half-extent inward to a
whole number of widths around the origin, so boundaries never extrapolate
beyond any sampled cell, and checks the grid size before any edge array is
built. The supports, their limiting replicas and the resolved edges are
recorded in every replica's input receipt.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite, sqrt

import numpy as np

POLICY = "periodic-support/1"
REPLICA_SUPPORT = ("frames", "orthorhombic_frames", "orthorhombic_A", "spacing_A", "rdf_radius_A")
# A grid rotated each frame (domain_pair) keeps a relative margin inside its
# supported half-width, so the kernel's floating-point coverage test admits its
# outermost bins at every angle. A fixed rotation is held to that test exactly.
ROTATION_MARGIN = 1e-12


def in_plane_rotation(direction):
    """The 2D density kernel's rotation for a fixed in-plane direction ``[x, y]``: grid x along it."""
    x, y = np.asarray(direction, dtype=float) / np.linalg.norm(direction)
    return np.array([[x, -y], [y, x]])


def covered_bins(edges, lengths, rotation=None):
    """Which bins of a grid centered on its origin lie inside the half-open periodic interval of every cell axis.

    The density kernel marks each uncovered bin of a measured frame an invalid
    denominator; automatic boundaries are resolved so that none is.
    """
    if rotation is not None:
        x, y = (edge[:-1] + np.diff(edge) / 2 for edge in edges)
        dx, dy = (np.diff(edge) / 2 for edge in edges)
        bounds = []
        for (a, b), period in zip(rotation, lengths, strict=True):
            bounds.append(np.abs(a * x[:, None] + b * y) + abs(a) * dx[:, None] + abs(b) * dy <= period / 2)
        return bounds[0] & bounds[1]
    covered = np.ones(tuple(len(edge) - 1 for edge in edges), dtype=bool)
    for i, (edge, length) in enumerate(zip(edges, lengths, strict=True)):
        shape = [1] * len(edges)
        shape[i] = -1
        covered &= ((edge[:-1] >= -length / 2) & (edge[1:] <= length / 2)).reshape(shape)
    return covered


def _length(value):
    return type(value) is float and isfinite(value) and value > 0


def valid_support(support):
    """Whether ``support`` has the structure of one replica's scanned support."""
    if not isinstance(support, dict) or tuple(sorted(support)) != tuple(sorted(REPLICA_SUPPORT)):
        return False
    frames, orthorhombic = support["frames"], support["orthorhombic_frames"]
    lengths, spacing, radius = support["orthorhombic_A"], support["spacing_A"], support["rdf_radius_A"]
    return (type(frames) is int and frames >= 1 and type(orthorhombic) is int and 0 <= orthorhombic <= frames
            and (lengths is None if not orthorhombic else isinstance(lengths, list) and len(lengths) == 3
                 and all(map(_length, lengths)))
            and isinstance(spacing, list) and len(spacing) == 3
            and all(value is None or _length(value) for value in spacing)
            and (radius is None or _length(radius)))


@dataclass(frozen=True)
class Limit:
    """One supported half-extent (or radius) and where it comes from."""

    value: float
    constraint: str
    replica: str

    def receipt(self, axis):
        return {"axis": axis, "supported_A": self.value, "constraint": self.constraint, "replica": self.replica}


class GridSupport:
    """The study's smallest periodic support over every scanned replica, with its limiting replicas."""

    def __init__(self, replicas):
        if not replicas:
            raise ValueError("Automatic grids need at least one scanned replica")
        self.replicas = dict(replicas)
        for name, support in self.replicas.items():
            if not valid_support(support):
                raise ValueError(f"{name}: invalid periodic support")

    def _smallest(self, read, constraint, what):
        found = [(read(support), name) for name, support in sorted(self.replicas.items())]
        missing = [name for value, name in found if value is None]
        if missing:
            raise ValueError(f"{', '.join(missing)}: no sampled frame has {what}, so automatic boundaries cannot "
                             "be resolved; set explicit bins or edges_A")
        value, name = min(found)  # ties: the first replica in name order
        return Limit(value, constraint, name)

    def cartesian(self, axes, rank, rotation):
        """Supported half-extents of a Cartesian grid's axes.

        ``axes`` are the source axis indices of the grid's axes (1D: the
        density axis; 2D: x, y; 3D: x, y, z). ``rotation`` is ``None`` for a
        frame-fixed grid, the kernel's rotation matrix of a fixed rotated 2D
        grid (``in_plane_rotation``), or ``"any"`` for a grid whose in-plane
        rotation is set each frame (``domain_pair``). A rotated grid is square:
        both axes share the half-width the rotation leaves of the narrower
        cell axis; ``config.runs`` then holds a fixed rotation's outermost
        bins to ``covered_bins`` against both smallest cell lengths.
        """
        if rank == 1:
            axis = axes[0]
            limit = self._smallest(lambda item: item["spacing_A"][axis], "periodic face spacing",
                                   f"a periodic face normal to {'xyz'[axis]}")
            return [Limit(limit.value / 2, limit.constraint, limit.replica)]
        limits = [self._smallest(lambda item, axis=axis: (item["orthorhombic_A"] or [None] * 3)[axis],
                                 "orthorhombic cell length", "an orthorhombic cell") for axis in axes]
        if rotation is None:
            return [Limit(item.value / 2, item.constraint, item.replica) for item in limits]
        narrowest = min(limits[:2], key=lambda item: item.value)
        if isinstance(rotation, str):
            half = narrowest.value / 2 / sqrt(2.) * (1 - ROTATION_MARGIN)
            constraint = "orthorhombic cell length / 2√2 (grid rotated each frame)"
        else:
            half = narrowest.value / 2 / float(np.abs(rotation[0]).sum())
            constraint = "orthorhombic cell length (fixed rotated grid)"
        return [Limit(half, constraint, narrowest.replica)] * rank

    def lengths(self, axes):
        """The smallest orthorhombic length of each source axis over every replica."""
        return [self._smallest(lambda item, axis=axis: (item["orthorhombic_A"] or [None] * 3)[axis],
                               "orthorhombic cell length", "an orthorhombic cell").value for axis in axes]

    def radius(self):
        """The radius every replica's RDF search admits."""
        return self._smallest(lambda item: item["rdf_radius_A"], "RDF periodic search radius",
                              "a periodic cell the RDF search admits")

    def receipt(self):
        return {name: dict(support) for name, support in sorted(self.replicas.items())}
