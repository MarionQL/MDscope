"""Membrane geometry and lipid order on the shared periodic source frame.

``WholeLeafletAPL`` is the accepted whole-leaflet APL producer (#360).
``MembraneGeometry`` produces #353's global thickness, local bilayer-normal
deviation, signed surface distance and lipid C–H order. All of its runs share
one periodic face and one leaflet resolution per frame and axis. Both
producers resolve leaflets with the same periodic band rule (``_periodic_bands``).

Conventions shared by the #353 estimators:

* The face of configured axis ``k`` is spanned by the two other cell
  vectors. Its unit normal points along increasing fractional coordinate
  ``k``. The cell vector ``k`` must be parallel to that normal: in-plane shear
  is supported, but a frame with normal shear is a missing observation.
* Leaflets are the two periodic bands of every bound one-per-lipid marker
  (``IdentityTable.anchor_indices``) along the normal, labelled lower then
  upper from the solvent gap. Heights are Å along the normal, unwrapped from
  the lower band's first marker.
* A run's comparable anchors are the configured selection. It must be a
  subset of the bound markers, so each anchor is one physical lipid.
* An unresolved frame (invalid coordinates, no cell, normal shear,
  unresolved bands or an ambiguous minimum image) is a missing observation.
  A resolved frame with no eligible support in a group is an invalid
  denominator, never a measured zero. A target whose own reconstruction
  fails, or which lies half a period from the surface, is a missing
  observation of that target alone.
* Carbon and hydrogen sites are established by topology elements. Where an
  atom has no element, the explicit fallback is its name (``C…`` carbon,
  ``H…`` or ``<digit>H…`` hydrogen) together with the topology bonds every
  C–H already requires; every C–H hydrogen has exactly one bond.
"""

from dataclasses import dataclass
import json

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from ..contracts.outputs import EvidenceBatch, ObservationState
from ..core.membrane import leaflet_apl
from ..core.molecules import residue_keys
from ..core.periodic import PeriodicCell, SelectionImage

LEAFLETS = ("lower", "upper")
# Largest sine between the normal cell vector and the face normal (in-plane shear only).
NORMAL_SHEAR_TOLERANCE = 1e-6
# A local fit needs lateral neighbor scatter whose smallest eigenvalue is at
# least this fraction of its largest: collinear neighbors leave tilt undefined.
FIT_CONDITION = 1e-6
# Per-frame scratch bytes, counted before construction succeeds: per bound
# marker for one axis's face and leaflets, per candidate pair of a local-normal
# block (search result and exact re-measurement), per C–H bond, carbon site and molecule of an order run, and per
# reconstructed target atom (and gathered fragment atom) of a surface-distance
# run. Arrays a run keeps for the whole stream are charged at their size.
MARKER_BYTES, PAIR_BYTES = 128, 192
BOND_BYTES, SITE_BYTES, MOLECULE_BYTES = 192, 48, 64
TARGET_BYTES, FRAGMENT_BYTES = 256, 24
# Retained frames are rows of float64 ``[frame, role + 1, group]`` blocks of
# this many frames (the last role row holds the states), so a frame carries no
# per-frame object. A flush builds its role payloads under a fixed overhead.
FRAME_BLOCK, FLUSH_OVERHEAD = 64, 8192
# Topology bonds are scanned this many rows at a time while an order run binds
# its C–H vectors, so construction scratch does not grow with the topology.
BOND_BLOCK = 1 << 15
# Observer setup uses the frame-scratch share before any frame is retained.
_SETUP_OVERHEAD = 4096
_BOND_SCAN_BYTES = 48
# COO/CSR construction, undirected components and the later fragment gather.
_GRAPH_BYTES = 56
# Shared SelectionImage construction also creates Python BFS/ring lists and maps.
_IMAGE_ATOM_BYTES, _IMAGE_BOND_BYTES = 640, 512
# A target this fraction of the normal spacing from half a period away from
# the surface has two equally near images: its sign is ambiguous. Float32
# coordinates resolve about 1e-7 of their magnitude; this keeps a wide margin.
HALF_PERIOD_TOLERANCE = 1e-6


def projected_area(box, axis):
    """Area in Å² of the periodic face spanned by the two lateral vectors."""
    first, second = np.delete(box, axis, axis=0)
    return float(np.linalg.norm(np.cross(first, second)))


def _periodic_bands(fractions):
    """Two separated periodic bands, cutting first at the solvent gap.

    Returns the upper-band mask, each marker's fraction unwrapped from the
    lower band's first marker, and that marker's wrapped fraction; or ``None``.
    """
    wrapped = fractions % 1
    order = np.argsort(wrapped)
    z = wrapped[order]
    gaps = np.diff(z, append=z[0] + 1)
    rank = np.argsort(gaps)
    solvent, between = rank[-1], rank[-2]
    if np.isclose(gaps[solvent], gaps[between]) or np.isclose(gaps[between], gaps[rank[-3]]):
        return None
    # Increasing normal from the solvent gap is lower -> upper. Each
    # cluster must contain two markers and the band centers must be less than half a cell apart.
    lower_count = (between - solvent) % len(z)
    if not 2 <= lower_count <= len(z) - 2:
        return None
    ordered = np.roll(order, -(solvent + 1))
    unwrapped = (wrapped[ordered] - wrapped[ordered[0]]) % 1
    if unwrapped[lower_count:].mean() - unwrapped[:lower_count].mean() >= .5:
        return None
    upper = np.zeros(len(z), dtype=bool)
    upper[ordered[lower_count:]] = True
    by_marker = np.empty(len(z))
    by_marker[ordered] = unwrapped
    return upper, by_marker, wrapped[ordered[0]]


def _periodic_upper(fractions):
    """Resolve two separated periodic bands, cutting first at the solvent gap."""
    bands = _periodic_bands(fractions)
    return None if bands is None else bands[0]


class WholeLeafletAPL:
    """Save projected cell area and eligible bonded lipid counts each frame.

    The bound marker population resolves both leaflets. Eligible markers are
    the configured headgroup subset of that population. Membership is
    evaluated each frame along the fractional coordinate normal to the face.
    """

    coordinate_role = "source"

    def __init__(self, request, binding, bound, anchors):
        self.keys = (request.key,)
        self.binding = binding
        self.axis = ("x", "y", "z").index(json.loads(dict(request.criterion_values)["axis"]))
        self.anchors = anchors
        selected = bound.selections[0].atom_indices
        if not binding.bonded_population_bound or np.setdiff1d(selected, anchors).size:
            raise ValueError("APL headgroups must be bound one-per-lipid anchors")
        self.eligible = np.isin(anchors, selected)
        self.rows = []

    # One retained row (a small tuple) and its share of the flushed arrays.
    frame_bytes = 256

    def update(self, frame):
        """Collect one row on the shared periodic source frame."""
        cell = frame.box
        row = None
        if frame.valid and cell is not None and self.anchors.size >= 4 and np.isfinite(cell).all():
            if np.linalg.det(cell) > 0:
                normal = np.linalg.inv(cell)[:, self.axis]
                upper = _periodic_upper(frame.positions[self.anchors] @ normal)
                if upper is not None:
                    count = int(np.count_nonzero(upper & self.eligible))
                    row = (projected_area(cell, self.axis), int(self.eligible.sum()) - count, count)
        self.rows.append(row)

    def flush(self, grid):
        """Transfer raw role evidence and reset this chunk's accumulator."""
        area = np.zeros((len(self.rows), 2))
        counts = np.zeros_like(area, dtype=np.int64)
        state = np.full(area.shape, ObservationState.MISSING_OBSERVATION, dtype=np.uint8)
        for index, row in enumerate(self.rows):
            if row is not None:
                area[index] = row[0]
                counts[index] = row[1:]
                _, state[index] = leaflet_apl(row[0], counts[index])
        self.rows.clear()
        groups = (("lower",), ("upper",))
        eligible = state == ObservationState.OBSERVED
        return (EvidenceBatch(self.binding, grid, "projected_area", "Å²", groups, area, state, eligible),
                EvidenceBatch(self.binding, grid, "eligible_lipid_count", "lipids", groups, counts, state, eligible))


# ---------------------------------------------------------------------------
# #353 numerical kernels: plain arrays in, plain arrays out.


@dataclass(frozen=True, eq=False)
class PeriodicFace:
    """The periodic face normal to one cell axis in one frame.

    ``normal`` is the unit face normal along increasing fractional coordinate
    of the axis; ``lateral`` holds orthonormal in-face rows (the first along
    the first lateral cell vector); ``spacing`` is the Å distance between
    periodic images along the normal; ``fraction`` maps positions to that
    fractional coordinate.
    """

    cell: PeriodicCell
    normal: np.ndarray
    lateral: np.ndarray
    spacing: float
    fraction: np.ndarray


def periodic_face(box, axis):
    """The supported face of ``axis`` (0, 1, 2) in a ``[3, 3]`` Å cell, or ``None``.

    ``None`` marks a missing, nonfinite or left-handed cell and a cell whose
    normal vector is sheared out of the face normal.
    """
    if box is None:
        return None
    try:
        cell = PeriodicCell(box)
    except (ValueError, np.linalg.LinAlgError):
        return None
    first, second = np.delete(cell.box, axis, axis=0)
    cross = np.cross(first, second)
    area = float(np.linalg.norm(cross))
    vector = cell.box[axis]
    normal = cross / area if cross @ vector > 0 else -cross / area
    if np.linalg.norm(np.cross(vector, normal)) > NORMAL_SHEAR_TOLERANCE * np.linalg.norm(vector):
        return None
    along = first / np.linalg.norm(first)
    # The spacing is the axis vector's component along the unit normal: exactly an aligned cell's length.
    return PeriodicFace(cell, normal, np.stack([along, np.cross(normal, along)]),
                        float(vector @ normal), cell.inverse[:, axis])


@dataclass(frozen=True, eq=False)
class Leaflets:
    """Per-marker leaflet membership and unwrapped heights on one face.

    ``height`` is Å along ``face.normal`` from the lower band's first marker,
    whose absolute height modulo ``face.spacing`` is ``origin``.
    """

    face: PeriodicFace
    upper: np.ndarray
    height: np.ndarray
    origin: float


def resolve_leaflets(face, markers):
    """The two periodic marker bands of ``markers`` (``[marker, 3]`` Å), or ``None``.

    This is the whole-leaflet APL rule: at least two markers in each band, a
    distinct solvent gap and band centers less than half a cell apart.
    """
    if face is None or len(markers) < 4:
        return None
    bands = _periodic_bands(markers @ face.fraction)
    if bands is None:
        return None
    upper, unwrapped, start = bands
    return Leaflets(face, upper, unwrapped * face.spacing, float(start) * face.spacing)


def cohort_marker_indices(markers):
    """Validate exact marker integers before NumPy can promote mixed booleans and integers."""
    message = "A leaflet cohort lists integer bound-marker indices"
    if not isinstance(markers, np.ndarray):
        markers = np.asarray(markers, dtype=object)
        if any(isinstance(i, (bool, np.bool_)) or not isinstance(i, (int, np.integer))
               or not 0 <= int(i) <= np.iinfo(np.int64).max for i in markers.flat):
            raise ValueError(message)
        return markers.astype(np.int64)
    if (markers.dtype.kind not in "iu" or np.any(markers < 0)
            or np.any(markers > np.iinfo(np.int64).max)):
        raise ValueError(message)
    return markers.astype(np.int64, copy=False)


def fixed_leaflet_cohort(positions, box, markers, axis):
    """Fixed leaflet membership of bound markers from one chosen frame.

    Returns ``{"axis": "x"|"y"|"z", "lower": atoms, "upper": atoms}`` for
    ``plan_replica``'s ``leaflet_cohort``: membership is bound to the axis it
    was resolved along. A frame without a supported face or resolved bands
    is refused rather than guessed.
    """
    markers = cohort_marker_indices(markers)
    xyz = np.asarray(positions)
    if (markers.ndim != 1 or np.any(markers >= len(xyz)) or np.unique(markers).size != markers.size):
        raise ValueError("A leaflet cohort requires unique, in-range marker indices")
    if isinstance(axis, (bool, np.bool_)) or not isinstance(axis, (int, np.integer)) or axis not in (0, 1, 2):
        raise ValueError("A leaflet cohort axis must be 0, 1 or 2")
    leaflets = resolve_leaflets(periodic_face(box, axis), xyz[markers].astype(float))
    if leaflets is None:
        raise ValueError("The cohort frame does not resolve two periodic leaflets")
    return {"axis": "xyz"[axis], "lower": markers[~leaflets.upper], "upper": markers[leaflets.upper]}


def leaflet_thickness(height, upper, eligible):
    """Upper minus lower mean eligible-anchor height (Å) and the (lower, upper) eligible counts.

    The separation is ``None`` when either leaflet has no eligible anchor.
    """
    counts = (int(np.count_nonzero(eligible & ~upper)), int(np.count_nonzero(eligible & upper)))
    if not all(counts):
        return None, counts
    return float(height[eligible & upper].mean() - height[eligible & ~upper].mean()), counts


def local_normal_deviation(cell, points, frame, radius, min_neighbors, block):
    """Degrees between each point's local fitted plane normal and ``frame[2]``, and its neighbor counts.

    ``points`` are one leaflet's comparable anchors (``[point, 3]`` Å) and
    ``frame`` holds orthonormal rows: two in-face axes, then the configured
    normal. A point's neighbors are the other points within ``radius`` Å as
    their exact minimum image (callers keep ``radius`` below half the
    narrowest cell width). The least-squares plane ``h = a·u + b·v + c``
    through the neighbors' offsets has normal ``(−a, −b, 1)`` (oriented along
    the configured normal), so the deviation is ``atan(√(a² + b²))``. It is
    NaN with fewer than ``min_neighbors`` neighbors or a lateral scatter whose
    smallest eigenvalue is below ``FIT_CONDITION`` of its largest.

    Candidate neighbors come from a periodic cell-list search (``FastNS``,
    float32, widened by the contact guard band) of ``block`` query points at
    a time, so a block holds at most ``block × point`` pairs. Every candidate
    is re-measured in float64 and filtered exactly, and pairs are summed in
    (point, neighbor) order, as an all-pairs comparison would: the search
    only skips pairs that cannot be within ``radius``.
    """
    from MDAnalysis.lib.mdamath import triclinic_box, triclinic_vectors
    from MDAnalysis.lib.nsgrid import FastNS

    from .contacts.pairs import guard_band

    n = len(points)
    sums = np.zeros((9, n))
    reach = radius + guard_band(radius, float(np.abs(cell.box).sum(axis=0).max()))
    grid = None
    if reach < cell.width / 2 * (1 - 1e-5):
        # FastNS takes the cell in the standard orientation: rotate the wrapped points with it.
        dimensions = triclinic_box(*cell.box)
        rotation = cell.inverse @ triclinic_vectors(dimensions)
        wrapped = (cell.wrap(points) @ rotation).astype(np.float32)
        grid = FastNS(reach, wrapped, dimensions.astype(np.float32), pbc=True)
    for start in range(0, n, block):
        stop = min(n, start + block)
        if grid is None:  # A radius at half the cell width: every pair is a candidate.
            rows, cols = np.repeat(np.arange(start, stop), n), np.tile(np.arange(n), stop - start)
        else:
            pairs = grid.search(wrapped[start:stop]).get_pairs().astype(np.int64)
            order = np.lexsort((pairs[:, 1], pairs[:, 0]))
            rows, cols = pairs[order, 0] + start, pairs[order, 1]
            del pairs, order
        delta = points[cols] - points[rows]
        delta -= np.rint(delta @ cell.inverse) @ cell.box
        near = (np.einsum("ij,ij->i", delta, delta) <= radius * radius) & (rows != cols)
        u, v, h = (delta[near] @ frame.T).T
        owner = rows[near]
        for index, weights in enumerate((None, u, v, h, u * u, v * v, u * v, u * h, v * h)):
            sums[index] += np.bincount(owner, weights=weights, minlength=n)
        del delta, near, rows, cols
    count, su, sv, sh, suu, svv, suv, suh, svh = sums
    safe = np.maximum(count, 1)
    uu, vv, uv = suu - su * su / safe, svv - sv * sv / safe, suv - su * sv / safe
    uh, vh = suh - su * sh / safe, svh - sv * sh / safe
    det = uu * vv - uv * uv
    largest = (uu + vv) / 2 + np.sqrt(((uu - vv) / 2) ** 2 + uv * uv)
    valid = (count >= min_neighbors) & (largest > 0)
    valid[valid] &= det[valid] / largest[valid] >= FIT_CONDITION * largest[valid]
    angle = np.full(n, np.nan)
    a = (vv[valid] * uh[valid] - uv[valid] * vh[valid]) / det[valid]
    b = (uu[valid] * vh[valid] - uv[valid] * uh[valid]) / det[valid]
    angle[valid] = np.degrees(np.arctan(np.hypot(a, b)))
    return angle, count.astype(np.int64)


def grouped_ch_order(vectors, unit_normal, site_ids, site_molecules, molecule_groups, n_groups):
    """Equal-site, then equal-molecule signed −S_CH sums of each group, with their support.

    ``vectors`` are ``[bond, 3]`` C→H Å vectors, ``site_ids`` each bond's
    carbon site, ``site_molecules`` each site's molecule and
    ``molecule_groups`` each molecule's group (−1 excludes it). A bond gives
    −S_CH = −(3 cos²θ − 1)/2 relative to ``unit_normal``. A site averages its
    bonds, and a molecule averages its sites, so every molecule weighs
    equally whatever its numbers of sites and bonds. A zero-length bond is
    undefined; a site or molecule without a defined bond does not contribute.

    Returns, per group, the sum of molecule means, the contributing molecule
    count and the contributing site count; their quotient is the group mean.
    """
    norms = np.linalg.norm(vectors, axis=1)
    defined = norms > 0
    cosine = (vectors[defined] @ unit_normal) / norms[defined]
    n_sites, n_molecules = len(site_molecules), len(molecule_groups)
    site_sum = np.bincount(site_ids[defined], weights=-(3 * cosine * cosine - 1) / 2, minlength=n_sites)
    site_bonds = np.bincount(site_ids[defined], minlength=n_sites)
    sites = site_bonds > 0
    molecule_sites = np.bincount(site_molecules[sites], minlength=n_molecules)
    molecule_sum = np.bincount(site_molecules[sites], weights=site_sum[sites] / site_bonds[sites],
                               minlength=n_molecules)
    used = (molecule_sites > 0) & (molecule_groups >= 0)
    groups = molecule_groups[used]
    return (np.bincount(groups, weights=molecule_sum[used] / molecule_sites[used], minlength=n_groups),
            np.bincount(groups, minlength=n_groups).astype(np.int64),
            np.bincount(groups, weights=molecule_sites[used], minlength=n_groups).astype(np.int64))


def signed_normal_distance(heights, surface, spacing):
    """Signed Å offsets of ``heights`` from a ``surface`` height along the normal, as nearest periodic images.

    A height within ``HALF_PERIOD_TOLERANCE`` of the spacing from half a
    period away has two equally near images of opposite sign: it is NaN
    (unsupported), never an arbitrary sign. Periodically equivalent heights
    give equal distances.
    """
    offset = np.asarray(heights, dtype=float) - surface
    distance = offset - spacing * np.rint(offset / spacing)
    ambiguous = np.abs(np.abs(distance) - spacing / 2) <= HALF_PERIOD_TOLERANCE * spacing
    return np.where(ambiguous, np.nan, distance)


# ---------------------------------------------------------------------------
# #353 producer: one observer, one reducer per configured run.


class _Frame:
    """One borrowed source frame's lazily shared faces and leaflets, per axis."""

    def __init__(self, frame, markers):
        self.frame, self.markers = frame, markers
        self.faces, self.leaflets_by_axis = {}, {}

    def face(self, axis):
        if axis not in self.faces:
            frame = self.frame
            self.faces[axis] = periodic_face(frame.box, axis) if frame.valid else None
        return self.faces[axis]

    def leaflets(self, axis):
        if axis not in self.leaflets_by_axis:
            face = self.face(axis)
            self.leaflets_by_axis[axis] = (None if face is None
                                           else resolve_leaflets(face, self.frame.positions[self.markers]))
        return self.leaflets_by_axis[axis]


class _Run:
    """Common binding, criterion, allowance and retained rows of one configured run."""

    roles: tuple[tuple[str, str], ...] = ()

    def __init__(self, request, binding, table, allowance):
        self.key, self.binding = request.key, binding
        self.options = {name: json.loads(value) for name, value in request.criterion_values}
        self.axis = ("x", "y", "z").index(self.options["axis"])
        self.allowance = allowance
        self.markers = table.anchor_indices
        if not binding.bonded_population_bound or not self.markers.size:
            raise ValueError(f"{self.label}: membrane runs need bound one-per-lipid markers (species_anchors)")
        self.blocks, self.count = [], 0

    @property
    def label(self):
        return f"{self.key.estimator_id}/{self.key.run_id}"

    def charge_setup(self, allocation, needed):
        """Check a construction phase before allocating its scratch and kept state."""
        self.allowance.require_batch(f"{self.label}: {allocation} construction", needed + _SETUP_OVERHEAD,
                                     "Run with more memory or narrow the selection.")

    def eligible_markers(self, selected):
        """The comparable anchors as a mask over the bound markers."""
        self.charge_setup("anchor mask", 64 * max(len(self.markers), len(selected)))
        if np.setdiff1d(selected, self.markers).size:
            raise ValueError(f"{self.label}: anchors must be bound one-per-lipid markers")
        return np.isin(self.markers, selected)

    def preflight(self, scratch, axes, kept=0):
        """Charge one frame's scratch as a batch, hold the run's kept arrays, and size its retained rows.

        The shared face and partition and the run's per-frame ``scratch`` are
        one transient batch; the ``kept`` arrays and one unfilled row block
        are held for the whole stream. ``frame_bytes`` charges each retained
        frame for its compact row and the flush payload built from it while
        every row is still held.
        """
        self.allowance.require_batch(f"{self.label}: one frame's scratch",
                                     MARKER_BYTES * len(self.markers) * axes + scratch,
                                     "Run with more memory or narrow the selection.")
        roles, groups = len(self.roles), len(self.groups)
        cells = 8 * (roles + 1) * groups
        self.allowance.reserve(f"{self.label}: kept arrays and a row block",
                               kept + FLUSH_OVERHEAD + 2 * cells * (FRAME_BLOCK - 1),
                               "Run with more memory or narrow the selection.")
        # Per frame: its retained row, its copy in the joined rows, and its role payloads, states and
        # masks, all live together at flush.
        self.frame_bytes = 2 * cells + 16 * roles * groups + 2 * groups

    def retain(self, values, state):
        """Keep one frame as a ``[role + 1, group]`` block row; the last row holds the states."""
        slot = self.count % FRAME_BLOCK
        if not slot:
            self.blocks.append(np.empty((FRAME_BLOCK, len(self.roles) + 1, len(self.groups))))
        row = self.blocks[-1][slot]
        row[:-1] = values
        row[-1] = state
        self.count += 1

    def retained(self):
        """The retained frames as one ``[frame, role + 1, group]`` array, releasing the blocks."""
        shape = (0, len(self.roles) + 1, len(self.groups))
        rows = np.concatenate(self.blocks)[:self.count] if self.blocks else np.empty(shape)
        self.blocks, self.count = [], 0
        return rows

    def missing(self):
        """Every group missing: an unresolved frame."""
        n = len(self.groups)
        return np.zeros((len(self.roles), n)), np.full(n, ObservationState.MISSING_OBSERVATION, np.uint8)

    def flush(self, grid):
        """One time-first batch per role; unsupported cells keep their state and a zero payload."""
        rows = self.retained()
        state = rows[:, -1].astype(np.uint8)
        eligible = state == ObservationState.OBSERVED
        batches = []
        for index, (role, unit) in enumerate(self.roles):
            values = rows[:, index]
            if unit in {"anchors", "molecules", "sites"}:
                values = values.astype(np.int64)
            batches.append(EvidenceBatch(self.binding, grid, role, unit, self.groups,
                                         np.where(eligible, values, 0), state, eligible))
        return tuple(batches)


def _states(supported):
    return np.where(supported, ObservationState.OBSERVED, ObservationState.INVALID_DENOMINATOR).astype(np.uint8)


class _Thickness(_Run):
    """Global thickness: mean upper minus mean lower comparable-anchor height."""

    roles = (("separation", "Å"), ("lower_anchor_count", "anchors"), ("upper_anchor_count", "anchors"))

    def __init__(self, request, binding, bound, table, allowance, axes):
        super().__init__(request, binding, table, allowance)
        self.eligible = self.eligible_markers(bound.selections[0].atom_indices)
        self.groups = (("bilayer",),)
        self.preflight(32 * len(self.markers), axes, self.eligible.nbytes)

    def update(self, shared):
        leaflets = shared.leaflets(self.axis)
        if leaflets is None:
            return self.retain(*self.missing())
        separation, (lower, upper) = leaflet_thickness(leaflets.height, leaflets.upper, self.eligible)
        self.retain([[separation or 0.], [lower], [upper]], _states(np.array([separation is not None])))


class _BilayerNormal(_Run):
    """Mean local fitted-normal deviation (°) of each leaflet's comparable anchors."""

    roles = (("normal_deviation", "°"), ("fitted_anchor_count", "anchors"), ("leaflet_anchor_count", "anchors"))

    def __init__(self, request, binding, bound, table, allowance, axes):
        super().__init__(request, binding, table, allowance)
        self.eligible = self.eligible_markers(bound.selections[0].atom_indices)
        self.radius, self.min_neighbors = self.options["radius_A"], self.options["min_neighbors"]
        self.groups = tuple((leaflet,) for leaflet in LEAFLETS)
        n = int(self.eligible.sum())
        fixed = (24 + 9 * 8 + 16) * n
        # One marker's pairs is the indivisible unit; blocks are sized each frame from what is left.
        self.preflight(fixed + PAIR_BYTES * n, axes, self.eligible.nbytes)
        self.fixed = MARKER_BYTES * len(self.markers) * axes + fixed + self.eligible.nbytes
        self.pair_row = PAIR_BYTES * max(n, 1)

    def block(self):
        """Markers whose neighbour pairs one block forms: a bounded share of what is free, at least one."""
        return max(1, self.allowance.scratch(self.fixed) // self.pair_row)

    def update(self, shared):
        leaflets = shared.leaflets(self.axis)
        if leaflets is None or self.radius >= leaflets.face.cell.width / 2:
            return self.retain(*self.missing())
        face = leaflets.face
        frame = np.vstack([face.lateral, face.normal])
        positions = shared.frame.positions[self.markers]
        means, fitted, members = np.zeros(2), np.zeros(2, np.int64), np.zeros(2, np.int64)
        for side in (0, 1):
            chosen = self.eligible & (leaflets.upper == bool(side))
            members[side] = int(chosen.sum())
            if members[side]:
                angle, _ = local_normal_deviation(face.cell, positions[chosen].astype(float), frame, self.radius,
                                                  self.min_neighbors, self.block())
                valid = np.isfinite(angle)
                fitted[side] = int(valid.sum())
                means[side] = angle[valid].mean() if fitted[side] else 0.
        self.retain([means, fitted, members], _states(fitted > 0))


def _named_element(table, atoms, symbol):
    """Atoms of ``atoms`` whose topology element is ``symbol``, or, without an element, whose name says so.

    The name fallback (CHARMM/GROMACS naming: ``C…`` carbon, ``H…`` or
    ``<digit>H…`` hydrogen) applies only to atoms with no element; callers
    pair it with topology bonds, so an unbonded ion named ``CA`` never passes.
    """
    def matches(atom):
        element = table.atom_element[atom].strip().upper()
        if element:
            return element == symbol
        name = table.atom_name[atom].strip().upper()
        return name.startswith(symbol) or (symbol == "H" and name[:1].isdigit() and name[1:2] == "H")

    return np.fromiter((matches(atom) for atom in atoms), dtype=bool, count=len(atoms))


def _bonded_partners(bonds, atoms, run, kept):
    """Count matching bonds in bounded blocks, then allocate and fill exactly those rows."""
    if not len(atoms) or not len(bonds):
        return np.empty((0, 2), dtype=np.int64)

    def block_size(live):
        run.charge_setup("bond scan", live + _BOND_SCAN_BYTES)
        available = run.allowance.scratch(_SETUP_OVERHEAD + live)
        return max(1, min(BOND_BLOCK, available // _BOND_SCAN_BYTES))

    def matches(size):
        for start in range(0, len(bonds), size):
            block = bonds[start:start + size]
            for side in (0, 1):
                ends = block[:, side]
                hit = atoms[np.minimum(np.searchsorted(atoms, ends), len(atoms) - 1)] == ends
                yield block, side, hit

    count = sum(np.count_nonzero(hit) for _, _, hit in matches(block_size(kept)))
    size = block_size(kept + 16 * count)
    pairs = np.empty((count, 2), dtype=np.int64)
    offset = 0
    for block, side, hit in matches(size):
        selected = block[hit]
        stop = offset + len(selected)
        pairs[offset:stop, 0] = selected[:, side]
        pairs[offset:stop, 1] = selected[:, 1 - side]
        offset = stop
    return pairs


class _LipidOrder(_Run):
    """Signed −S_CH per lipid type and leaflet: equal sites per molecule, then equal molecules."""

    roles = (("molecule_order_sum", "dimensionless"), ("ordered_molecule_count", "molecules"),
             ("ordered_site_count", "sites"))

    def __init__(self, request, binding, bound, table, allowance, axes, cohort):
        super().__init__(request, binding, table, allowance)
        carbons = bound.selections[0].atom_indices
        label = self.label
        # Selection identities are borrowed. Reserve the per-site maps, per-marker
        # dictionary and group labels, including the temporary species strings.
        species_width = max(table.molecule_type.dtype.itemsize,
                            4 * max(map(len, table.absent_species), default=0))
        site_width = table.atom_name.dtype.itemsize
        text_bytes = 16 * max(species_width, site_width, table.atom_element.dtype.itemsize)
        group_bound = len(self.markers) + len(table.absent_species)
        setup = (224 + 4 * species_width + 2 * site_width) * len(carbons) + (256 + 8 * species_width) * group_bound + text_bytes
        self.charge_setup("order site mapping", setup)
        molecule = table.molecule_id[carbons]
        if np.any(molecule < 0):
            raise ValueError(f"{label}: order carbons must belong to bound bonded lipids")
        if not _named_element(table, carbons, "C").all():
            raise ValueError(f"{label}: order sites must be carbon atoms (element C, or a C… name without one)")
        if not len(table.bonds):
            raise ValueError(f"{label}: lipid order requires topology bonds for its C–H vectors")
        # Only bonds touching the selected carbons and then their hydrogens are ever held.
        pairs = _bonded_partners(table.bonds, carbons, self, setup)
        self.charge_setup("order bonded partners", setup + 96 * len(pairs))
        pairs = pairs[_named_element(table, pairs[:, 1], "H")]
        hydrogens = np.unique(pairs[:, 1])
        degree = np.zeros(len(hydrogens), dtype=np.int64)
        if len(hydrogens):
            hydrogen_bonds = _bonded_partners(table.bonds, hydrogens, self, setup + 96 * len(pairs))
            self.charge_setup("order hydrogen degrees", setup + 96 * len(pairs) + 32 * len(hydrogen_bonds))
            np.add.at(degree, np.searchsorted(hydrogens, hydrogen_bonds[:, 0]), 1)
            del hydrogen_bonds
        if np.any(degree != 1):
            raise ValueError(f"{label}: every C–H hydrogen must have exactly one topology bond")
        site_ids = np.searchsorted(carbons, pairs[:, 0])
        order = np.lexsort((pairs[:, 1], site_ids))
        bare = np.setdiff1d(np.arange(len(carbons)), site_ids)
        if bare.size:
            names = sorted({f"{table.molecule_type[carbons[i]]}:{table.atom_name[carbons[i]]}" for i in bare})
            raise ValueError(f"{label}: order carbons without a bonded hydrogen: {', '.join(names[:8])}")
        self.carbon, self.hydrogen, self.site_ids = pairs[order, 0], pairs[order, 1], site_ids[order]
        molecules, self.site_molecules = np.unique(molecule, return_inverse=True)
        by_molecule = {int(m): row for row, m in enumerate(table.molecule_id[self.markers])}
        self.molecule_marker = np.array([by_molecule[int(m)] for m in molecules], dtype=np.int64)
        types = table.molecule_type[self.markers[self.molecule_marker]].astype(str)
        names = sorted(set(types.tolist()) | set(table.absent_species))
        self.molecule_type = np.searchsorted(names, types)
        self.present = np.isin(np.repeat(names, 2), types)
        self.groups = tuple((name, leaflet) for name in names for leaflet in LEAFLETS)
        self.fixed = None
        if self.options["leaflets"] == "fixed":
            if cohort is None:
                raise ValueError(f"{label}: fixed order leaflets need the replica's leaflet_cohort")
            axis, upper = cohort
            if axis != self.options["axis"]:
                raise ValueError(f"{label}: the fixed leaflet cohort was resolved along {axis}; "
                                 f"this run measures along {self.options['axis']}")
            self.fixed = upper[self.molecule_marker]
        kept = sum(array.nbytes for array in (self.carbon, self.hydrogen, self.site_ids, self.site_molecules,
                                              self.molecule_marker, self.molecule_type, self.present))
        n_bonds, n_molecules = len(self.carbon), len(molecules)
        kept += 256 * len(self.groups) + sum(4 * len(name) for name in names)
        self.preflight(BOND_BYTES * n_bonds + SITE_BYTES * len(carbons) + MOLECULE_BYTES * n_molecules, axes,
                       kept + (0 if self.fixed is None else self.fixed.nbytes))

    def unresolved(self, shared):
        """Missing geometry; a declared absent species stays absent on a valid frame."""
        values, state = self.missing()
        if shared.frame.valid:
            state[~self.present] = ObservationState.ABSENT_POPULATION
        return values, state

    def update(self, shared):
        face = shared.face(self.axis)
        upper = self.fixed
        if upper is None and face is not None:
            leaflets = shared.leaflets(self.axis)
            upper = None if leaflets is None else leaflets.upper[self.molecule_marker]
        if face is None or upper is None:
            return self.retain(*self.unresolved(shared))
        positions = shared.frame.positions
        vectors = positions[self.hydrogen].astype(float) - positions[self.carbon]
        vectors -= np.rint(vectors @ face.cell.inverse) @ face.cell.box
        if np.any(np.einsum("ij,ij->i", vectors, vectors) >= (face.cell.width / 2) ** 2):
            return self.retain(*self.unresolved(shared))
        total, molecules, sites = grouped_ch_order(vectors, face.normal, self.site_ids, self.site_molecules,
                                                   2 * self.molecule_type + upper, len(self.groups))
        state = np.where(~self.present, ObservationState.ABSENT_POPULATION, _states(molecules > 0)).astype(np.uint8)
        self.retain([total, molecules, sites], state)


class _SurfaceDistance(_Run):
    """Signed distance of target residues or a target selection to a leaflet surface along the normal."""

    roles = (("signed_surface_distance", "Å"), ("surface_anchor_count", "anchors"))

    def __init__(self, request, binding, bound, table, allowance, axes):
        super().__init__(request, binding, table, allowance)
        anchors, target = (selection.atom_indices for selection in bound.selections)
        self.eligible = self.eligible_markers(anchors)
        # Caller-owned topology arrays are inputs. The new sparse graph, labels,
        # target members and fragment arrays are charged at their worst case here.
        target_bytes = (768 + 2 * table.residue_key.dtype.itemsize) * len(target)
        setup = self.eligible.nbytes + target_bytes
        bonds = table.bonds
        self.charge_setup("surface-distance topology graph",
                          setup + _GRAPH_BYTES * (len(table.atom_index) + len(bonds)))
        self.surface, self.sign = self.options["surface"], self.options["sign"]
        if request.grouping == ("residue", "surface"):
            residues = table.residue_index[target]
            unique = np.unique(residues)
            keys = residue_keys(table, unique, atoms=target)
            self.groups = tuple((keys[int(r)], self.surface) for r in unique)
            members = [target[residues == r] for r in unique]
        else:
            self.groups = ((self.surface,),)
            members = [target]
        # Each group is made whole on its own by the shared reconstruction policy, in the local index
        # space of the bonded fragments holding the target: one labeling of the topology at
        # construction, then every image and every frame's gather stay within those fragments.
        graph = coo_matrix((np.ones(len(bonds), dtype=np.int8), (bonds[:, 0], bonds[:, 1])),
                           shape=(table.atom_index.size,) * 2).tocsr()
        _, label = connected_components(graph, directed=False)
        del graph
        self.fragment_atoms = np.flatnonzero(np.isin(label, label[target]))
        local = bonds[np.isin(label[bonds[:, 0]], label[target])]
        del label
        local = np.searchsorted(self.fragment_atoms, local)
        size = len(self.fragment_atoms)
        self.images = []
        image_bytes = 0
        graph_bytes = _IMAGE_ATOM_BYTES * size + _IMAGE_BOND_BYTES * len(local)
        for atoms in members:
            self.charge_setup("surface-distance fragment image",
                              setup + self.fragment_atoms.nbytes + local.nbytes + graph_bytes + image_bytes)
            image = SelectionImage(local, np.searchsorted(self.fragment_atoms, atoms), size)
            self.images.append(image)
            image_bytes += (512 + 128 * len(image.levels)
                            + sum(value.nbytes for value in vars(image).values() if isinstance(value, np.ndarray)))
        kept = self.eligible.nbytes + self.fragment_atoms.nbytes + image_bytes + sum(
            128 + sum(4 * len(label) for label in group) for group in self.groups
        )
        nodes = sum(len(image.nodes) + len(image.closures) for image in self.images)
        self.preflight(TARGET_BYTES * (nodes + len(target)) + FRAGMENT_BYTES * size + 64 * len(self.groups),
                       axes, kept)

    def update(self, shared):
        leaflets = shared.leaflets(self.axis)
        if leaflets is None:
            return self.retain(*self.missing())
        face, n = leaflets.face, len(self.groups)
        sides = {"lower": (False,), "upper": (True,), "midplane": (False, True)}[self.surface]
        chosen = [self.eligible & (leaflets.upper == side) for side in sides]
        count = int(sum(mask.sum() for mask in chosen))
        if not all(mask.any() for mask in chosen):
            # The shared surface has no comparable anchor: every target lacks its reference.
            return self.retain([np.zeros(n), np.full(n, count)], _states(np.zeros(n, bool)))
        surface = leaflets.origin + np.mean([leaflets.height[mask].mean() for mask in chosen])
        whole = shared.frame.positions[self.fragment_atoms]
        heights = np.full(n, np.nan)
        for index, image in enumerate(self.images):
            sites = image.place(face.cell, whole)
            if sites is not None:  # a failed reconstruction leaves only this target unsupported
                heights[index] = sites.mean(axis=0) @ face.normal
        distance = signed_normal_distance(heights, surface, face.spacing)
        if self.sign == "outward" and self.surface == "lower":
            distance = -distance
        supported = np.isfinite(distance)
        state = np.where(supported, ObservationState.OBSERVED, ObservationState.MISSING_OBSERVATION)
        self.retain([np.where(supported, distance, 0.), np.full(n, count)], state.astype(np.uint8))


MEMBRANE_ESTIMATORS = {"thickness": _Thickness, "bilayer_normal": _BilayerNormal,
                       "lipid_order": _LipidOrder, "signed_surface_distance": _SurfaceDistance}


class MembraneGeometry:
    """Every configured #353 membrane run on one shared source frame.

    ``entries`` are ``(request, binding, bound)`` triples. ``cohort`` is the
    replica's fixed leaflet membership, ``(axis, upper)`` with ``upper`` an
    upper-leaflet mask over the bound markers, required only by
    fixed-leaflet order runs on that axis. Each frame resolves one face and
    one leaflet partition per configured axis and hands them to every run;
    runs keep no coordinates and no state across a flush.
    """

    coordinate_role = "source"

    def __init__(self, entries, table, allowance, cohort=None):
        axes = len({json.loads(dict(request.criterion_values)["axis"]) for request, _, _ in entries})
        self.runs = []
        for request, binding, bound in entries:
            run = MEMBRANE_ESTIMATORS[request.key.estimator_id]
            extra = (cohort,) if run is _LipidOrder else ()
            self.runs.append(run(request, binding, bound, table, allowance, axes, *extra))
        self.keys = tuple(run.key for run in self.runs)
        self.frame_bytes = sum(run.frame_bytes for run in self.runs)
        self.markers = table.anchor_indices

    def update(self, frame):
        """Reduce one borrowed frame for every run without retaining coordinates."""
        shared = _Frame(frame, self.markers)
        for run in self.runs:
            run.update(shared)

    def flush(self, grid):
        return tuple(batch for run in self.runs for batch in run.flush(grid))
