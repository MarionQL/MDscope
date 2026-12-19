"""Fixed-cohort lateral displacement reconstructed over every native frame of the source trajectory."""

import json

import numpy as np

from ..contracts.measurements import diffusion_fit_window
from ..contracts.outputs import (
    DISPLACEMENT_COMPONENTS, EvidenceBatch, ObservationState, displacement_axes, displacement_groups,
)
from ..contracts.statistics import DiffusionFit
from ..core.periodic import PeriodicCell

SOURCE_ROLE = "displacement_source"
# The lateral frame displacement is measured in: the laboratory (the stored coordinates), or the membrane's,
# after removing the equal-weight mean displacement of every bound lipid marker over each interval.
REFERENCE_FRAMES = ("laboratory", "membrane")
# Per tracked anchor kept for the stream: the previous native coordinates, the running lateral sum, one
# frame's gathered float64 copy, its primary-cell wrap and its minimum-image step temporaries.
CONTINUITY_BYTES = 256
# Relative margin below half the narrowest cell width within which a native step counts as ambiguous.
UNIQUE_MARGIN = 1e-9


def bind_cohorts(request, table, atoms, upper):
    """Intersect one-per-lipid anchors with the caller's immutable initial leaflet assignment."""
    markers = table.anchor_indices
    if not len(markers) or np.setdiff1d(atoms, markers, assume_unique=True).size:
        raise ValueError("Displacement anchors must be the bound one-per-lipid markers")
    if request.grouping == ("leaflet",):
        names = ((),)
    else:
        species = set(table.molecule_type[atoms].tolist()) | set(table.absent_species)
        if not species:
            species = set(table.molecule_type[markers].tolist())
        names = tuple((name,) for name in sorted(species))
    side = upper[np.searchsorted(markers, atoms)]
    types = table.molecule_type[atoms]
    return tuple(((*prefix, name), tuple(atoms[(types == prefix[0] if prefix else True) & (side == is_upper)].tolist()))
                 for prefix in names for name, is_upper in (("lower", False), ("upper", True)))


class DisplacementSource:
    """Reconstruct lateral displacement continuously over every native frame; record it at sampled frames.

    The stream hands this observer every stored trajectory frame between
    (and including) its sampled frames, in order: ``advance`` for a native
    frame that is not sampled, ``update`` for a sampled one. Each frame's
    tracked anchors are first wrapped into that frame's own primary cell
    (``PeriodicCell.wrap``); each step between consecutive native frames is
    the minimum image, in the destination frame's periodic cell
    (``core.periodic.PeriodicCell``, any supported skew), of the change in
    those wrapped coordinates: the displacement-preserving ("toroidal",
    TOR) convention, which assumes wrapped input. Wrapping first makes every
    step independent of the lattice image each frame stored, also when the
    cell changes between frames. The lateral components are summed. At a sampled frame the sum since the previous
    sampled frame is recorded as that row's increment, with ``linked`` = 1
    when every native step of the interval was reconstructed and 0 when the
    row starts a new continuity block (the first sample, or after a native
    frame without finite coordinates or a usable cell, or a step whose
    minimum image reaches half the narrowest cell width, where the image is
    not unique). Saved statistics sum increments within blocks.

    In the ``membrane`` reference frame the equal-weight mean increment of
    every bound one-per-lipid marker of the configured populations (the
    membrane, never protein) is subtracted from each anchor's increment over
    the same interval; ``laboratory`` subtracts nothing.

    The running sum is the only state kept between frames. It is reset at
    every sampled frame, and the stream seeds each chunk after the first from
    its previous sampled frame (``seed``), so committed evidence never depends
    on chunking, flushing or resumption.
    """

    coordinate_role = "native_source"

    def __init__(self, request, binding, allowance, max_part_bytes, membrane=None):
        self.keys = (request.key,)
        self.binding = binding
        criteria = dict(request.criterion_values)
        axis = "xyz".index(json.loads(criteria["axis"]))
        self.lateral = [i for i in range(3) if i != axis]
        cohorts = displacement_groups(binding)
        self.members = {group: np.asarray(atoms, dtype=np.int64) for group, atoms in cohorts.items()}
        self.axes = {group: displacement_axes(atoms) for group, atoms in cohorts.items()}
        frame = json.loads(criteria.get("reference_frame", '"laboratory"'))
        if frame not in REFERENCE_FRAMES:
            raise ValueError(f"{request.key.run_id}: unknown displacement reference frame {frame!r}")
        reference = np.empty(0, dtype=np.int64)
        if frame == "membrane":
            reference = np.asarray(membrane if membrane is not None else (), dtype=np.int64)
            if not len(reference):
                raise ValueError(f"{request.key.run_id}: the membrane reference frame needs the bound lipid markers")
        self.tracked = np.union1d(np.concatenate([*self.members.values(), np.empty(0, dtype=np.int64)]), reference)
        self.rows_of = {group: np.searchsorted(self.tracked, atoms) for group, atoms in self.members.items()}
        self.reference = np.searchsorted(self.tracked, reference) if len(reference) else None
        allowance.reserve(f"{request.key.run_id}: displacement cohorts and continuity state",
                          4096 + 256 * (len(cohorts) + sum(map(len, self.members.values())))
                          + CONTINUITY_BYTES * len(self.tracked),
                          "Run with more memory or narrow the anchors.")
        # Retained increments per frame, with their flush copies.
        self.frame_bytes = 256 + 48 * sum(max(1, len(atoms)) * len(DISPLACEMENT_COMPONENTS)
                                          for atoms in self.members.values())
        # The evidence format's limit on frames per stored stripe, independent of memory.
        self.stripe_frames = max_part_bytes // max(max(1, len(atoms)) * 40 for atoms in self.members.values())
        if self.stripe_frames < 1:
            raise ValueError(f"{request.key.run_id}: one frame of displacement source rows exceeds the "
                             f"{max_part_bytes}-byte evidence stripe. Narrow the anchors")
        self.previous = None
        self.total = np.zeros((len(self.tracked), 2))
        self.linked = False
        self.rows = []

    def _step(self, frame):
        """Add one native step to the running sum, or break continuity."""
        if frame.coordinate_role != self.coordinate_role:
            raise ValueError("Displacement requires native source coordinates")
        cell = None
        if frame.valid and frame.box is not None:
            try:
                cell = PeriodicCell(frame.box)
            except (ValueError, np.linalg.LinAlgError):
                cell = None
        if cell is None:
            self.previous, self.linked = None, False
            return
        # Each frame's own primary-cell image (fractional coordinates in [0, 1)): what the barostat rescales
        # about the cell origin, and the same coordinates whichever lattice image the frame stored.
        current = cell.wrap(frame.positions[self.tracked])
        if self.previous is not None and self.linked:
            step = cell.minimum_image(current - self.previous)
            # Unique only below half the narrowest width; the margin absorbs the width's own roundoff.
            if np.any(np.einsum("ij,ij->i", step, step) >= (cell.width / 2) ** 2 * (1 - UNIQUE_MARGIN)):
                self.linked = False
            else:
                self.total += step[:, self.lateral]
        self.previous = current

    def _reset(self):
        self.total[:] = 0.
        self.linked = self.previous is not None

    def seed(self, frame):
        """Start a chunk at the previous sampled frame, which was recorded by the chunk before."""
        self.previous, self.linked = None, False
        self._step(frame)
        self._reset()

    def advance(self, frame):
        """Follow a native frame that is not sampled."""
        self._step(frame)

    def update(self, frame):
        self._step(frame)
        observed = frame.valid and self.previous is not None
        increments = self.total
        if observed and self.reference is not None:
            increments = increments - increments[self.reference].mean(axis=0)
        data = []
        for group, atoms in self.members.items():
            rows = np.zeros((max(1, len(atoms)), len(DISPLACEMENT_COMPONENTS)))
            state = ObservationState.MISSING_OBSERVATION
            if frame.valid and not len(atoms):
                state = ObservationState.ABSENT_POPULATION
            elif observed:
                if self.linked:
                    rows[:, :2] = increments[self.rows_of[group]]
                    rows[:, 2] = 1.
                state = ObservationState.OBSERVED
            data.append((rows, state))
        self.rows.append(data)
        self._reset()

    def flush(self, grid):
        batches = []
        for group, entries in zip(self.members, zip(*self.rows, strict=True), strict=True):
            rows, states = zip(*entries, strict=True)
            values = np.stack(rows)[:, None]
            state = np.broadcast_to(np.asarray(states, dtype=np.uint8)[:, None, None, None], values.shape)
            batches.append(EvidenceBatch(self.binding, grid, SOURCE_ROLE, "Å", (group,), values, state,
                                         state == ObservationState.OBSERVED, intrinsic_axes=self.axes[group]))
        self.rows.clear()
        return tuple(batches)


def continuous_positions(increments, *, budget_bytes):
    """Lateral positions of one continuity block from its recorded native-frame increments.

    ``increments`` has shape [frame, particle, 2] in Å; the first row is the
    block's origin, whose own increment links it to nothing inside the block
    and is ignored. Returns [frame, particle, 3] positions relative to that
    origin, with a zero normal component.
    """
    n, particles, _ = increments.shape
    if 4096 + 128 * n * particles > budget_bytes:
        raise ValueError("Displacement reconstruction exceeds byte budget. Narrow the particle batch")
    xyz = np.zeros((n, particles, 3))
    np.cumsum(increments[1:], axis=0, out=xyz[1:, :, :2])
    return xyz


def multi_origin_msd(
    positions_A: np.ndarray,
    *,
    normal_axis: int = 2,
    particle_batch: int = 128,
    max_lag: int | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Return (lag_frames, lateral MSD in Å²), averaging all time origins/lipids.

    positions_A: shape (n_frames, n_lipids, 3), unwrapped coordinates in Å.
    FFT autocorrelation gives O(n_lipids*n_frames*log(n_frames)) rather than
    an O(n_frames²) lag/origin loop. Batches bound temporary memory.
    """
    xyz = np.asarray(positions_A, dtype=np.float64)
    if xyz.ndim != 3 or xyz.shape[2] != 3:
        raise ValueError("positions_A must have shape (frames, lipids, 3)")
    n, particles, _ = xyz.shape
    if n < 3 or particles < 1:
        raise ValueError("At least 3 frames and 1 lipid are required")
    if not np.all(np.isfinite(xyz)):
        raise ValueError("Non-finite coordinates are not supported")
    if normal_axis not in (0, 1, 2):
        raise ValueError("normal_axis must be 0, 1 or 2")
    if particle_batch < 1:
        raise ValueError("particle_batch must be positive")
    maximum = n - 1 if max_lag is None else int(max_lag)
    if not 1 <= maximum < n:
        raise ValueError("max_lag must be between 1 and n_frames - 1")
    lateral = [axis for axis in range(3) if axis != normal_axis]
    sums = np.zeros(maximum + 1, dtype=np.float64)
    fft_length = 1 << ((2 * n - 1).bit_length())
    # Shifting the origin reduces catastrophic cancellation for coordinates
    # located far away from zero.
    for first in range(0, particles, particle_batch):
        p = xyz[:, first:first + particle_batch, lateral].copy()
        p -= p[0:1]
        q = np.sum(p * p, axis=2)
        prefix = np.vstack([np.zeros((1, q.shape[1])), np.cumsum(q, axis=0)])
        freq = np.fft.rfft(p, n=fft_length, axis=0)
        autocorr = np.fft.irfft(freq.conj() * freq, n=fft_length, axis=0)
        autocorr = np.sum(autocorr[:maximum + 1], axis=2)
        lags = np.arange(maximum + 1)
        squared = prefix[n - lags] + (prefix[n] - prefix[lags])
        sums += np.sum(squared - 2 * autocorr, axis=1)
    lags = np.arange(maximum + 1, dtype=int)
    msd = sums / ((n - lags) * particles)
    msd[0] = 0.0
    # Clamp only machine-precision round-off, never significant negative values.
    tolerance = 1e-10 * max(1.0, float(np.max(np.abs(msd))))
    if np.any(msd < -tolerance):
        raise ArithmeticError("FFT MSD has unphysical negative values")
    msd = np.maximum(msd, 0.0)
    return lags, msd


def positive_fit_lags(lags, interval):
    """Use the same physical endpoint tolerance for qualification and fitting."""
    low, high = interval
    after_start = (lags >= low) | np.isclose(lags, low, rtol=1e-10, atol=1e-10)
    before_stop = (lags <= high) | np.isclose(lags, high, rtol=1e-10, atol=1e-10)
    return (lags > 0) & after_start & before_stop


def spans_fit_interval(last_lag, interval):
    high = interval[1]
    return last_lag >= high or np.isclose(last_lag, high, rtol=1e-10, atol=1e-10)


def fit_diffusion(lag_ps, msd_A2, counts, *, fit_window_ps):
    """Fit the historical intercept/slope model over explicit common positive lags."""
    interval = diffusion_fit_window(fit_window_ps)
    t, y, n = np.asarray(lag_ps, float), np.asarray(msd_A2, float), np.asarray(counts)
    if (t.ndim != 1 or t.shape != y.shape or t.shape != n.shape or not np.isfinite(t).all()
            or np.any(t < 0) or np.any(np.diff(t) <= 0) or n.dtype.kind not in "iu" or np.any(n < 0)
            or np.any((n > 0) & (~np.isfinite(y) | (y < 0)))):
        raise ValueError("Invalid diffusion lag coordinates, counts or observed MSD")
    mask = positive_fit_lags(t, interval) & (n > 0)
    x, values, origins = t[mask], y[mask], n[mask]
    support = (float(x[0]), float(x[-1]), int(origins.min())) if x.size else (None, None, None)
    if len(x) < 4 or not spans_fit_interval(t[-1], interval):
        return DiffusionFit(interval, "insufficient_common_positive_lags", len(x), *support)
    if not np.any(values):
        return DiffusionFit(interval, "zero_motion", len(x), *support, 0., 0., 0.)
    slope, intercept = np.polyfit(x, values, 1)
    predicted = slope * x + intercept
    ss = np.sum((values - predicted) ** 2)
    total = np.sum((values - values.mean()) ** 2)
    if not np.isfinite([2.5 * slope, intercept, ss, total]).all():
        return DiffusionFit(interval, "invalid_slope", len(x), *support)
    r_squared = float(1. - ss / total) if total > 0 else None
    if r_squared is not None and not np.isfinite(r_squared):
        r_squared = None
    if slope <= 0 or total == 0:
        return DiffusionFit(interval, "invalid_slope", len(x), *support, None, float(slope), float(intercept), r_squared)
    return DiffusionFit(interval, "fit", len(x), *support, float(2.5 * slope), float(slope), float(intercept), r_squared)
