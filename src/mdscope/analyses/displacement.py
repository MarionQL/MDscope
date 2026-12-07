"""Fixed-cohort lateral displacement from recoverable, validated source evidence."""

import json

import numpy as np

from ..contracts.measurements import diffusion_fit_window
from ..contracts.outputs import EvidenceBatch, ObservationState, displacement_axes, displacement_groups
from ..contracts.statistics import DiffusionFit
from ..core.periodic import orthorhombic_lengths

SOURCE_ROLE = "displacement_source"


def bind_cohorts(request, table, atoms, upper):
    """Intersect one-per-lipid anchors with the caller's immutable initial leaflet assignment."""
    markers = table.anchor_indices
    budget = json.loads(dict(request.resources)["budget_bytes"])
    if 4096 + 256 * (len(markers) + len(atoms)) > budget:
        raise ValueError("Displacement cohort construction exceeds byte budget. Narrow the anchors or raise budget_bytes")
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


def paired_source_frames(primary, alternate):
    """Pair the historical raw-sample route by exact frame index and physical time."""
    if len(primary) != len(alternate):
        raise ValueError("Alternate MSD source has different sampled frame coverage")
    for main, raw in zip(primary, alternate, strict=True):
        if raw.frame != main.frame:
            raise ValueError("Alternate MSD source frame identity differs")
        if not np.isfinite(raw.time) or abs(float(raw.time) - float(main.time)) > 1e-8:
            raise ValueError("Alternate MSD source physical sampling times differ")
        yield main, raw


class DisplacementSource:
    """Record wrapped lateral marker coordinates and periods without cross-chunk state."""

    coordinate_role = "validated_msd_source"

    def __init__(self, request, binding, max_part_bytes):
        self.keys = (request.key,)
        self.binding = binding
        axis = "xyz".index(json.loads(dict(request.criterion_values)["axis"]))
        self.lateral = [i for i in range(3) if i != axis]
        self.budget = json.loads(dict(request.resources)["budget_bytes"])
        cohorts = displacement_groups(binding)
        self.members = {group: np.asarray(atoms, dtype=np.int64) for group, atoms in cohorts.items()}
        self.axes = {group: displacement_axes(atoms) for group, atoms in cohorts.items()}
        self.cells = sum(max(1, len(atoms)) * 4 for atoms in self.members.values())
        self.metadata = 4096 + 256 * (len(cohorts) + sum(map(len, self.members.values())))
        self.largest = max(max(1, len(atoms)) * 40 for atoms in self.members.values())
        self.max_part_bytes = max_part_bytes
        self.rows = []

    def update(self, frame):
        if frame.coordinate_role != self.coordinate_role:
            raise ValueError("Displacement requires validated source coordinates")
        length = len(self.rows) + 1
        if (length * self.largest > self.max_part_bytes
                or self.metadata + length * (256 + 64 * self.cells) > self.budget):
            raise ValueError("Displacement chunk exceeds byte budget. Lower chunk_frames or narrow anchors")
        lengths = orthorhombic_lengths(frame.box) if frame.valid else None
        periods = lengths[self.lateral] if lengths is not None else None
        data = []
        for atoms in self.members.values():
            rows = np.zeros((max(1, len(atoms)), 4))
            state = ObservationState.MISSING_OBSERVATION
            if frame.valid and not len(atoms):
                state = ObservationState.ABSENT_POPULATION
            elif periods is not None:
                rows[:, :2] = np.remainder(frame.positions[np.ix_(atoms, self.lateral)], periods)
                rows[:, :2] = np.where(rows[:, :2] == periods, 0, rows[:, :2])
                rows[:, 2:] = periods
                state = ObservationState.OBSERVED
            data.append((rows, state))
        self.rows.append(data)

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


def continuous_step(previous, current):
    """Check for a unique local image in the destination orthorhombic cell."""
    periods = current[0, 2:]
    delta = current[:, :2] - previous[:, :2]
    images = _image_shift(delta, periods)
    # A jump requiring multiple images is outside the local-step convention.
    remainder = np.abs(delta - images * periods)
    return (np.all(np.abs(images) <= 1)
            and not np.any(np.isclose(remainder, periods / 2, rtol=1e-7, atol=1e-8)))


def _image_shift(delta, periods):
    """Component-wise lattice indices for a displacement in the destination cell."""
    return np.rint(delta / periods)


def displacement_evidence(wrapped, periods, *, budget_bytes):
    """Accumulate Cartesian minimum-image increments in the destination frame's cell.

    Wrapped coordinates have shape [frame, particle, 2] and periods have shape
    [frame, 2], both in Å. The caller establishes adjacency and unique local
    images. Affine motion present in Cartesian steps contributes to the MSD.
    """
    n, particles, _ = wrapped.shape
    if periods.shape != (n, 2):
        raise ValueError("Displacement requires two lateral periods for each frame")
    if 4096 + 128 * n * particles > budget_bytes:
        raise ValueError("Displacement unwrapping exceeds byte budget. Narrow the particle batch")
    delta = np.diff(wrapped, axis=0)
    step_periods = periods[1:, None, :]
    shifts = _image_shift(delta, step_periods)
    shifts *= step_periods
    delta -= shifts
    del shifts
    xyz = np.zeros((n, particles, 3))
    np.cumsum(delta, axis=0, out=xyz[1:, :, :2])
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
