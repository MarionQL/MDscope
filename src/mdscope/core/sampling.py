"""Which source frames are measured: frame indices or physical simulation time.

``frames: {unit, start, stop, stride}`` takes one unit for all three values:

* ``frame`` (the default): integer source-frame indices, exactly the
  slice ``[start:stop:stride]`` (start 0, stop the end, stride 1 when
  omitted).
* ``ps`` or ``ns``: finite decimal times on the trajectory's own
  timestamps. ``ns`` is converted exactly to ``ps`` (``canonical_request``)
  so equivalent spellings are one request. The first sampled frame is the
  first stored frame at or after ``start`` (the first frame when omitted),
  only frames before ``stop`` are kept (to the end when omitted) and the
  stride, anchored at the first sampled frame, must be a positive whole
  number of stored-frame intervals; omitted, every stored frame is sampled.

Physical sampling is resolved for each replica from the timestamps its
trajectory stores (``time_grid``), never from an integration time step or a
frame count. It needs a format that stores a time per frame
(``TIMESTAMPED_FORMATS``). Resolution answers four questions separately and
refuses, never rounds or interpolates, whatever it cannot answer exactly:

1. Representation precision. A stored time is bounded by half a unit in the
   last place of its storage: float32 when every time is a single-precision
   value (XTC, and TRR or NetCDF as usually written), otherwise 2⁻³² of its
   magnitude. Neighbouring times closer than their precision are refused.
2. Regular grid. The sampled window (with any frame a bound falls on) must be
   consistent with one exact decimal grid ``first + k × interval``: of the
   grids every stored time agrees with, the one whose first time and interval
   carry the fewest decimal digits together. No such grid is irregular; two
   with equally few digits are ambiguous.
3. Boundaries. Reconstructed times are compared with ``start`` and ``stop``
   as exact decimals. A bound within a stored time's precision that is not
   its reconstructed time cannot be placed before or after that frame and is
   refused.
4. Stride. The stride divided by the reconstructed interval must be an exact
   whole number.

Frame-index sampling stays available for input that is refused.

The resolution is a frame slice ``(start, stop, step)`` streamed by the
unchanged frame path, plus the expected time of every sampled frame, which
streaming checks against each frame it reads. XTC times are read from the
frame headers at the reader's frame offsets (``time_grid``); other formats
decode every stored frame once (no analysis). The result, with its exact
grid, is kept in the replica receipt with the attested trajectory identity,
so a replay of unchanged inputs does not read the trajectory again, together
with the attested stored times of the window's edges (the frames either side
of its first and last included frames). A saved resolution must follow from
its own grid, the requested stride, its storage, the attested time grid and
those edges, which must select exactly the recorded window
(``check_resolution``); every saved sample and committed checkpoint part must
follow from the resolution (``check_sampled_frames``). Every comparison of a
stored time uses that time's own precision (``agrees``). Topology-only
binding never resolves physical sampling.
"""
from __future__ import annotations

from dataclasses import dataclass
from decimal import ROUND_CEILING, ROUND_FLOOR, Context, Decimal
from hashlib import sha256
from itertools import islice
import os
import re

import numpy as np

UNITS = ("frame", "ps", "ns")
PS_PER = {"ps": Decimal(1), "ns": Decimal(1000)}
# MDAnalysis reader formats whose files store a time for every frame. Other
# readers synthesize time as frame × dt, which is not a recorded timestamp.
TIMESTAMPED_FORMATS = frozenset({"XTC", "TRR", "TNG", "NCDF", "H5MD"})


def _decimal_text(value):
    """The shortest exact decimal text of a finite number (no exponent, no trailing zeros)."""
    text = format(value.normalize(), "f")
    return text[:-2] if text.endswith(".0") else text


def canonical_request(frames):
    """The one canonical form of an authored ``frames`` section.

    Frame mode keeps integer ``start``/``stop``/``stride`` (defaults 0, null,
    1); physical mode becomes ``unit: ps`` with exact decimal texts, null
    meaning "first frame", "to the end" and "every stored frame".
    """
    frames = dict(frames or {})
    unit = frames.get("unit", "frame")
    if unit not in UNITS:
        raise ValueError(f"frames.unit must be one of {', '.join(UNITS)}; got {unit!r}")
    start, stop, stride = (frames.get(key) for key in ("start", "stop", "stride"))
    if unit == "frame":
        start = 0 if start is None else start
        stride = 1 if stride is None else stride
        for key, value, low in (("start", start, 0), ("stride", stride, 1)):
            if type(value) is not int or value < low:
                raise ValueError(f"frames.{key} must be an integer frame index ≥ {low} with unit: frame; "
                                 f"got {value!r}")
        if stop is not None and (type(stop) is not int or stop <= start):
            raise ValueError(f"frames.stop must be an integer frame index after start with unit: frame; got {stop!r}")
        return {"unit": "frame", "start": start, "stop": stop, "stride": stride}
    scale, exact = PS_PER[unit], {}
    for key, value in (("start", start), ("stop", stop), ("stride", stride)):
        if value is None:
            exact[key] = None
            continue
        if type(value) not in (int, float) or not np.isfinite(value):
            raise ValueError(f"frames.{key} must be a finite number of {unit}; got {value!r}")
        exact[key] = abs(Decimal(repr(value)) * scale) if value == 0 else Decimal(repr(value)) * scale
    if exact["start"] is not None and exact["start"] < 0:
        raise ValueError(f"frames.start must be ≥ 0 {unit}")
    if exact["stride"] is not None and exact["stride"] <= 0:
        raise ValueError(f"frames.stride must be a positive time in {unit}")
    if exact["stop"] is not None and exact["stop"] <= (exact["start"] or 0):
        raise ValueError("frames.stop must come after frames.start")
    return {"unit": "ps", **{key: None if value is None else _decimal_text(value) for key, value in exact.items()}}


def describe(request):
    """A request in words, e.g. ``frames 0 to the end, every 2nd frame`` or ``100000 ps to the end, every stored
    frame``."""
    if request is None:
        return "no recorded sampling"
    unit = request["unit"]
    start = request["start"] if request["start"] is not None else "the first frame"
    stop = request["stop"] if request["stop"] is not None else "the end"
    if unit == "frame":
        stride = "every frame" if request["stride"] == 1 else f"every {request['stride']} frames"
        return f"frames {start} to {stop}, {stride}"
    stride = "every stored frame" if request["stride"] is None else f"every {request['stride']} ps"
    return f"{start} ps to {stop} (exclusive), {stride}".replace("the first frame ps", "the first frame")


def is_physical(request):
    return request["unit"] != "frame"


def frame_slice(request):
    """The ``(start, stop, stride)`` slice of a frame-mode request."""
    if is_physical(request):
        raise ValueError("Physical-time sampling is resolved per replica from its trajectory timestamps")
    return request["start"], request["stop"], request["stride"]


# Resolution on stored timestamps -------------------------------------------------------------------------------------
#
# Four separate questions, each answered exactly or refused:
#
# 1. Representation precision: how far a stored timestamp can be from the time
#    it records (``representation_precision``).
# 2. Regular grid: the one exact decimal grid ``first + k × interval`` every
#    stored timestamp of the sampled window is consistent with at that
#    precision (``reconstruct_grid``).
# 3. Boundaries: which reconstructed frame times lie at or after ``start`` and
#    before ``stop``, compared as exact decimals.
# 4. Stride: an exact whole number of reconstructed intervals.

RESOLVER = "exact-decimal-grid/3"
# Fractional decimal digits a reconstructed time or interval may carry.
MAX_DIGITS = 12
# Stored double-precision times are trusted to 2⁻³² of their magnitude: writers
# accumulate a few rounding steps (t₀ + step × dt) before storing them.
DOUBLE_RELATIVE = 2. ** -32
# Allowance for float64 arithmetic on reconstructed times, relative to their magnitude.
ARITHMETIC = 2. ** -48
_EXACT = Context(prec=120)
STORAGES = ("float32", "float64")
# Formats whose files can store a time only as a single-precision value.
SINGLE_PRECISION_FORMATS = frozenset({"XTC"})


def stored_precision(storage, times):
    """The half-unit bound, in ps, of each of ``times`` stored as ``storage``.

    Single-precision values are bounded by half a float32 unit in the last
    place at their own magnitude; double-precision values by
    ``DOUBLE_RELATIVE`` of their magnitude.
    """
    magnitude = np.abs(np.asarray(times, dtype=np.float64))
    if storage == "float32":
        with np.errstate(over="ignore", invalid="ignore"):
            return np.spacing(magnitude.astype(np.float32)).astype(np.float64) / 2
    if storage == "float64":
        return magnitude * DOUBLE_RELATIVE + np.spacing(magnitude)
    raise ValueError(f"unknown timestamp storage {storage!r}")


def representation_precision(times):
    """``(storage, precision)``: how ``times`` are stored and the half-unit bound of each one, in ps.

    Times that are all single-precision values (XTC; TRR and NetCDF as usually
    written) are ``float32``; others ``float64`` (``stored_precision``).
    """
    storage = "float32" if is_single_precision(times) else "float64"
    return storage, stored_precision(storage, times)


def _within(times, precision, recorded):
    """The timestamp-precision policy: each stored time lies within its own precision of its recorded time.

    The allowance ``|recorded| × ARITHMETIC`` covers float64 arithmetic on the
    recorded time. Resolution (``reconstruct_grid``), saved resolutions
    (``check_resolution``), streamed frames and saved evidence
    (``check_sampled_frames``) all apply this one rule.
    """
    recorded = np.asarray(recorded, dtype=np.float64)
    with np.errstate(invalid="ignore"):
        return np.abs(np.asarray(times, dtype=np.float64) - recorded) <= precision + np.abs(recorded) * ARITHMETIC


def agrees(storage, times, recorded):
    """Whether every stored time, stored as ``storage``, agrees with its recorded time (``_within``)."""
    return bool(_within(times, stored_precision(storage, times), recorded).all())


def is_single_precision(times):
    """Whether every one of ``times`` is a single-precision value."""
    times = np.asarray(times, dtype=np.float64)
    with np.errstate(over="ignore"):
        return bool(np.array_equal(times.astype(np.float32).astype(np.float64), times))


def _check_increasing(times, precision, where):
    steps = np.diff(times)
    if (steps <= 0).any():
        index = int(np.argmax(steps <= 0))
        raise ValueError(f"{where} timestamps are not strictly increasing at frame {index + 1} "
                         f"({times[index]:g} → {times[index + 1]:g} ps); use frames.unit: frame")
    close = steps <= precision[:-1] + precision[1:]
    if close.any():
        index = int(np.argmax(close))
        raise ValueError(f"{where} timestamps of frames {index} and {index + 1} ({times[index]!r} and "
                         f"{times[index + 1]!r} ps) are closer than their stored precision "
                         f"(±{precision[index + 1]:.3g} ps), so their times cannot be resolved; "
                         "use frames.unit: frame")


def _decimals(low, high):
    """The decimals with the fewest fractional digits (at most ``MAX_DIGITS``) in ``[low, high]``, in order.

    Yielded one at a time: a wide interval holds many whole numbers, and a
    caller stops once two establish ambiguity.
    """
    low, high = Decimal(float(low)), Decimal(float(high))
    for digits in range(MAX_DIGITS + 1):
        quantum = Decimal(1).scaleb(-digits)
        first = _EXACT.divide(low, quantum).to_integral_value(rounding=ROUND_CEILING)
        last = _EXACT.divide(high, quantum).to_integral_value(rounding=ROUND_FLOOR)
        if first <= last:
            for n in range(int(first), int(last) + 1):
                yield _EXACT.multiply(Decimal(n), quantum)
            return


def _scaled(value, scale):
    return int(_EXACT.multiply(value, Decimal(1).scaleb(scale)))


def _consistent(times, precision, first, interval):
    """Whether every stored time is within its precision of ``first + k × interval`` (computed exactly)."""
    scale = max(0, -first.as_tuple().exponent, -(interval or Decimal(0)).as_tuple().exponent)
    origin, step = _scaled(first, scale), _scaled(interval or Decimal(0), scale)
    if max(abs(origin), abs(origin + (len(times) - 1) * step)) >= 2 ** 62:
        return False
    exact = (origin + np.arange(len(times), dtype=np.int64) * step) / 10. ** scale
    return bool(_within(times, precision, exact).all())


@dataclass(frozen=True)
class DecimalGrid:
    """Exact recorded times ``first_ps + (frame - first_frame) × interval_ps`` of ``n_frames`` stored frames."""

    first_frame: int
    n_frames: int
    first_ps: Decimal
    interval_ps: Decimal | None

    def time(self, frame):
        offset = frame - self.first_frame
        return self.first_ps if not offset else _EXACT.add(self.first_ps,
                                                          _EXACT.multiply(Decimal(offset), self.interval_ps))

    def receipt(self):
        return {"first_frame": self.first_frame, "n_frames": self.n_frames, "first_ps": _decimal_text(self.first_ps),
                "interval_ps": None if self.interval_ps is None else _decimal_text(self.interval_ps)}

    @classmethod
    def from_receipt(cls, receipt):
        interval = receipt["interval_ps"]
        return cls(int(receipt["first_frame"]), int(receipt["n_frames"]), Decimal(receipt["first_ps"]),
                   None if interval is None else Decimal(interval))


def _digits(value):
    return max(0, -value.normalize().as_tuple().exponent)


def _grids(times, precision, interval, probe, allowance):
    """Grids of one candidate ``interval``: first times of the fewest digits every stored time agrees with."""
    k = np.arange(len(times), dtype=np.float64)
    for rows in (probe, slice(None)):  # A coarse probe first refuses most candidates cheaply.
        offsets = times[rows] - k[rows] * float(interval)
        low = float(np.max(offsets - precision[rows])) - allowance
        high = float(np.min(offsets + precision[rows])) + allowance
        if low > high:
            return []
    found = []
    for first in _decimals(low, high):
        if _consistent(times, precision, first, interval):
            found.append((first, interval))
            if len(found) == 2:
                break  # Ambiguous already.
    return found


def _regular_candidates(times, precision):
    """The grids of two or more stored times whose first time and interval carry the fewest digits."""
    count = len(times)
    allowance = (float(np.abs(times).max()) + 1.) * ARITHMETIC
    lowest = ((times[-1] - precision[-1]) - (times[0] + precision[0]) - allowance) / (count - 1)
    highest = ((times[-1] + precision[-1]) - (times[0] - precision[0]) + allowance) / (count - 1)
    probe = np.unique(np.linspace(0, count - 1, min(count, 257)).astype(np.int64))
    best, candidates = None, []
    for digits in range(MAX_DIGITS + 1) if lowest > 0 else ():
        if best is not None and digits > best:
            break  # A grid with a longer interval cannot have fewer digits.
        quantum = Decimal(1).scaleb(-digits)
        low = _EXACT.divide(Decimal(float(lowest)), quantum).to_integral_value(rounding=ROUND_CEILING)
        high = _EXACT.divide(Decimal(float(highest)), quantum).to_integral_value(rounding=ROUND_FLOOR)
        if high - low >= 1000:
            break
        for n in range(int(low), int(high) + 1):
            if digits and n % 10 == 0:
                continue  # Already tried with fewer digits.
            grids = _grids(times, precision, _EXACT.multiply(Decimal(n), quantum), probe, allowance)
            best, candidates = _keep_fewest(best, candidates, grids, digits)
    return candidates


def _keep_fewest(best, candidates, grids, digits):
    """Merge ``grids`` (of an interval with ``digits`` decimals) into the candidates of fewest digits ``best``."""
    for grid in grids:
        score = _digits(grid[0]) + digits
        if best is None or score < best:
            best, candidates = score, [grid]
        elif score == best:
            candidates.append(grid)
    return best, candidates


def reconstruct_grid(times, precision, first_frame=0, where="trajectory"):
    """The one regular decimal grid of ``times`` at their ``precision``; irregular or ambiguous times are refused.

    Of every grid ``first + k × interval`` that each stored time agrees with
    within its precision, the one whose first time and interval carry the
    fewest decimal digits together is the recorded grid. Two such grids are
    ambiguous.
    """
    times, precision = np.asarray(times, dtype=np.float64), np.asarray(precision, dtype=np.float64)
    count = len(times)
    candidates = []
    if count == 1:
        candidates = [(first, None) for first in islice(_decimals(times[0] - precision[0], times[0] + precision[0]), 2)]
    else:
        candidates = _regular_candidates(times, precision)
    if not candidates:
        if count > 1:
            line = times[0] + np.arange(count) * (times[-1] - times[0]) / (count - 1)
            frame = int(np.argmax(np.abs(times - line)))
            raise ValueError(f"{where} timestamps are irregular in the sampled window (frame {first_frame + frame} "
                             f"at {times[frame]:g} ps is off the {(times[-1] - times[0]) / (count - 1):g} ps grid); "
                             "a physical stride cannot be represented as a frame slice. Use frames.unit: frame")
        raise ValueError(f"{where}: stored timestamp {times[0]!r} ps has no decimal time at its precision; "
                         "use frames.unit: frame")
    if len(candidates) > 1:
        shown = ", ".join(f"{_decimal_text(first)} + k × {_decimal_text(interval) if interval else '—'} ps"
                          for first, interval in candidates[:3])
        raise ValueError(f"{where} timestamps are consistent with more than one decimal time grid at their stored "
                         f"precision ({shown}); the sampled times are ambiguous. Use frames.unit: frame")
    (first, interval), = candidates
    return DecimalGrid(first_frame, count, first, interval)


def _exact(value):
    return Decimal(float(value))


def _first_possibly_at_or_after(times, precision, bound):
    """The first frame whose stored time and precision admit a recorded time at or after ``bound``."""
    upper = times + precision
    index = int(np.searchsorted(upper, float(bound), side="left"))
    while index > 0 and _EXACT.add(_exact(times[index - 1]), _exact(precision[index - 1])) >= bound:
        index -= 1
    while index < len(times) and _EXACT.add(_exact(times[index]), _exact(precision[index])) < bound:
        index += 1
    return index


def _straddles(times, precision, index, bound):
    """Whether ``bound`` lies within the stored precision of frame ``index``."""
    return index < len(times) and _EXACT.subtract(_exact(times[index]), _exact(precision[index])) <= bound


@dataclass(frozen=True)
class TimeGrid:
    """The stored timestamps of one trajectory, in ps, and how they were read."""

    format: str
    times: np.ndarray
    method: str = "decoded frames"

    def receipt(self):
        times = np.ascontiguousarray(self.times, dtype="<f8")
        return {"format": self.format, "n_frames": int(len(times)), "read": self.method,
                "first_ps": float(times[0]) if len(times) else None,
                "last_ps": float(times[-1]) if len(times) else None,
                "times_sha256": sha256(times.tobytes()).hexdigest()}


# Timestamp admission. It bounds the arrays MDscope itself allocates to read
# and resolve a trajectory's times, once the trajectory reader is open; what a
# third-party reader allocates (MDAnalysis' frame offsets, for one) is outside
# it. Those arrays peak at about 57 bytes per stored frame (28 to read XTC
# headers; the 8-byte times plus 49 to resolve), measured with tracemalloc.
# 96 bytes per frame bounds that with room to spare, and 512 MiB admits about
# 5.6 million stored frames, e.g. 5.6 μs saved every picosecond. Frame-index
# sampling needs no timestamps and stays available beyond it.
TIMESTAMP_BYTES_PER_FRAME = 96
TIMESTAMP_BUDGET_BYTES = 512 << 20


def admit_timestamps(n_frames, where="trajectory"):
    """Refuse, before MDscope allocates any trajectory-length array, timestamps whose resolution would exceed its bound.

    The reader's own allocations on opening the trajectory are not counted.
    """
    needed = TIMESTAMP_BYTES_PER_FRAME * int(n_frames)
    if needed > TIMESTAMP_BUDGET_BYTES:
        raise ValueError(f"{where}: resolving physical sampling on {n_frames} stored frames needs about {needed} "
                         f"bytes of timestamps, beyond the {TIMESTAMP_BUDGET_BYTES}-byte timestamp bound; use "
                         "frames.unit: frame for this trajectory")


# How a time grid was read, as ``execute`` discloses it. Decoding is one extra pass over the trajectory.
READS = {"frame headers": "times read from XTC frame headers",
         "decoded frames": "an extra pass decoded every frame once for its time"}
# XTC frames begin with four big-endian 32-bit words: magic, atom count, step and time.
_XTC_MAGIC = 1995


def xtc_offsets(reader, size):
    """``(path, frame offsets)`` of an XTC ``reader`` whose every frame begins with ``size`` readable bytes, or ``None``."""
    try:
        offsets = np.asarray(reader._xdr.offsets, dtype=np.int64)
        path = reader.filename
    except AttributeError:
        return None
    if len(offsets) != len(reader) or not len(offsets):
        return None
    if offsets.min() < 0 or offsets.max() + size > os.path.getsize(path):
        return None
    return path, offsets


def xtc_header(descriptor, offset, size, n_atoms):
    """The leading ``size`` bytes of the XTC frame at ``offset``, or ``None`` unless they begin a frame of
    ``n_atoms`` atoms (magic, atom count, step, time, then the box)."""
    chunk = os.pread(descriptor, size, int(offset))
    if len(chunk) != size:
        return None
    magic, atoms = np.frombuffer(chunk, dtype=">i4", count=2)
    return chunk if magic == _XTC_MAGIC and atoms == n_atoms else None


def _xtc_header_times(reader):
    """Every frame time of an XTC file read from its frame headers at the reader's frame offsets, or ``None``.

    Each 16-byte header is read in place (magic, atoms, step, time), so memory
    holds 16 bytes per frame however large the trajectory is.
    """
    found = xtc_offsets(reader, 16)
    if found is None:
        return None
    path, offsets = found
    descriptor = os.open(path, os.O_RDONLY)
    try:
        raw = np.empty(16 * len(offsets), dtype=np.uint8)
        for index in range(len(offsets)):
            chunk = xtc_header(descriptor, offsets[index], 16, reader.n_atoms)
            if chunk is None:
                return None
            raw[16 * index:16 * index + 16] = np.frombuffer(chunk, dtype=np.uint8)
    finally:
        os.close(descriptor)
    return raw.view(">f4").reshape(-1, 4)[:, 3].astype(np.float64)


def time_grid(universe, where="trajectory"):
    """Read every stored timestamp of ``universe``'s trajectory once, refusing a format without them.

    XTC times are read from the frame headers at the reader's frame offsets
    (no coordinate is decompressed) and checked against the first and last
    decoded frames. Other formats decode every frame once. The frame count is
    admitted (``admit_timestamps``) before anything is read.
    """
    reader = universe.trajectory
    formats = getattr(type(reader), "format", None)
    formats = {formats} if isinstance(formats, str) else set(formats or ())
    found = sorted(formats & TIMESTAMPED_FORMATS)
    if not found:
        raise ValueError(f"{type(reader).__name__} files store no per-frame timestamps (times would be frame × dt); "
                         "physical-time sampling needs XTC, TRR, TNG, NetCDF or H5MD trajectories. Use "
                         "frames.unit: frame for this input")
    admit_timestamps(len(reader), where)
    times = _xtc_header_times(reader) if "XTC" in found else None
    if times is not None:
        decoded = [float(reader[index].time) for index in sorted({0, len(times) - 1})]
        if decoded != [float(times[0]), float(times[-1])]:
            times = None
    method = "frame headers"
    if times is None:
        times = np.fromiter((float(ts.time) for ts in reader), dtype=np.float64, count=len(reader))
        method = "decoded frames"
    reader.rewind()
    return TimeGrid(found[0], times, method)


def resolve(request, grid, where="trajectory"):
    """Resolve a physical request on one trajectory's timestamps to an exact frame slice.

    Returns ``(frames, sample_times, report)``: the slice ``(start, stop,
    step)``, the expected sampled times ``(first_ps, interval_ps, storage)``
    streaming checks (``check_sampled_frames``), and the receipt report of the
    resolution. The first sampled frame is the first whose recorded time is at
    or after ``start``; frames at or after ``stop`` are excluded. A bound
    within a stored timestamp's precision but not equal to its reconstructed
    time is ambiguous and refused. The report's ``boundary`` attests the
    stored times of the frames at the window's edges: the one before the
    first included frame, the first and last included frames, and the first
    excluded one, so a saved resolution proves its window complete
    (``check_resolution``).
    """
    admit_timestamps(len(grid.times), where)
    times = np.asarray(grid.times, dtype=np.float64)
    if not len(times):
        raise ValueError(f"{where} has no frames")
    if not np.isfinite(times).all():
        raise ValueError(f"{where} stores non-finite timestamps; use frames.unit: frame")
    storage, precision = representation_precision(times)
    _check_increasing(times, precision, where)
    start, stop = (None if request[key] is None else Decimal(request[key]) for key in ("start", "stop"))
    first = 0 if start is None else _first_possibly_at_or_after(times, precision, start)
    end = len(times) if stop is None else _first_possibly_at_or_after(times, precision, stop)
    if first >= end:
        raise ValueError(f"{where}: no stored frame lies in the requested window "
                         f"[{request['start'] or 'first frame'}, {request['stop'] or 'end'}) ps "
                         f"(timestamps {times[0]:g} to {times[-1]:g} ps)")
    region = end + (stop is not None and _straddles(times, precision, end, stop))
    exact = reconstruct_grid(times[first:region], precision[first:region], first, where)
    for name, bound, index in (("start", start, first), ("stop", stop, end)):
        if bound is not None and _straddles(times, precision, index, bound) and exact.time(index) != bound:
            raise ValueError(f"{where}: requested {name} {_decimal_text(bound)} ps lies within the stored precision "
                             f"(±{precision[index]:.3g} ps) of frame {index} at {_decimal_text(exact.time(index))} ps, "
                             "so whether that frame is before or after it cannot be decided. Move the bound, or use "
                             "frames.unit: frame")
    frames, sample_times, report = _report(
        request, exact, (first, None if stop is None else end, _step(request, exact, where)), storage)
    def edge(frame):
        return {"frame": frame, "stored_ps": float(times[frame])}

    report["boundary"] = {"before": None if first == 0 else edge(first - 1), "first": edge(first),
                          "last": edge(end - 1), "after": None if end == len(times) else edge(end)}
    return frames, sample_times, report


def _step(request, exact, where):
    """The frame step of the requested stride: an exact whole number of the grid's recorded intervals."""
    interval = exact.interval_ps
    if request["stride"] is None:
        return 1
    if interval is None:
        raise ValueError(f"{where}: one stored frame lies in the window, so its stored interval (and the "
                         f"{request['stride']} ps stride) cannot be resolved")
    ratio = _EXACT.divide(Decimal(request["stride"]), interval)
    if ratio < 1 or ratio != ratio.to_integral_value():
        raise ValueError(f"{where}: stride {request['stride']} ps is not a positive whole number of the "
                         f"stored {_decimal_text(interval)} ps frame interval; choose a multiple of it")
    return int(ratio)


def _report(request, exact, frames, storage):
    """Sample times and receipt report of a resolution, from its exact grid and timestamp storage alone."""
    first, end, step = frames
    end = exact.first_frame + exact.n_frames if end is None else end
    sampled = range(first, end, step)
    last = sampled[-1]
    interval = exact.interval_ps
    selected = None if interval is None else _EXACT.multiply(interval, Decimal(step))
    start, stop = (None if request[key] is None else Decimal(request[key]) for key in ("start", "stop"))
    after = _EXACT.add(exact.time(last), selected or Decimal(0))
    report = {"resolver": RESOLVER, "frames": list(frames), "n_sampled": len(sampled),
              "first_sampled_ps": float(exact.time(first)), "last_sampled_ps": float(exact.time(last)),
              "stored_interval_ps": None if interval is None else float(interval),
              "sampled_interval_ps": None if selected is None else float(selected),
              "start_adjusted": start is not None and exact.time(first) != start,
              "stop_adjusted": stop is not None and after != stop,
              "grid": exact.receipt(), "storage": storage}
    return tuple(frames), (float(exact.time(first)), 0. if selected is None else float(selected), storage), report


_SHA256 = re.compile(r"[0-9a-f]{64}")


def _stored_time(value, storage):
    """A stored timestamp of an attested receipt: a finite float of ``storage``."""
    return (type(value) is float and bool(np.isfinite(value))
            and (storage == "float64" or is_single_precision([value])))


def _attested_time_grid(attested, storage):
    """The structure of a time-grid receipt (``TimeGrid.receipt``) and the storage its format and ends allow."""
    n, first, last = attested["n_frames"], attested["first_ps"], attested["last_ps"]
    return (set(attested) == {"format", "n_frames", "read", "first_ps", "last_ps", "times_sha256"}
            and attested["format"] in TIMESTAMPED_FORMATS and attested["read"] in READS
            and type(n) is int and n >= 1 and _stored_time(first, storage) and _stored_time(last, storage)
            and (first == last if n == 1 else first < last)
            and type(attested["times_sha256"]) is str and bool(_SHA256.fullmatch(attested["times_sha256"]))
            and storage in STORAGES and (storage == "float32" or attested["format"] not in SINGLE_PRECISION_FORMATS))


def _precision(storage, value):
    return Decimal(float(stored_precision(storage, [value])[0]))


def _attested_edge(boundary, name, frame, storage, attested):
    """The stored time ``boundary[name]`` attests for ``frame``, or ``None`` if it does not.

    It must be a value of ``storage`` and equal the attested first or last
    trajectory time when ``frame`` is the trajectory's first or last frame.
    """
    edge = boundary[name]
    if (not isinstance(edge, dict) or set(edge) != {"frame", "stored_ps"} or type(edge["frame"]) is not int
            or edge["frame"] != frame or not _stored_time(edge["stored_ps"], storage)
            or frame == 0 and edge["stored_ps"] != attested["first_ps"]
            or frame == attested["n_frames"] - 1 and edge["stored_ps"] != attested["last_ps"]):
        return None
    return edge["stored_ps"]


def _complete(boundary, exact, attested, storage, frames, start, stop):
    """Whether the window ``frames`` holds every stored frame of ``[start, stop)`` and no other.

    The attested stored times at the window's edges (``resolve``) must lead to
    the decisions resolution made, under the same precision policy:

    * the frame before the first included one (if any) lies before ``start``
      even at the top of its precision;
    * the first included frame lies at or after ``start`` within its
      precision, and if ``start`` is within that precision, its grid time
      equals ``start``;
    * the last included frame lies before ``stop`` even at the top of its
      precision;
    * the first excluded frame (if any) lies at or after ``stop`` within its
      precision, and if ``stop`` is within that precision, it is on the grid
      at ``stop``.

    The included frames lie on the grid. Without a bound the window reaches
    the trajectory's first or last frame. Nothing is extrapolated beyond the
    reconstructed region.
    """
    first, end, _ = frames
    stored = attested["n_frames"]
    last_region = exact.first_frame + exact.n_frames
    if (end is None) != (stop is None):
        return False
    end = stored if end is None else end
    if (not isinstance(boundary, dict) or set(boundary) != {"before", "first", "last", "after"}
            or type(end) is not int or not first < end <= last_region <= stored):
        return False
    edges = {name: _attested_edge(boundary, name, frame, storage, attested) if frame is not None else None
             for name, frame in (("before", first - 1 if first else None), ("first", first), ("last", end - 1),
                                 ("after", end if end < stored else None))}
    if (edges["first"] is None or edges["last"] is None
            or (boundary["before"] is None) != (first == 0) or (boundary["after"] is None) != (end == stored)
            or first and edges["before"] is None or end < stored and edges["after"] is None
            or not agrees(storage, [edges["first"], edges["last"]], [float(exact.time(first)),
                                                                    float(exact.time(end - 1))])):
        return False

    def low(value):
        return _EXACT.subtract(Decimal(value), _precision(storage, value))

    def high(value):
        return _EXACT.add(Decimal(value), _precision(storage, value))

    if start is None:
        if first != 0:
            return False
    elif (first and high(edges["before"]) >= start or high(edges["first"]) < start or exact.time(first) < start
          or low(edges["first"]) <= start and exact.time(first) != start):
        return False
    if stop is None:
        return last_region == stored
    if high(edges["last"]) >= stop or exact.time(end - 1) >= stop:
        return False
    if end == stored:
        return last_region == stored
    if high(edges["after"]) < stop:
        return False
    if low(edges["after"]) > stop:  # the excluded frame is past stop at its precision; the region ends before it
        return last_region == end
    return (last_region == end + 1 and exact.time(end) == stop
            and agrees(storage, [edges["after"]], [float(exact.time(end))]))


def check_resolution(receipt, request, where="replica"):
    """Hold a saved resolution to its exact grid, its attested time grid and window edges, and its request.

    Returns ``(frames, sample_times)``. Nothing recorded is trusted on its
    own:

    * the step follows from the requested stride and the recorded interval;
    * the report and sample times follow from the grid and storage (``_report``);
    * the storage must be one the format and the attested times allow;
    * the attested first and last trajectory times lie on the grid when the
      resolution reaches the trajectory's ends, at their own precision
      (``agrees``);
    * the window is complete: the attested stored times of the frames beside
      it prove the first included and the first excluded frame (``_complete``).

    A receipt of another resolver, request or recorded grid is refused, never
    reinterpreted. Saved evidence is then held to the sample times returned
    here (``check_sampled_frames``). What saved-only work cannot re-establish
    without the trajectory: the stored times of unsampled frames, and so which
    of the decimal grids agreeing with the sampled and attested times at their
    precision the trajectory's own times select; the attested time-grid
    receipt and window edges are trusted as recorded from the trajectory.
    """
    report = receipt.get("resolved") or {}
    if receipt.get("request") != request or report.get("resolver") != RESOLVER:
        raise ValueError(f"{where} has no {RESOLVER} resolution of {describe(request)}; run mdscope execute")
    try:
        exact = DecimalGrid.from_receipt(report["grid"])
        attested = receipt["time_grid"]
        first, end, step = frames = report["frames"]
        storage = report["storage"]
        stored = attested["n_frames"]
        start, stop = (None if request[key] is None else Decimal(request[key]) for key in ("start", "stop"))
        last_region = exact.first_frame + exact.n_frames
        interval = exact.interval_ps
        valid = (_attested_time_grid(attested, storage) and type(first) is int and type(step) is int
                 and 1 <= exact.n_frames and (interval is None) == (exact.n_frames == 1)
                 and (interval is None or interval > 0) and step == _step(request, exact, where)
                 and first == exact.first_frame and 0 <= first < last_region <= stored
                 and _complete(report["boundary"], exact, attested, storage, frames, start, stop)
                 and (first > 0 or agrees(storage, [attested["first_ps"]], [float(exact.time(0))]))
                 and (last_region < stored or agrees(storage, [attested["last_ps"]], [float(exact.time(stored - 1))])))
        if valid:
            expected = _report(request, exact, (first, end, step), storage)
            expected[2]["boundary"] = report["boundary"]
    except (KeyError, TypeError, ValueError, ArithmeticError):
        valid = False
    if not valid or expected[2] != report or list(expected[1]) != list(receipt.get("sample_times") or ()):
        raise ValueError(f"{where}: the saved physical sampling resolution disagrees with its recorded exact grid, "
                         "its attested trajectory times or its requested window; it was altered or written by "
                         "another version. Remove its input receipt and run mdscope execute")
    return expected[0], expected[1]


def check_sampled_frames(frames, sample_times, ordinals, sources, times, where="Saved evidence"):
    """Hold sampled frames (ordinals, source indices, stored times) to a resolution's frames and sample times.

    Each source index is the resolved slice's at its ordinal, and each stored
    time is a value of the resolution's storage that agrees with its grid time
    at its own precision (``agrees``), as at resolution.
    """
    first, _, step = frames
    first_ps, interval, storage = sample_times
    ordinals = np.asarray(ordinals, dtype=np.int64)
    times = np.asarray(times, dtype=np.float64)
    if not np.array_equal(np.asarray(sources, dtype=np.int64), first + step * ordinals):
        raise ValueError(f"{where} source frames differ from the resolved physical sampling")
    recorded = first_ps + ordinals * interval
    off = ~_within(times, stored_precision(storage, times), recorded)
    if off.any():
        index = int(np.argmax(off))
        raise ValueError(f"{where} time {times[index]} ps of sample {int(ordinals[index])} is off the resolved "
                         f"physical sampling grid ({recorded[index]} ps)")
    if storage == "float32" and not is_single_precision(times):
        raise ValueError(f"{where} times are not the single-precision values its resolution records")


def sampled_frames_check(frames, sample_times, where="Saved evidence"):
    """``check_sampled_frames`` as a check of evidence frame-grid stripes (``core.evidence_io``)."""
    def check(rows):
        check_sampled_frames(frames, sample_times, rows["ordinal"], rows["source"], rows["time"], where)
    return check


def describe_resolution(receipt):
    """One replica's resolved physical sampling, as ``execute`` reports it."""
    grid, report = receipt["time_grid"], receipt["resolved"]
    start, stop, step = report["frames"]
    stored = report["stored_interval_ps"]
    sampled = report["sampled_interval_ps"]
    adjusted = [name for name in ("start", "stop") if report[f"{name}_adjusted"]]
    stop = "" if stop is None else stop
    return (f"{describe(receipt['request'])} → frames [{start}:{stop}:{step}], {report['n_sampled']} sampled from "
            f"{report['first_sampled_ps']:g} to {report['last_sampled_ps']:g} ps; stored {grid['n_frames']} frames "
            f"{grid['first_ps']:g}–{grid['last_ps']:g} ps every {'?' if stored is None else f'{stored:g}'} ps "
            f"({READS[grid['read']]}), sampled every {'—' if sampled is None else f'{sampled:g}'} ps"
            + (f"; requested {' and '.join(adjusted)} {'fall' if len(adjusted) > 1 else 'falls'} between stored "
               "frames" if adjusted else ""))
