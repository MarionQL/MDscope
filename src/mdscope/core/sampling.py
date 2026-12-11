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
(``TIMESTAMPED_FORMATS``), strictly increasing times and a regular spacing
across the sampled window; anything else is refused, never rounded or
interpolated. Frame-index sampling stays available for such input. Times
are compared within ``tolerance_ps``: 2⁻²⁰ of the largest timestamp
magnitude (8 single-precision units, the resolution XTC/TRR times are
stored at) and at least 10⁻⁶ ps.

The resolution is a frame slice ``(start, stop, step)`` streamed by the
unchanged frame path, plus the expected time of every sampled frame, which
streaming checks against each frame it reads. Reading the timestamps decodes
every stored frame once (no analysis); the result is kept in the replica
receipt with the attested trajectory identity, so a replay of unchanged
inputs does not read the trajectory again. Topology-only binding never
resolves physical sampling.
"""
from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal
from hashlib import sha256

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


def tolerance_ps(times):
    """Comparison tolerance of physical times: 2⁻²⁰ of the largest magnitude, at least 10⁻⁶ ps."""
    largest = float(np.max(np.abs(times))) if len(times) else 0.
    return max(1e-6, largest * 2. ** -20)


@dataclass(frozen=True)
class TimeGrid:
    """The stored timestamps of one trajectory, in ps."""

    format: str
    times: np.ndarray

    def receipt(self):
        times = np.ascontiguousarray(self.times, dtype="<f8")
        return {"format": self.format, "n_frames": int(len(times)),
                "first_ps": float(times[0]) if len(times) else None,
                "last_ps": float(times[-1]) if len(times) else None,
                "times_sha256": sha256(times.tobytes()).hexdigest()}


def time_grid(universe):
    """Read every stored timestamp of ``universe``'s trajectory once, refusing a format without them."""
    reader = universe.trajectory
    formats = getattr(type(reader), "format", None)
    formats = {formats} if isinstance(formats, str) else set(formats or ())
    found = sorted(formats & TIMESTAMPED_FORMATS)
    if not found:
        raise ValueError(f"{type(reader).__name__} files store no per-frame timestamps (times would be frame × dt); "
                         "physical-time sampling needs XTC, TRR, TNG, NetCDF or H5MD trajectories. Use "
                         "frames.unit: frame for this input")
    times = np.fromiter((float(ts.time) for ts in reader), dtype=np.float64, count=len(reader))
    reader.rewind()
    return TimeGrid(found[0], times)


def resolve(request, grid, where="trajectory"):
    """Resolve a physical request on one trajectory's timestamps to an exact frame slice.

    Returns ``(frames, sample_times, report)``: the slice ``(start, stop,
    step)``, the expected sampled times ``(first_ps, interval_ps,
    tolerance_ps)`` streaming checks, and the receipt report of the
    resolution.
    """
    times = grid.times
    if not len(times):
        raise ValueError(f"{where} has no frames")
    if not np.isfinite(times).all():
        raise ValueError(f"{where} stores non-finite timestamps; use frames.unit: frame")
    tol = tolerance_ps(times)
    steps = np.diff(times)
    if (steps <= tol).any():
        index = int(np.argmax(steps <= tol))
        raise ValueError(f"{where} timestamps are not strictly increasing at frame {index + 1} "
                         f"({times[index]:g} → {times[index + 1]:g} ps); use frames.unit: frame")
    start = None if request["start"] is None else float(request["start"])
    stop = None if request["stop"] is None else float(request["stop"])
    stride = None if request["stride"] is None else float(request["stride"])
    first = 0 if start is None else int(np.searchsorted(times, start - tol, side="left"))
    end = len(times) if stop is None else int(np.searchsorted(times, stop - tol, side="left"))
    if first >= end:
        raise ValueError(f"{where}: no stored frame lies in the requested window "
                         f"[{request['start'] or 'first frame'}, {request['stop'] or 'end'}) ps "
                         f"(timestamps {times[0]:g} to {times[-1]:g} ps)")
    window = times[first:end]
    if len(window) > 1:
        interval = (window[-1] - window[0]) / (len(window) - 1)
        deviation = np.abs(window - (window[0] + np.arange(len(window)) * interval))
        if deviation.max() > tol:
            frame = first + int(np.argmax(deviation))
            raise ValueError(f"{where} timestamps are irregular in the sampled window (frame {frame} at "
                             f"{times[frame]:g} ps is off the {interval:g} ps grid); a physical stride cannot "
                             "be represented as a frame slice. Use frames.unit: frame")
    else:
        interval = None
    if stride is None:
        step = 1
    elif interval is None:
        raise ValueError(f"{where}: one stored frame lies in the window, so its stored interval (and the "
                         f"{request['stride']} ps stride) cannot be resolved")
    else:
        step = round(stride / interval)
        if step < 1 or abs(step * interval - stride) > tol:
            raise ValueError(f"{where}: stride {request['stride']} ps is not a positive whole number of the "
                             f"stored {interval:g} ps frame interval; choose a multiple of it")
    sampled = range(first, end, step)
    last = sampled[-1]
    selected = None if interval is None else interval * step
    # Through the end is written as the frame slice writes it, so the same frames have one source identity.
    frames = (first, None if stop is None else end, step)
    report = {"frames": list(frames), "n_sampled": len(sampled),
              "first_sampled_ps": float(times[first]), "last_sampled_ps": float(times[last]),
              "stored_interval_ps": None if interval is None else float(interval),
              "sampled_interval_ps": None if selected is None else float(selected),
              "start_adjusted": start is not None and abs(times[first] - start) > tol,
              "stop_adjusted": stop is not None and abs(times[last] + (selected or 0.) - stop) > tol,
              "tolerance_ps": tol}
    return frames, (float(times[first]), 0. if selected is None else float(selected), tol), report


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
            f"{grid['first_ps']:g}–{grid['last_ps']:g} ps every {'?' if stored is None else f'{stored:g}'} ps, "
            f"sampled every {'—' if sampled is None else f'{sampled:g}'} ps"
            + (f"; requested {' and '.join(adjusted)} {'fall' if len(adjusted) > 1 else 'falls'} between stored "
               "frames" if adjusted else ""))
