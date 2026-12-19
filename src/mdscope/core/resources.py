"""The process memory allowance: detected at run time, sized once, shared by every live observer.

MDscope bounds memory by algorithm design: frames stream in chunks, neighbor
searches proceed in candidate-bounded batches, and evidence is written and
read in stripes. What those designs need is one number, the bytes this
process may use for its own large allocations, from which batch and flush
sizes follow. ``Allowance.detect`` resolves it where the work runs (a
compute node, never a login node resolving YAML):

* the smallest reliably detected constraint: a cgroup memory limit (v2
  ``memory.max`` up the process's hierarchy, or v1
  ``memory.limit_in_bytes``), a Slurm job's ``SLURM_MEM_PER_NODE`` or
  ``SLURM_MEM_PER_CPU × SLURM_CPUS_ON_NODE``, the ``RLIMIT_AS`` and
  ``RLIMIT_DATA`` process limits, and the memory the operating system reports
  available (Linux ``MemAvailable``; otherwise physical memory);
* an explicit top-level ``memory`` setting replaces the available-memory
  estimate, never a hard limit (cgroup, Slurm, process limits): a setting
  above one is reduced to it, and the reason says so;
* from that limit the process's resident memory at detection (the
  topology, the open trajectory, the interpreter) is subtracted, and half
  of the rest is the allowance. The other half is headroom for what no
  estimate sees: native-library buffers, allocator fragmentation and
  temporaries of the batch in flight.

The allowance is one budget for the whole process, not one per observer.
The persistent structures of every live observer are reserved from it
(``reserve``); one computational batch runs at a time and may use whatever
is not held (``batch``). Each producer claims the indivisible unit of its
batch (``require_batch``); half of what neither the reservations nor the
largest such unit need bounds the evidence rows that all observers retain
together until they are flushed (``retained``). Divisible work (candidate
chunks, tiles, blocks) is sized when it runs from half of what the rows and
tables leave (``scratch``); what a frame's reductions accumulate as it
arrives is checked against the other half (``spare``). A unit of work that cannot be divided
(one frame's rows, one table of eligible groups, one atom's candidates) and
does not fit is refused before allocation with ``MemoryLimitError``, naming
what it needs, the allowance and its source. The allowance never enters a
scientific identity, a checkpoint header or evidence: a stream interrupted
on one node resumes on another with a different allowance.

Unsupported environments: without ``/proc`` (macOS) available memory is
physical memory and resident memory is the peak reported by ``getrusage``;
without cgroups or Slurm only process limits and physical memory apply.
Other schedulers that enforce limits through cgroups (PBS, LSF, Kubernetes)
are covered by the cgroup reading; one that enforces a limit it does not
publish needs the explicit ``memory`` setting.
"""
from __future__ import annotations

from dataclasses import dataclass
import os
from pathlib import Path
import re

GiB = 1 << 30
# cgroup v1 reports "no limit" as a page-rounded maximum signed integer.
_UNLIMITED = 1 << 60
_SIZE = re.compile(r"\s*(\d+(?:\.\d+)?)\s*([KMGT]?)(i?)B?\s*", re.IGNORECASE)


class MemoryLimitError(ValueError):
    """An indivisible unit of work needs more memory than the process allowance."""


def parse_size(value):
    """Bytes from an integer or a size such as ``"32GiB"``, ``"32G"`` or ``"500 MB"`` (binary units throughout)."""
    if type(value) is int:
        size = value
    elif isinstance(value, str) and (match := _SIZE.fullmatch(value)):
        number, unit, _ = match.groups()
        size = int(float(number) * (1 << (10 * " KMGT".index(unit.upper() or " "))))
    else:
        raise ValueError(f"memory must be a byte count or a size such as 32GiB; got {value!r}")
    if size < 1:
        raise ValueError(f"memory must be positive; got {value!r}")
    return size


def _read_int(path):
    try:
        text = Path(path).read_text().strip()
    except OSError:
        return None
    return int(text) if text.isdigit() else None


def _v2_limits(root, path):
    """``memory.max`` of a v2 cgroup and of each ancestor up to ``root``."""
    node = root / path.lstrip("/")
    limits = [_read_int(node / "memory.max")]
    while node != root and root in node.parents:
        node = node.parent
        limits.append(_read_int(node / "memory.max"))
    return limits


def _cgroup_limit(proc=Path("/proc/self"), root=Path("/sys/fs/cgroup")):
    """The tightest cgroup memory limit over this process's hierarchy, or ``None``."""
    try:
        lines = (proc / "cgroup").read_text().splitlines()
    except OSError:
        return None
    limits = []
    for line in lines:
        _, controllers, path = line.split(":", 2)
        if controllers == "":  # v2 unified hierarchy: every ancestor may set memory.max
            limits.extend(_v2_limits(root, path))
        elif "memory" in controllers.split(","):  # v1 memory controller
            limits.append(_read_int(root / "memory" / path.lstrip("/") / "memory.limit_in_bytes"))
    limits = [limit for limit in limits if limit is not None and 0 < limit < _UNLIMITED]
    return min(limits, default=None)


def _slurm_limit(environ):
    """The job's memory on this node from Slurm's output variables (MB), or ``None`` outside a job."""
    if "SLURM_JOB_ID" not in environ:
        return None
    try:
        if environ.get("SLURM_MEM_PER_NODE"):
            return int(environ["SLURM_MEM_PER_NODE"]) << 20
        if environ.get("SLURM_MEM_PER_CPU") and environ.get("SLURM_CPUS_ON_NODE"):
            return int(environ["SLURM_MEM_PER_CPU"]) * int(environ["SLURM_CPUS_ON_NODE"]) << 20
    except ValueError:
        return None
    return None


def _process_limit():
    try:
        import resource
    except ImportError:
        return None
    limits = []
    for name in ("RLIMIT_AS", "RLIMIT_DATA"):
        if hasattr(resource, name):
            soft, _ = resource.getrlimit(getattr(resource, name))
            if soft != resource.RLIM_INFINITY and soft > 0:
                limits.append(soft)
    return min(limits, default=None)


def _available(meminfo=Path("/proc/meminfo")):
    """Memory the operating system reports available, else physical memory, else ``None``."""
    try:
        for line in meminfo.read_text().splitlines():
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) << 10
    except (OSError, ValueError, IndexError):
        pass
    try:
        return os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")
    except (AttributeError, OSError, ValueError):
        return None


def _resident(statm=Path("/proc/self/statm")):
    """This process's resident bytes now (Linux), else its peak resident bytes, else 0."""
    try:
        return int(statm.read_text().split()[1]) * os.sysconf("SC_PAGE_SIZE")
    except (OSError, ValueError, IndexError, AttributeError):
        pass
    try:
        import resource
        import sys

        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return peak if sys.platform == "darwin" else peak << 10
    except (ImportError, OSError):
        return 0


def _bytes(n):
    return (f"{n / GiB:.2f} GiB" if n >= GiB else f"{n / (1 << 20):.1f} MiB" if n >= 1 << 20
            else f"{n / 1024:.1f} KiB")


# Transient scratch beyond this buys no speed (a 33,468-atom contact frame
# ran faster in 40 MiB candidate batches than in 1.6 GiB ones), so a large
# allowance is not spent on it.
SCRATCH_CAP = 64 << 20


@dataclass
class Allowance:
    """One process's memory allowance and the persistent structures reserved from it.

    ``total`` is the bytes MDscope may use for its own sized allocations;
    ``source`` says where the limit came from. Construct one with ``detect``
    for real work, or directly with an explicit total (tests, benchmarks).
    """

    total: int
    source: str = "explicit allowance"
    reserved: int = 0
    # The largest single batch any producer has claimed, and the bytes of rows the stream retains.
    needed: int = 0
    held: int = 0

    @classmethod
    def detect(cls, setting=None, *, environ=None, cgroup=None, process=None, available=None, resident=None):
        """Resolve the allowance now from the tightest detected constraint and the optional ``memory`` setting.

        The keyword arguments replace one detection each (for tests).
        """
        environ = os.environ if environ is None else environ
        hard = [(cgroup if cgroup is not None else _cgroup_limit(), "cgroup memory limit"),
                (_slurm_limit(environ), "Slurm job memory"),
                (process if process is not None else _process_limit(), "process limit")]
        hard = [(limit, name) for limit, name in hard if limit]
        if setting is not None:
            soft = (parse_size(setting), "configured memory")
        else:
            soft = (available if available is not None else _available(), "available memory")
        candidates = hard + [soft] if soft[0] else hard
        if not candidates:
            raise MemoryLimitError("No memory limit could be detected on this platform; set the top-level memory "
                                   "option (for example memory: 8GiB)")
        limit, name = min(candidates)
        if setting is not None and name != "configured memory":
            name = f"{name}, below the configured memory {_bytes(soft[0])}"
        used = _resident() if resident is None else resident
        total = max(0, limit - used) // 2
        return cls(total, f"half of the {_bytes(limit)} {name} less {_bytes(used)} already resident")

    def describe(self):
        return f"{_bytes(self.total)} ({self.source})"

    @property
    def batch(self):
        """Bytes one computational batch may use now: whatever reserved tables and retained rows do not hold.

        Batches run one at a time, so an indivisible one may use all of it.
        """
        return max(0, self.total - self.reserved - self.held)

    @property
    def retained(self):
        """Bytes for evidence rows retained by every live observer together until a flush.

        Half of what neither the reserved tables nor the largest indivisible
        batch claimed need, so that batch always fits beside the rows.
        """
        return max(0, self.total - self.reserved - self.needed) // 2

    @property
    def spare(self):
        """Bytes a frame's reductions may accumulate as it arrives (observed pair identities, joins, rows).

        Half of what the reserved tables, the retained rows and the largest
        claimed batch leave; ``scratch`` takes at most the other half, so the
        two together never exceed ``batch``.
        """
        return max(0, self.total - self.reserved - self.held - self.needed) // 2

    def scratch(self, fixed=0):
        """Bytes a divisible batch (candidate chunks, tiles, blocks) may take now beside ``fixed`` indivisible bytes.

        Half of what is free, at most ``SCRATCH_CAP``: batching finer costs
        little, and the other half is ``spare``. Producers claim only their
        indivisible unit with ``require_batch`` and size their chunks from
        this when they run, so chunks never crowd out the retained rows.
        """
        return max(0, min(SCRATCH_CAP, (self.batch - fixed) // 2))

    def refuse(self, what, needed, remedy):
        raise MemoryLimitError(f"{what} needs {_bytes(needed)}, more than this process can hold within its memory "
                               f"allowance of {self.describe()}. {remedy}")

    def require_batch(self, what, needed, remedy):
        """Claim one indivisible batch, refusing it if it cannot fit ``batch``.

        A producer claims the smallest unit it cannot divide (one atom's
        candidates, one frame's tables, one construction phase), so the
        retained rows always leave room for it.
        """
        if needed > self.batch:
            held = self.reserved + self.held
            self.refuse(f"{what} (with {_bytes(held)} already held by the measurements)" if held else what,
                        needed, remedy)
        self.needed = max(self.needed, needed)

    def reserve(self, what, nbytes, remedy):
        """Reserve a structure kept for the whole stream, refusing before it is built if it cannot fit."""
        if self.reserved + nbytes > self.total - max(self.needed, self.held):
            self.refuse(f"{what} (with {_bytes(self.reserved)} already held by the other measurements)",
                        self.reserved + nbytes, remedy)
        self.reserved += nbytes


def flush_frames(allowance, frame_bytes, chunk_frames, what="One frame of retained evidence"):
    """Frames whose rows, ``frame_bytes`` each over every sized observer, fit ``retained``; at most ``chunk_frames``.

    The rows they occupy are then held, so ``batch`` is what is left beside them.
    """
    if frame_bytes <= 0:
        return chunk_frames
    frames = allowance.retained // frame_bytes
    if frames < 1:
        allowance.refuse(f"{what} for all live measurements", frame_bytes,
                         "Run with more memory or measure fewer wide group axes at once.")
    frames = min(chunk_frames, frames)
    # The rows the stream will hold: per-frame work checked from now on fits beside them.
    allowance.held = frames * frame_bytes
    return frames


def available_bytes(remaining):
    """Detect once at a standalone entry point, or honor the caller's remaining allowance."""
    return Allowance.detect().total if remaining is None else remaining
