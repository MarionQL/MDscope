"""Run-time memory detection: the tightest detected constraint, explicit settings and refusals (#411)."""
import pytest

from mdscope.config import check_document
from mdscope.core import resources
from mdscope.core.resources import Allowance, MemoryLimitError, flush_frames, parse_size

GiB = 1 << 30


@pytest.mark.parametrize("value, size", [(4096, 4096), ("32GiB", 32 * GiB), ("32G", 32 * GiB), ("500 MB", 500 << 20),
                                         ("1.5GiB", 3 * GiB // 2), ("64k", 64 << 10), ("2048", 2048)])
def test_sizes_are_bytes_or_binary_units(value, size):
    assert parse_size(value) == size


@pytest.mark.parametrize("value", [0, -1, "lots", "32 GiB extra", 1.5, None, True])
def test_invalid_sizes_are_refused(value):
    with pytest.raises(ValueError, match="memory must be"):
        parse_size(value)


def _cgroup(tmp_path, lines, limits):
    proc, root = tmp_path / "proc", tmp_path / "cgroup"
    proc.mkdir()
    (proc / "cgroup").write_text("\n".join(lines) + "\n")
    for path, value in limits.items():
        (root / path).mkdir(parents=True, exist_ok=True)
        name = "memory.limit_in_bytes" if path.startswith("memory") else "memory.max"
        (root / path / name).write_text(f"{value}\n")
    return resources._cgroup_limit(proc, root)


def test_cgroup_v2_takes_the_tightest_limit_up_the_hierarchy(tmp_path):
    # A Slurm step inside a job: the job's 8 GiB limit binds even though the step sets none.
    limit = _cgroup(tmp_path, ["0::/slurm/job_1/step_0"],
                    {"slurm": "max", "slurm/job_1": 8 * GiB, "slurm/job_1/step_0": "max"})
    assert limit == 8 * GiB


def test_cgroup_v1_memory_controller_and_unlimited_values(tmp_path):
    assert _cgroup(tmp_path, ["5:cpu,cpuacct:/job", "4:memory:/job"], {"memory/job": 3 * GiB}) == 3 * GiB
    unlimited = tmp_path / "unlimited"
    unlimited.mkdir()
    assert _cgroup(unlimited, ["4:memory:/"], {"memory": 9223372036854771712}) is None
    assert resources._cgroup_limit(tmp_path / "absent", tmp_path) is None


def test_slurm_memory_per_node_or_per_cpu():
    assert resources._slurm_limit({}) is None
    assert resources._slurm_limit({"SLURM_JOB_ID": "1", "SLURM_MEM_PER_NODE": "16000"}) == 16000 << 20
    assert resources._slurm_limit({"SLURM_JOB_ID": "1", "SLURM_MEM_PER_CPU": "2000",
                                   "SLURM_CPUS_ON_NODE": "4"}) == 8000 << 20
    assert resources._slurm_limit({"SLURM_JOB_ID": "1"}) is None


def _detect(setting=None, **constraints):
    defaults = {"environ": {}, "cgroup": 0, "process": 0, "available": 64 * GiB, "resident": 2 * GiB}
    return Allowance.detect(setting, **{**defaults, **constraints})


def test_the_tightest_constraint_wins_and_resident_memory_is_subtracted():
    assert _detect().total == (64 - 2) * GiB // 2
    allowance = _detect(cgroup=16 * GiB, environ={"SLURM_JOB_ID": "1", "SLURM_MEM_PER_NODE": str(12 << 10)})
    assert allowance.total == (12 - 2) * GiB // 2 and "Slurm job memory" in allowance.source
    assert _detect(process=6 * GiB).total == (6 - 2) * GiB // 2


def test_an_explicit_setting_replaces_available_memory_but_never_exceeds_a_hard_limit():
    # Above what is available now (the operator knows the node), it is used as given.
    assert _detect("96GiB").total == (96 - 2) * GiB // 2
    # Above a detected cgroup or Slurm limit, it is reduced to that limit, and the reason says so.
    allowance = _detect("96GiB", cgroup=16 * GiB)
    assert allowance.total == (16 - 2) * GiB // 2
    assert "cgroup memory limit, below the configured memory 96.00 GiB" in allowance.describe()
    assert _detect("8GiB", cgroup=16 * GiB).total == (8 - 2) * GiB // 2


def test_no_detectable_limit_needs_an_explicit_setting(monkeypatch):
    with pytest.raises(MemoryLimitError, match="set the top-level memory option"):
        _detect(available=0)
    assert _detect("4GiB", available=0).total == GiB


def test_detection_on_this_machine_is_positive():
    allowance = Allowance.detect()
    assert allowance.total > 0 and allowance.source


def test_reservations_and_retained_rows_share_one_allowance():
    allowance = Allowance(1 << 20)
    assert allowance.batch == 1 << 18 and allowance.retained == 3 << 18
    allowance.reserve("first", 1 << 19, "remedy")
    assert allowance.retained == 1 << 18
    with pytest.raises(MemoryLimitError, match=r"second \(with 512.0 KiB already held by the other measurements\)"):
        allowance.reserve("second", (1 << 18) + 1, "remedy")
    assert flush_frames(allowance, 1 << 16, 100) == 4 and flush_frames(allowance, 1 << 16, 3) == 3
    with pytest.raises(MemoryLimitError, match="One frame of retained evidence for all live measurements"):
        flush_frames(allowance, (1 << 18) + 1, 100)


def test_memory_is_one_optional_top_level_setting():
    document = {"systems": {"s": {"topology": "t.pdb", "replicas": {"r": {"trajectory": "t.xtc"}}}}}
    for value in ("32GiB", 8 << 30, None):
        check_document({**document, "memory": value})
    with pytest.raises(ValueError, match="memory must be a byte count or a size such as 32GiB"):
        check_document({**document, "memory": "plenty"})
