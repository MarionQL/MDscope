"""One receipt allowance for writing and reading input receipts, and the held grid resolution in saved inference.

``runner.RECEIPT_BYTES`` is the allowance under which ``read_receipt`` admits
a receipt (16 KiB plus 24 bytes per file byte). Execution refuses a grid
resolution that would not leave a replica's own metadata room under it before
anything is measured, and every receipt it would not admit again before that
replica is measured; so whatever execution writes, replay and saved-only
statistics read. The tests set the allowance at and around each boundary.
"""
import pytest

from mdscope.config import load_config, resolve_config
from mdscope.pipeline import grids, runner
from tests.pipeline.test_automatic_grid_workflow import (_refused, automatic_study, copy_of, digests, edit, receipt,
                                                         run)


@pytest.fixture(scope="module")
def pristine(tmp_path_factory):
    """An automatic study written but never executed."""
    return automatic_study(tmp_path_factory.mktemp("budget") / "study")


def at_the_resolution_boundary(patch, delta):
    """Set the receipt allowance, as the resolution is checked, to its boundary plus ``delta`` bytes."""
    written, seen = runner.written_bytes, []

    def measure(value):
        size = written(value)
        if set(value) == {"grids"}:
            seen.append(size)
            patch.setattr(runner, "RECEIPT_BYTES", runner.receipt_charge(size + runner.RECEIPT_REPLICA_BYTES) + delta)
        return size

    patch.setattr(runner, "written_bytes", measure)
    return seen


def test_a_resolution_at_the_receipt_allowance_is_executed_replayed_and_inferred(pristine, tmp_path, monkeypatch):
    config = copy_of(pristine, tmp_path)
    seen = at_the_resolution_boundary(monkeypatch, 0)
    assert run("execute", config) == 0
    allowance = runner.RECEIPT_BYTES
    assert allowance < 16 << 20 and len(seen) == 1
    # Every receipt written fits the allowance it is read under.
    sizes = [path.stat().st_size for path in (config.parent / "results/replicas").glob("*/*/inputs.json")]
    assert len(sizes) == 4 and max(runner.receipt_charge(size) for size in sizes) <= allowance
    # A replay reads every receipt again under the same allowance and finds every measurement complete.
    published = digests(config.parent)
    assert run("execute", config) == 0
    assert digests(config.parent) == published and len(seen) == 2 and seen[0] == seen[1]
    # Saved-only statistics admit them too.
    assert run("statistics", config, "--output", tmp_path / "statistics") == 0


def test_a_resolution_one_byte_over_the_receipt_allowance_is_refused_before_measurement(pristine, tmp_path,
                                                                                        monkeypatch, capsys):
    config = copy_of(pristine, tmp_path)
    at_the_resolution_boundary(monkeypatch, -1)
    _refused(capsys, ("execute", config), "The automatic grid resolution takes", config.parent / "results")
    capsys.readouterr()


def test_a_receipt_over_the_allowance_is_refused_before_its_replica_is_measured(pristine, tmp_path, monkeypatch,
                                                                               capsys):
    # With no room kept for a replica's own metadata, a resolution that fits alone passes, and the first receipt,
    # one byte over the allowance with that metadata, is refused before its replica is measured.
    config = copy_of(pristine, tmp_path)
    monkeypatch.setattr(runner, "RECEIPT_REPLICA_BYTES", 0)
    check, refused = runner.check_receipt, []

    def boundary(receipt, where):
        monkeypatch.setattr(runner, "RECEIPT_BYTES", runner.receipt_charge(runner.written_bytes(receipt)) - 1)
        refused.append(where)
        return check(receipt, where)

    monkeypatch.setattr(runner, "check_receipt", boundary)
    capsys.readouterr()
    assert run("execute", config) == 2
    assert "plain/r1: its input receipt would be" in capsys.readouterr().err
    assert refused == ["plain/r1"]
    assert not list((config.parent / "results/replicas").glob("*/*/inputs.json"))
    assert not list((config.parent / "results/replicas").glob("*/*/evidence"))


def test_the_reviewed_grid_size_is_refused_before_measurement(tmp_path, capsys):
    """Twelve automatic 1D densities of 0.01 Å on a 100 Å axis: 10 000 bins each fit one evidence row, but their
    edges in every receipt are over the receipt allowance."""
    runs = {f"fine{index}": {"population": "@heads", "bins": {"width": .01}} for index in range(12)}
    config = automatic_study(tmp_path / "study", {"density_1d": runs})
    _refused(capsys, ("execute", config), "The automatic grid resolution takes", config.parent / "results")
    # One such run's resolution fits its receipts (it is resolved and checked here without being measured).
    edit(config, lambda cfg: cfg["analyses"].update(distributions={"density_1d": {"fine0": runs["fine0"]}}))
    cfg = load_config(config)
    _, record, _ = grids.study_grids(cfg, config.parent, resolve_config(cfg))
    assert len(record["runs"]["distributions.density_1d.fine0"]["edges_A"][0]) == 10001
    assert runner.receipt_charge(runner.written_bytes({"grids": record}) + runner.RECEIPT_REPLICA_BYTES) <= (
        runner.RECEIPT_BYTES)


def _allowance(monkeypatch, total):
    """The process allowance that statistics and publish detect, fixed for the test."""
    from mdscope.core.resources import Allowance

    monkeypatch.setattr(Allowance, "detect", classmethod(lambda cls, *args, **kwargs: cls(total)))


def test_saved_inference_charges_the_held_resolution_to_its_allowance(pristine, tmp_path, monkeypatch, capsys):
    config = copy_of(pristine, tmp_path)
    assert run("execute", config) == 0
    held = grids.resolution_bytes(receipt(config, "plain/r1")["grids"])
    # An allowance the resolution alone would take is refused before any evidence is read; a configured
    # statistics.budget_bytes no longer changes it. The receipts are admitted first, within the same allowance,
    # so the resolution is charged as the whole allowance here.
    total = 64 << 20
    _allowance(monkeypatch, total)
    with monkeypatch.context() as patch:
        resolve, measure, admitted = grids.saved_resolution, grids.resolution_bytes, []

        def resolved(*args, **kwargs):  # the resolution, once its receipts are admitted, takes the whole allowance
            result = resolve(*args, **kwargs)
            admitted.append(True)
            return result

        patch.setattr(grids, "saved_resolution", resolved)
        patch.setattr(grids, "resolution_bytes", lambda record: total if admitted else measure(record))
        edit(config, lambda cfg: cfg["statistics"].update(budget_bytes=1 << 30))
        _refused(capsys, ("statistics", config, "--output", tmp_path / "refused"),
                 f"is charged {total} bytes, which leaves nothing of the memory allowance", tmp_path / "refused")
    # Otherwise every inference has the allowance less the held resolution.
    budget = 64 << 20
    _allowance(monkeypatch, budget + held)
    from mdscope.pipeline import runner as module

    sources, budgets = module.saved_sources, []
    monkeypatch.setattr(module, "saved_sources", lambda *a, budget_bytes, **k: budgets.append(budget_bytes)
                        or sources(*a, budget_bytes=budget_bytes, **k))
    assert run("statistics", config, "--output", tmp_path / "statistics") == 0
    assert budgets and set(budgets) == {budget}


def test_saved_grid_receipts_are_admitted_within_the_statistics_allowance(pristine, tmp_path, monkeypatch, capsys):
    """Each receipt is admitted against what the kept grid metadata leaves of the allowance, before it is read."""
    config = copy_of(pristine, tmp_path)
    assert run("execute", config) == 0
    roots = {label: config.parent / "results/replicas" / label for label in ("plain/r1", "plain/r2")}
    charges = {label: runner.receipt_read_bytes(root) for label, root in roots.items()}
    decoded = []
    read = runner.read_receipt
    monkeypatch.setattr(runner, "read_receipt", lambda root, **kw: decoded.append(root) or read(root, **kw))
    # One byte short of the first receipt: refused before it is decoded, and before any evidence is read.
    _allowance(monkeypatch, charges["plain/r1"] - 1)
    _refused(capsys, ("statistics", config, "--output", tmp_path / "refused"),
             f"plain/r1/inputs.json needs {charges['plain/r1']:,} bytes of memory to be read, but "
             f"{charges['plain/r1'] - 1:,} are available", tmp_path / "refused")
    assert decoded == [roots["plain/r1"]]
    # Room for any one receipt alone, but not beside the metadata kept from the first: refused at the second.
    decoded.clear()
    _allowance(monkeypatch, max(charges.values()))
    _refused(capsys, ("statistics", config, "--output", tmp_path / "refused"),
             "plain/r2/inputs.json needs", tmp_path / "refused")
    assert decoded == [roots["plain/r1"], roots["plain/r2"]]
    # The same receipts are admitted, and inferred, under a sufficient allowance.
    _allowance(monkeypatch, 64 << 20)
    assert run("statistics", config, "--output", tmp_path / "statistics") == 0
