"""An over-budget figure is skipped, never the publication; integrity failures stay fatal (#406, owner-approved)."""
import json

import pytest

from mdscope.contracts.measurements import MeasurementKey
from mdscope.core.provenance import file_digest
from mdscope.errors import ResourceRefusal
from mdscope.reporting import production
from mdscope.reporting.production import publish_project
from mdscope.statistics.manifest import write_statistics
from tests.reporting.test_saved_profiles import A, B, config, figure, record

SMALL = MeasurementKey("density_2d", "small_grid", "grid")
LARGE = MeasurementKey("density_2d", "large_grid", "grid")
BUDGET = 50 << 20  # Admits the 3 × 3 grid's page, not the 30 × 30 grid's.


@pytest.fixture
def statistics(tmp_path):
    root = tmp_path / "statistics"
    write_statistics(root, [*(record(SMALL, ("water",), (float(i), float(j)), .5 + i, system=system, units="nm⁻²")
                              for i in range(3) for j in range(3) for system in (A, B)),
                            *(record(LARGE, ("water",), (float(i), float(j)), 1., system=system, units="nm⁻²")
                              for i in range(30) for j in range(30) for system in (A, B))])
    return root


def digests(root):
    return {path.name: file_digest(path) for path in sorted(root.iterdir())}


def publication():
    return config(figure(SMALL, "profile"), figure(LARGE, "profile"))


def test_an_over_budget_figure_is_skipped_beside_the_figures_that_fit(statistics, tmp_path, monkeypatch):
    from mdscope.reporting import layout, prepare

    # Charge map cells as artists, so the 30 × 30 grid is over the allowance that admits the 3 × 3 grid.
    monkeypatch.setattr(prepare, "MAP_CELL_BYTES", layout.ARTIST_BYTES)
    before = digests(statistics)
    decisions = publish_project(publication(), statistics, tmp_path / "first", budget_bytes=BUDGET)
    status = {item["measurement"]["run_id"]: item for item in decisions}
    assert status["small_grid"]["status"] == "generated" and status["small_grid"]["artifacts"]
    assert status["large_grid"]["status"] == "skipped"
    assert status["large_grid"]["reason"].startswith("Over the memory allowance: A rendered panel's artists "
                                                    "need ")
    # The exact numerical export is complete and the source statistics are untouched.
    assert (tmp_path / "first/records.jsonl").read_bytes() == (statistics / "records.jsonl").read_bytes()
    assert digests(statistics) == before
    receipt = json.loads((tmp_path / "first/manifest.json").read_text())
    assert receipt["decisions"] == json.loads(json.dumps(list(decisions)))
    assert set(receipt["artifacts"]) == {"records.jsonl", *status["small_grid"]["artifacts"]}
    assert sorted(path.name for path in (tmp_path / "first").iterdir()) == sorted(
        {"manifest.json", *receipt["artifacts"]})
    skipped = [entry for entry in receipt["figures"] if "skipped_reason" in entry]
    assert len(skipped) == 1 and skipped[0]["artifacts"] == []
    assert skipped[0]["warning"] == {"code": "figure_resource_limit", "message": skipped[0]["skipped_reason"],
                                     "context": {"stage": "publish", "figure": skipped[0]["plan"]["id"]}}
    # The same inputs give the same dispositions and the same bytes.
    publish_project(publication(), statistics, tmp_path / "second", budget_bytes=BUDGET)
    assert digests(tmp_path / "first") == digests(tmp_path / "second")


def test_pages_drawn_before_a_figure_is_refused_are_removed(statistics, tmp_path, monkeypatch):
    render = production.render_spatial

    def partial(data, *args, destination, **kwargs):
        paths = render(data, *args, destination=destination, **kwargs)
        if "large_grid" in json.dumps(str(data.plan)):
            raise ResourceRefusal("Second page exceeds the presentation budget")
        return paths

    monkeypatch.setattr(production, "render_spatial", partial)
    decisions = publish_project(publication(), statistics, tmp_path / "out", budget_bytes=1 << 30)
    status = {item["measurement"]["run_id"]: item for item in decisions}
    assert status["large_grid"]["status"] == "skipped" and "Second page" in status["large_grid"]["reason"]
    receipt = json.loads((tmp_path / "out/manifest.json").read_text())
    assert sorted(path.name for path in (tmp_path / "out").iterdir()) == sorted(
        {"manifest.json", *receipt["artifacts"]})
    assert not any("large_grid" in name for name in receipt["artifacts"])


@pytest.mark.parametrize("failure", [
    ValueError("Saved statistical record digest differs from receipt"),  # integrity
    ValueError("Saved panel exceeds the numerical budget"),  # a plain ValueError is never taken as a budget skip
])
def test_any_other_refusal_publishes_nothing(statistics, tmp_path, monkeypatch, failure):
    prepare = production.prepare_saved_figure

    def fail_large(plan, *args, **kwargs):
        if plan.measurement == LARGE:
            raise failure
        return prepare(plan, *args, **kwargs)

    monkeypatch.setattr(production, "prepare_saved_figure", fail_large)
    with pytest.raises(ValueError, match=str(failure)) as raised:
        publish_project(publication(), statistics, tmp_path / "out", budget_bytes=1 << 30)
    assert not isinstance(raised.value, ResourceRefusal)
    assert not (tmp_path / "out").exists() and not list(tmp_path.glob(".publication-*"))


def test_skipped_figures_are_reported_on_the_command_line():
    from mdscope.reporting.selection import describe_dispositions

    (line,) = describe_dispositions([{"status": "generated", "path": "runs.a", "composition": "profile",
                                      "artifacts": ["a.svg"], "skipped_figures": ["A page need 9 bytes"]}])
    assert line.endswith("a.svg; skipped: A page need 9 bytes")
