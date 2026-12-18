"""Exercise the publication path with unequal designs and long system names."""

from itertools import combinations

import pytest

from mdscope.contracts.measurements import MeasurementKey
from mdscope.contracts.reporting import SYSTEM_PALETTE
from mdscope.reporting import profiles, render, spatial
from mdscope.reporting.production import publish_project
from mdscope.statistics.manifest import write_statistics
from tests.reporting.test_saved_profiles import record


@pytest.mark.parametrize("count", [1, 3, 6, 9])
def test_adaptive_publication(tmp_path, monkeypatch, count):
    colors = (*SYSTEM_PALETTE, "#563712")
    systems = [dict(system=str(i), label=f"Assembly {i} with modified composition", color=colors[i])
               for i in range(count)]
    rows = []
    for estimator, groups, units in [("radius_of_gyration", 3, "Å"), ("composition_enrichment", 10, "Fold")]:
        key = MeasurementKey(estimator, "independent_groups", "synthetic")
        for j in range(groups):
            group = (f"Selection {j}",)
            for i in range(count):
                rows.append(record(key, group, (), .2 + .1 * i, system=str(i), units=units))
            for i in range(count // 2):
                rows.append(record(key, group, (), .1 * (count - 1 - 2 * i),
                                   system=str(count - 1 - i), reference=str(i), units=units))
    profile = MeasurementKey("rmsf", "backbone", "synthetic")
    for position in range(1, 6):
        for i in range(count):
            rows.append(record(profile, ("A", f"A:ALA:{position}"), (position,),
                               .2 * position + .1 * i, system=str(i), units="Å"))
    stats, output = tmp_path / "statistics", tmp_path / "output"
    write_statistics(stats, rows)
    pages = []
    save = render.save_figure

    def check(fig, *args):
        paths = save(fig, *args)
        fig.canvas.draw()
        pages.append(args[0])
        legends = []
        for ax in fig.axes:
            if ax.get_legend():
                legends.append(ax.get_legend().get_window_extent())
            for labels in [ax.get_xticklabels(), ax.get_yticklabels()]:
                boxes = [label.get_window_extent() for label in labels if label.get_text()]
                assert all(not a.overlaps(b) for a, b in combinations(boxes, 2))
        assert all(not a.overlaps(b) for a, b in combinations(legends, 2))
        assert all(fig.bbox.contains(*point) for box in legends for point in box.get_points())
        return paths

    for module in (profiles, render, spatial):
        monkeypatch.setattr(module, "save_figure", check)
    decisions = publish_project({"publication": {"systems": systems, "formats": ["png", "svg"]}}, stats, output)
    assert all(item["status"] == "generated" for item in decisions)
    assert sum(name.startswith("scalar_") for name in pages) == 1
    assert any(name.startswith("saved_") for name in pages)
    assert any(name.startswith("profile_") for name in pages)
    assert (output / "records.jsonl").read_bytes() == (stats / "records.jsonl").read_bytes()


def test_automatic_scalar_batches_respect_scientific_boundaries():
    from mdscope.contracts.outputs import PhysicalWindow
    from mdscope.reporting.prepare import plan_figures

    key = MeasurementKey("radius_of_gyration", "core", "synthetic")
    inventory = {(key, (f"selection_{i}",), ()): {
        "units": "Å" if i != 5 else "nm",
        "windows": {("A", None): PhysicalWindow(0, 5 if i == 4 else 10)},
    } for i in range(6)}
    combined = list(plan_figures(inventory, ["A"], {}, "combined"))
    assert [len(plan.record_keys) for plan in combined] == [3, 1, 1, 1]
    separate = list(plan_figures(inventory, ["A"], {}, "separate"))
    assert [plan.record_keys for plan in separate] == [(key,) for key in inventory]
    assert len({plan.id for plan in combined}) == 4
