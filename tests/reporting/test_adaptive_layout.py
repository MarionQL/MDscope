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


def test_dense_contrasts_split_without_losing_observations(tmp_path, monkeypatch):
    from mdscope.core.resources import Allowance

    key = MeasurementKey("normalized_coordination_count", "oligomer_lipid", "synthetic")
    systems = [dict(system=str(i), color=SYSTEM_PALETTE[i]) for i in range(6)]
    rows = []
    for lipid in ("CHL1", "GM1", "POPC"):
        group = ("union", lipid)
        rows.extend(record(key, group, (), i + 1., system=str(i)) for i in range(6))
        rows.extend(record(key, group, (), float(j - i), system=str(j), reference=str(i))
                    for i, j in combinations(range(6), 2))
    stats = tmp_path / "statistics"
    write_statistics(stats, rows)
    cfg = {"publication": {"systems": systems, "formats": ["svg"]}}
    save = render.save_figure
    observed = []

    def count(fig, *args):
        observed.append(sum(len(ax.collections) for ax in fig.axes))
        return save(fig, *args)

    monkeypatch.setattr(render, "save_figure", count)
    for mib, expected in [(256, [63]), (64, [21, 21, 21])]:
        monkeypatch.setattr(Allowance, "detect", lambda: Allowance(mib << 20))
        output = tmp_path / str(mib)
        decision, = publish_project(cfg, stats, output)
        assert decision["status"] == "generated"
        assert observed == expected
        assert (output / "records.jsonl").read_bytes() == (stats / "records.jsonl").read_bytes()
        observed.clear()


def test_named_scalar_composition_is_skipped_not_split_under_memory_pressure(tmp_path, monkeypatch):
    """The 64 MiB allowance that splits the automatic group above cannot regroup a named composition."""
    from dataclasses import asdict

    from mdscope.core.resources import Allowance

    key = MeasurementKey("normalized_coordination_count", "oligomer_lipid", "synthetic")
    systems = [dict(system=str(i), color=SYSTEM_PALETTE[i]) for i in range(6)]
    rows = []
    for lipid in ("CHL1", "GM1", "POPC"):
        group = ("union", lipid)
        rows.extend(record(key, group, (), i + 1., system=str(i)) for i in range(6))
        rows.extend(record(key, group, (), float(j - i), system=str(j), reference=str(i))
                    for i, j in combinations(range(6), 2))
    stats = tmp_path / "statistics"
    write_statistics(stats, rows)
    members = [{"measurement": asdict(key), "group": ["union", lipid], "coordinate": []}
               for lipid in ("CHL1", "GM1", "POPC")]
    cfg = {"publication": {"systems": systems, "formats": ["svg"], "compositions": {"lipids": members}}}
    for mib, drawn in [(256, True), (64, False)]:
        monkeypatch.setattr(Allowance, "detect", lambda: Allowance(mib << 20))
        output = tmp_path / str(mib)
        decision, = publish_project(cfg, stats, output)
        names = sorted(path.name for path in output.rglob("*.svg"))
        if drawn:
            assert decision["status"] == "generated" and names == ["combined_lipids.svg"]
        else:
            # Reported, never regrouped into pages the composition did not name.
            assert decision["status"] == "skipped" and "memory allowance" in decision["reason"]
            assert names == []
        assert (output / "records.jsonl").read_bytes() == (stats / "records.jsonl").read_bytes()


def test_category_pages_shrink_to_fit_the_remaining_memory(tmp_path, monkeypatch):
    key = MeasurementKey("composition_enrichment", "shell", "synthetic")
    systems = [dict(system=str(i), color=SYSTEM_PALETTE[i]) for i in range(3)]
    rows = [record(key, (f"Long experimental category name for selected sites on the second domain {j}",),
                   (), float(i), system=str(i), units="Fold") for j in range(10) for i in range(3)]
    stats = tmp_path / "statistics"
    write_statistics(stats, rows)
    labels = []
    save = spatial.save_figure

    def check(fig, *args):
        paths = save(fig, *args)
        fig.canvas.draw()
        ticks = fig.axes[0].get_yticklabels()
        labels.extend(t.get_text().replace("\n", " ") for t in ticks)
        assert all(not a.get_window_extent().overlaps(b.get_window_extent()) for a, b in combinations(ticks, 2))
        return paths

    monkeypatch.setattr(spatial, "save_figure", check)
    decision, = publish_project({"publication": {"systems": systems, "formats": ["svg"]}}, stats,
                                tmp_path / "output", budget_bytes=15 << 20)
    assert decision["status"] == "generated" and len(decision["artifacts"]) > 1
    assert labels == [row.group[0] for row in rows[::3]]
