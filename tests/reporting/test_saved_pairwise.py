"""Independent atlas and sparse ordered connectivity publication references."""

from dataclasses import replace
from fractions import Fraction
from weakref import ref

import numpy as np
import pytest

from mdscope.contracts.measurements import MeasurementKey
from mdscope.contracts.outputs import ObservationState
from mdscope.reporting.production import publish_project
from mdscope.statistics.manifest import write_statistics
from mdscope.statistics.selection import occupancy_union
from tests.reporting.test_saved_profiles import A, B, config, figure, manifest, record


def pair_records(key, group, left, right, *, screen="qualified", reverse=False, units="Fraction",
                 left_state=ObservationState.OBSERVED, right_state=ObservationState.OBSERVED):
    yield record(key, group, (), left, screen=screen, state=left_state, units=units)
    yield record(key, group, (), right, system=B, screen=screen, state=right_state, units=units)
    difference = None if left is None or right is None else right - left
    if reverse and difference is not None:
        difference = -difference
    yield record(key, group, (), difference, system=A if reverse else B, reference=B if reverse else A,
                 screen=screen, state=(ObservationState.MISSING_OBSERVATION if difference is None
                                       else ObservationState.OBSERVED), units=units)


def test_rectangular_atlas_preserves_order_screen_zero_and_reverse_sign(tmp_path, monkeypatch):
    from mdscope.reporting import spatial

    key = MeasurementKey("contact_occupancy", "directed", "pair-id")
    exact = occupancy_union({A: Fraction(0), B: Fraction(1, 5)}).status
    below = occupancy_union({A: Fraction(199, 1000), B: Fraction(0)}).status
    rows = [row for args in (
        (("a", "x"), 0., .2, {"screen": exact}),
        (("a", "y"), .199, 0., {"screen": below}),
        (("b", "z"), None, 0., {"left_state": ObservationState.ABSENT_POPULATION}),
    ) for row in pair_records(key, *args[:3], reverse=True, **args[3])]
    stats = tmp_path / "stats"
    write_statistics(stats, rows)
    matrices = {}
    save = spatial.save_figure

    def capture(fig, *args):
        for ax in fig.axes:
            if ax.images:
                image, = ax.images
                matrices[ax.get_title()] = (image.get_array().filled(np.nan), image.get_clim(),
                                             [label.get_text() for label in ax.get_xticklabels()])
        return save(fig, *args)

    monkeypatch.setattr(spatial, "save_figure", capture)
    out = tmp_path / "out"
    publish_project(config(figure(key, "pairwise")), stats, out)
    values, limits, labels = next(value for label, value in matrices.items() if label.endswith("· A"))
    assert values.shape == (2, 3) and labels == ["x", "y", "z"]
    assert values[0, 0] == 0 and np.isnan(values[0, 1:]).all()
    assert limits == (0., 1.)
    contrast = next(value for label, value in matrices.items() if "A − B" in label)
    assert contrast[0][0, 0] == -.2 and contrast[1] == (-.2, .2)
    receipt, = manifest(out)["figures"]
    assert receipt["support"]["observed/screened/unsupported"] == 3
    assert receipt["support"]["absent_population/qualified/unsupported"] == 1
    assert (out / "records.jsonl").read_bytes() == (stats / "records.jsonl").read_bytes()


def test_ordered_connectivity_draws_only_supported_pairs_and_records_refusal(tmp_path, monkeypatch):
    from mdscope.reporting import spatial

    key = MeasurementKey("contact_occupancy", "ordered", "pair-id")
    rows = [
        *pair_records(key, ("a1", "a2"), .2, .3),
        *pair_records(key, ("a1", "a9"), .1, .4),
        *pair_records(key, ("a2", "b2"), .4, .2),
        *pair_records(key, ("a9", "b1"), .1, 0, screen="screened"),
        *pair_records(key, ("b1", "b2"), None, .4, left_state=ObservationState.ABSENT_POPULATION),
    ]
    stats = tmp_path / "stats"
    write_statistics(stats, rows)
    tracks = [{"label": "Chain A", "nodes": [{"id": name, "position": pos} for name, pos in
                                              (("a1", 1), ("a2", 2), ("a9", 9))]},
              {"label": "Chain B", "nodes": [{"id": "b1", "position": 1}, {"id": "b2", "position": 2}]}]
    option = {"tracks": tracks, "local_separation": 2}
    captured = []
    save = spatial.save_figure

    def capture(fig, identifier, *args):
        if identifier.endswith("_connections"):
            captured.extend(p for ax in fig.axes for p in ax.patches)
        return save(fig, identifier, *args)

    monkeypatch.setattr(spatial, "save_figure", capture)
    out = tmp_path / "out"
    publish_project(config(figure(key, "pairwise", connectivity=option)), stats, out)
    assert len(captured) == 3
    widths = sorted(p.get_linewidth() for p in captured)
    assert widths[0] < widths[1] == widths[2]
    colors = {tuple(p.get_edgecolor()) for p in captured}
    from matplotlib.colors import to_rgba
    assert colors == {to_rgba("#9EAFB6"), to_rgba("#006971"), to_rgba("#AA4B26")}
    invalid = tmp_path / "unavailable"
    tracks[1]["nodes"] = [{"id": "unbound", "position": 1}]
    publish_project(config(figure(key, "pairwise", connectivity=option)), stats, invalid)
    entry, = manifest(invalid)["figures"]
    assert entry["diagnostic_unavailable_reason"]
    assert len(entry["artifacts"]) == 1
    assert (out / "records.jsonl").read_bytes() == (invalid / "records.jsonl").read_bytes()


def test_atlas_budget_and_projection_refuse_atomically(tmp_path):
    key = MeasurementKey("correlations", "matched", "corr-id")
    stats = tmp_path / "stats"
    rows = [row for n in range(64) for row in pair_records(
        key, (f"x{n}", f"y{n}"), -.2, .25, screen="not_applicable", units="Dimensionless")]
    write_statistics(stats, rows)
    out = tmp_path / "refused"
    with pytest.raises(ValueError, match="budget"):
        publish_project(config(figure(key, "pairwise")), stats, out, budget_bytes=200_000)
    assert not out.exists()


def test_correlation_atlas_pages_keep_common_scale_and_complete_axes(tmp_path, monkeypatch):
    from mdscope.reporting import spatial

    key = MeasurementKey("correlations", "matched", "corr-id")
    stats = tmp_path / "stats"
    rows = []
    parent = MeasurementKey("coordination_count", "water", "source")
    for i in range(25):
        for j in ("partner1", "partner2"):
            x, y = f"source{i:02}", j
            rows.extend(replace(row, pair_features=((parent, (x,)), (parent, (y,)))) for row in pair_records(
                key, (f"source[{x}]~source[{y}]",), -.6 if i == 24 else .25, .1,
                screen="not_applicable", units="Dimensionless"))
    write_statistics(stats, rows)
    observed = []
    save = spatial.save_figure

    def capture(fig, *args):
        observed.append([(im.get_clim(), im.get_array().shape) for ax in fig.axes for im in ax.images])
        return save(fig, *args)

    monkeypatch.setattr(spatial, "save_figure", capture)
    output = tmp_path / "out"
    publish_project(config(figure(key, "pairwise")), stats, output)
    assert len(observed) == 2
    assert [[entry[1] for entry in page] for page in observed] == [[(24, 2)] * 3, [(1, 2)] * 3]
    assert [[entry[0] for entry in page] for page in observed] == [[(-1., 1.), (-1., 1.), (-.7, .7)]] * 2
    assert (output / "records.jsonl").read_bytes() == (stats / "records.jsonl").read_bytes()


def test_large_complete_atlas_reads_bounded_tiles_and_releases_rows(tmp_path, monkeypatch):
    from mdscope.reporting import production, spatial

    key = MeasurementKey("contact_occupancy", "large_directed", "pair-id")
    first = tuple(f"A:GLY:{i}" for i in range(1, 26))
    second = tuple(f"B:GLY:{i}" for i in range(1, 27))
    rows = (row for i, x in enumerate(first) for j, y in enumerate(second)
            for row in pair_records(key, (x, y), .2 + i / 100, .4 + j / 100))
    stats, output = tmp_path / "stats", tmp_path / "out"
    write_statistics(stats, rows)
    observed, working, previous, matrices = {}, [], [], []
    load, draw = production.saved_rows, spatial._draw_atlas_page

    def track(plan, keys, inventory, read, *, budget_bytes):
        assert not any(pointer() is not None for pointer in previous + matrices)
        rows = load(plan, keys, inventory, read, budget_bytes=budget_bytes)
        if len(keys) > 1:
            working.append(len(rows))
            previous[:] = [ref(row) for row in rows]
        return rows

    def capture(atlas, tile, systems, *style):
        assert not any(pointer() is not None for pointer in previous + matrices)
        matrices[:] = [ref(array) for array in tile.values]
        for panel, values in zip(tile.panels, tile.values, strict=True):
            for i, x in enumerate(tile.yaxis):
                for j, y in enumerate(tile.xaxis):
                    cell = panel, x, y
                    assert cell not in observed
                    observed[cell] = values[i, j]
        return draw(atlas, tile, systems, *style)

    monkeypatch.setattr(production, "saved_rows", track)
    monkeypatch.setattr(spatial, "_draw_atlas_page", capture)
    order = [[dict(id=name, chain="A", position=i) for i, name in enumerate(first, 1)], list(second)]
    annotations = {"sequence": [{"kind": "region", "label": "Mapped domain", "chain": "A", "start": 7, "end": 10}]}
    cfg = config(figure(key, "pairwise", pair_order=order), annotations=annotations, formats=["png"],
                 study_label="Synthetic engineering stress test")
    publish_project(cfg, stats, output, budget_bytes=56 << 20)
    assert 0 < max(working) < 3 * len(first) * len(second) // 2
    assert len(observed) == len(first) * len(second) * 3
    assert observed[(B, A), first[24], second[24]] == pytest.approx(.64 - .44)
    assert not any(pointer() is not None for pointer in previous + matrices)
    assert len(manifest(output)["figures"][0]["artifacts"]) > 1
    assert (output / "records.jsonl").read_bytes() == (stats / "records.jsonl").read_bytes()


def test_reciprocal_connectivity_is_explicitly_refused_without_losing_atlas(tmp_path):
    key = MeasurementKey("contact_occupancy", "reciprocal", "pair-id")
    stats, output = tmp_path / "stats", tmp_path / "out"
    write_statistics(stats, [*pair_records(key, ("a", "b"), .4, .9), *pair_records(key, ("b", "a"), .8, .1)])
    tracks = [{"label": name, "nodes": [{"id": name, "position": 1}]} for name in ("a", "b")]
    publish_project(config(figure(key, "pairwise", connectivity={"tracks": tracks, "local_separation": 2})),
                    stats, output)
    entry, = manifest(output)["figures"]
    assert "Reciprocal directed pairs" in entry["diagnostic_unavailable_reason"]
    assert len(entry["artifacts"]) == 1


def test_forbidden_metadata_and_interrupted_page_leave_no_generation(tmp_path, monkeypatch):
    from mdscope.reporting import saved_products, spatial

    key = MeasurementKey("contact_occupancy", "interrupted", "pair-id")
    stats, output = tmp_path / "stats", tmp_path / "out"
    write_statistics(stats, (row for n in range(25) for row in pair_records(key, (str(n), "y"), .3, .4)))
    cfg = config(figure(key, "pairwise"))
    with monkeypatch.context() as guard:
        guard.setattr(saved_products.json, "loads", lambda *_: pytest.fail("oversized metadata decoded"))
        with pytest.raises(ValueError, match="inventory exceeds the metadata budget"):
            publish_project(cfg, stats, output, budget_bytes=128 << 10)
    save = spatial.save_figure

    def interrupted(fig, stem, path, formats, *style):
        if stem.endswith("p02"):
            raise RuntimeError("interrupted second page")
        return save(fig, stem, path, formats, *style)

    monkeypatch.setattr(spatial, "save_figure", interrupted)
    with pytest.raises(RuntimeError, match="interrupted second page"):
        publish_project(cfg, stats, output)
    assert not output.exists() and not list(tmp_path.glob(".publication-*"))
    monkeypatch.setattr(spatial, "save_figure", save)
    publish_project(cfg, stats, output)
    assert len(manifest(output)["figures"][0]["artifacts"]) == 2


def test_fixed_atlas_annotation_admission_and_equivalent_deduplication(tmp_path, monkeypatch):
    from mdscope.reporting import pairwise, spatial

    key = MeasurementKey("contact_occupancy", "annotations", "review")
    stats = tmp_path / "statistics"
    write_statistics(stats, pair_records(key, ("row", "column"), .4, .5))
    selection = figure(key, "pairwise", pair_order=[[{"id": "row", "chain": "A", "position": 1}], ["column"]])
    annotations = [{"kind": "line", "chain": "A", "position": 1, "label": f"Landmark {n}"} for n in range(250)]
    with monkeypatch.context() as guard:
        guard.setattr(pairwise, "sequence_overlays", lambda *args: pytest.fail("constructed excessive overlays"))
        guard.setattr(spatial, "Figure", lambda *args, **kwargs: pytest.fail("constructed excessive artists"))
        (decision,) = publish_project(config(selection, annotations={"sequence": annotations}), stats,
                                      tmp_path / "refused", budget_bytes=36 << 20)
    assert decision["status"] == "skipped" and "Atlas annotation artists exceed" in decision["reason"]
    assert not list(tmp_path.glob(".publication-*"))
    assert sorted(path.name for path in (tmp_path / "refused").iterdir()) == ["manifest.json", "records.jsonl"]

    duplicated = [*annotations[:16], *({**item, "run": "dssp", "color": "#82949C"}
                                       for item in annotations[:16] * 31)]
    output = tmp_path / "accepted"
    line_counts = []
    save = spatial.save_figure

    def capture(fig, *args):
        line_counts.append(sum(len(axis.lines) for axis in fig.axes))
        return save(fig, *args)

    monkeypatch.setattr(spatial, "save_figure", capture)
    publish_project(config(selection, annotations={"sequence": duplicated}), stats, output, budget_bytes=36 << 20)
    assert line_counts == [48]
    assert len(manifest(output)["sequence_annotations"]) == 16
    assert (output / "records.jsonl").read_bytes() == (stats / "records.jsonl").read_bytes()


def test_unbounded_ordering_input_refused_before_plan_and_connectivity_normalization(tmp_path, monkeypatch):
    from mdscope.reporting import selection

    key = MeasurementKey("contact_occupancy", "annotations", "review")
    stats, output = tmp_path / "stats", tmp_path / "out"
    write_statistics(stats, pair_records(key, ("row", "column"), .4, .5))
    nodes = [{"id": f"node{i}", "position": i + 1} for i in range(500)]
    presentation = figure(key, "pairwise", pair_order=[[item["id"] for item in nodes], ["column"]],
                          connectivity={"local_separation": 2, "tracks": [{"label": "L", "nodes": nodes},
                                       {"label": "R", "nodes": [{"id": "column", "position": 1}]}]})
    monkeypatch.setattr(selection, "saved_figure_request", lambda *_: pytest.fail("normalized unadmitted metadata"))
    with pytest.raises(ValueError, match="presentation metadata exceeds"):
        publish_project(config(presentation), stats, output, budget_bytes=256 << 10)
    assert not output.exists()


def test_presentation_and_inventory_share_admission_before_json(tmp_path, monkeypatch):
    from mdscope.config.reporting import saved_presentation_charge
    from mdscope.reporting import saved_products

    key = MeasurementKey("contact_occupancy", "combined_metadata", "review")
    stats, output = tmp_path / "statistics", tmp_path / "publication"
    write_statistics(stats, (row for n in range(12) for row in pair_records(key, (f"left{n}", "right"), .4, .5)))
    annotations = [{"kind": "line", "chain": "A", "position": i + 1, "label": f"Landmark {i}"} for i in range(20)]
    setup = config(figure(key, "pairwise"), annotations={"sequence": annotations})
    presentation = saved_presentation_charge(setup["publication"], 1 << 20)
    inventory = 8 * (stats / "manifest.json").stat().st_size
    allowance = max(presentation, inventory)
    assert presentation <= allowance and inventory <= allowance < presentation + inventory
    saved_products.read_statistics_inventory(stats, budget_bytes=allowance)
    monkeypatch.setattr(saved_products.json, "loads", lambda *_: pytest.fail("decoded over-budget combined metadata"))
    with pytest.raises(ValueError, match="Statistics inventory exceeds the metadata budget"):
        publish_project(setup, stats, output, budget_bytes=2 * allowance)
    assert not output.exists() and not list(tmp_path.glob(".publication-*"))
