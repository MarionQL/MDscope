"""Independent atlas and sparse ordered connectivity publication references."""

from fractions import Fraction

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
    from mdscope.reporting import pairwise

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
    save = pairwise.save_figure

    def capture(fig, *args):
        for ax in fig.axes:
            if ax.images:
                image, = ax.images
                matrices[ax.get_title()] = (image.get_array().filled(np.nan), image.get_clim(),
                                             [label.get_text() for label in ax.get_xticklabels()])
        return save(fig, *args)

    monkeypatch.setattr(pairwise, "save_figure", capture)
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
    from mdscope.reporting import pairwise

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
    save = pairwise.save_figure

    def capture(fig, identifier, *args):
        if identifier.endswith("_connections"):
            captured.extend(p for ax in fig.axes for p in ax.patches)
        return save(fig, identifier, *args)

    monkeypatch.setattr(pairwise, "save_figure", capture)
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
    from mdscope.reporting import pairwise

    key = MeasurementKey("correlations", "matched", "corr-id")
    stats = tmp_path / "stats"
    rows = [row for i in range(25) for j in ("partner1", "partner2") for row in pair_records(
        key, (f"source{i:02}", j), -.6 if i == 24 else .25, .1, screen="not_applicable", units="Dimensionless")]
    write_statistics(stats, rows)
    observed = []
    save = pairwise.save_figure

    def capture(fig, *args):
        observed.append([(im.get_clim(), im.get_array().shape) for ax in fig.axes for im in ax.images])
        return save(fig, *args)

    monkeypatch.setattr(pairwise, "save_figure", capture)
    output = tmp_path / "out"
    publish_project(config(figure(key, "pairwise")), stats, output)
    assert len(observed) == 2
    assert [[entry[1] for entry in page] for page in observed] == [[(24, 2)] * 3, [(1, 2)] * 3]
    assert [[entry[0] for entry in page] for page in observed] == [[(-1., 1.), (-1., 1.), (-.7, .7)]] * 2
    assert (output / "records.jsonl").read_bytes() == (stats / "records.jsonl").read_bytes()
