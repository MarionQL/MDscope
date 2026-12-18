"""Exact numerical references for canonical saved profile publication."""

from dataclasses import asdict, replace
from pathlib import Path
import json

import pytest
from matplotlib.collections import PolyCollection

from mdscope.contracts.measurements import MeasurementKey
from mdscope.contracts.outputs import ObservationState, PhysicalWindow
from mdscope.contracts.statistics import ConditionalSupport, RESAMPLING_ALGORITHM, StatisticalRecord
from mdscope.reporting.production import publish_project
from mdscope.statistics.manifest import write_statistics

A, B = "A", "B"
WINDOW = PhysicalWindow(0, 10)


def record(key, group, coordinate, value, *, system=A, reference=None, units="Fraction",
           state=ObservationState.OBSERVED, screen="not_applicable"):
    return StatisticalRecord(
        measurement=key, group=group, metric_coordinate=coordinate, units=units, window=WINDOW,
        record_kind="contrast" if reference else "system", system=system, replica=None, reference_system=reference,
        value=value, observation_status=state, expected_replicas=(), contributing_replicas=(), eligible_count=1,
        replica_sd=None, confidence_interval=None, confidence_level=None, interval_method=None,
        uncertainty_status="unsupported", screening_status=screen, design=None, seed=None, block_lengths=(),
        coverage_receipts=(), scientific_evidence_receipts=(),
    )


def config(*figures, **options):
    # Explicit figures only: these tests check each saved composition in isolation.
    return {"publication": {
        "systems": [{"system": "A", "color": "#AA4B26"},
                    {"system": "B", "color": "#006971"}],
        "formats": ["svg"], "baseline": False, "figures": list(figures), **options,
    }}


def figure(key, family, **options):
    return dict(measurement=asdict(key), family=family, **options)


def manifest(path):
    return json.loads((path / "manifest.json").read_bytes())


def test_survival_keeps_saved_knots_and_exact_exports(tmp_path, monkeypatch):
    from mdscope.reporting import spatial

    key = MeasurementKey("event_survival_function", "survival", "survival-id")
    rows = []
    for time, a, b in [(0., 1., .8), (1.5, .5, .8), (4., .5, .2)]:
        rows.extend([record(key, ("target", "partner"), (time,), a),
                     record(key, ("target", "partner"), (time,), b, system=B),
                     record(key, ("target", "partner"), (time,), b - a, system=B, reference=A)])
    stats = tmp_path / "stats"
    write_statistics(stats, rows)
    seen = []
    save = spatial.save_figure

    def capture(fig, *args):
        for axis in fig.axes:
            seen.extend((list(line.get_xdata()), list(line.get_ydata()), line.get_drawstyle())
                        for line in axis.lines if line.get_drawstyle() == "steps-post")
        return save(fig, *args)

    monkeypatch.setattr(spatial, "save_figure", capture)
    a, b = tmp_path / "a", tmp_path / "b"
    cfg = config(figure(key, "profile"))
    publish_project(cfg, stats, a)
    publish_project(cfg, stats, b)
    assert ([0., 1.5, 4.], [1., .5, .5], "steps-post") in seen
    assert ([0., 1.5, 4.], [.8, .8, .2], "steps-post") in seen
    assert {p.name: p.read_bytes() for p in a.iterdir()} == {p.name: p.read_bytes() for p in b.iterdir()}
    assert (a / "records.jsonl").read_bytes() == (stats / "records.jsonl").read_bytes()


def test_orthogonal_slice_is_a_display_only_alternative(tmp_path):
    key = MeasurementKey("density_3d", "grid", "density-id")
    coords = [(x, y, z) for x in (1., 4.) for y in (3., 9.) for z in (2., 8.)]
    rows = [record(key, ("lipid",), xyz, sum(xyz), system=s, units="nm⁻³") for xyz in coords for s in (A, B)]
    stats = tmp_path / "stats"
    write_statistics(stats, rows)
    slices = [{"axis": axis, "at": value} for axis, value in [("x", 1.), ("y", 9.), ("z", 2.)]]
    output = tmp_path / "exact"
    publish_project(config(figure(key, "profile", slices=slices)), stats, output)
    plans = manifest(output)["figures"]
    assert len(plans) == 3
    for i, entry in enumerate(plans):
        index, at = entry["plan"]["slice_at"]
        assert (index, at) == (i, slices[i]["at"])
        assert {item[2][i] for item in entry["plan"]["record_keys"]} == {at}
        assert len(entry["plan"]["record_keys"]) == 4
    alternate = tmp_path / "alternative"
    publish_project(config(figure(key, "profile", slices=[{"axis": "x", "at": 4.}])), stats, alternate)
    assert (output / "records.jsonl").read_bytes() == (alternate / "records.jsonl").read_bytes()
    unavailable = tmp_path / "unavailable"
    publish_project(config(figure(key, "profile", slices=[{"axis": "x", "at": 2.}])), stats, unavailable)
    receipt, = manifest(unavailable)["figures"]
    assert not receipt["plan"]["eligible"] and not receipt["artifacts"]


def test_category_and_dssp_preserve_absence_sequence_and_annotations(tmp_path, monkeypatch):
    from mdscope.reporting import spatial

    dssp = MeasurementKey("dssp", "helix", "dssp-id")
    means = MeasurementKey("state_conditioned_mean", "mean", "state-id")
    rows = []
    for residue in (1, 2, 3, 4, 7):
        rows.extend(record(dssp, ("A", f"A:ALA:{residue}", "helix"), (residue,), .2, system=system)
                    for system in (A, B))
    for coord, units in [((), "Å"), (("state_occupancy",), "Fraction")]:
        row = record(means, ("outcome", "bound"), coord, 0., units=units)
        rows.extend((row, replace(row, system=B, value=None, observation_status=ObservationState.ABSENT_POPULATION,
                                  conditional_support=ConditionalSupport(8, 0, 8, 0, "state_absent"))))
    stats = tmp_path / "stats"
    write_statistics(stats, rows)
    lines, texts, patches = [], [], []
    save = spatial.save_figure

    def capture(fig, *args):
        lines.extend(list(line.get_xdata()) for axis in fig.axes for line in axis.lines)
        texts.extend(text.get_text() for axis in fig.axes for text in axis.texts)
        patches.extend(patch for axis in fig.axes for patch in axis.patches)
        return save(fig, *args)

    monkeypatch.setattr(spatial, "save_figure", capture)
    out = tmp_path / "out"
    publish_project(config(figure(dssp, "profile"), figure(means, "categorical"),
                           annotations={"sequence": [{"kind": "region", "chain": "A", "label": "domain",
                                                       "start": 1, "end": 7}]}), stats, out)
    assert [1, 2, 3, 4] in lines and [7] in lines and [1, 2, 3, 4, 7] not in lines
    assert len(patches) == 1
    assert any("state never visited" in text for text in texts)
    entries = manifest(out)["figures"]
    assert len(entries) == 3
    assert sum(item.get("conditional_support", {}).get("state_absent", 0) for item in entries) == 2
    assert (stats / "records.jsonl").read_bytes() == (out / "records.jsonl").read_bytes()
    assert Path(out / "manifest.json").is_file()


@pytest.mark.parametrize(("estimator", "units", "group", "labels"), [
    ("minimum_distance_proximity", "Å", lambda residue: (f"A:ALA:{residue}", "nearest"),
     ("Distance (Å)", "Δ distance (Å)")),
    ("dssp", "Fraction", lambda residue: ("A", f"A:ALA:{residue}", "helix"),
     ("State occupancy (Fraction)", "Δ state occupancy (Fraction)")),
    ("signed_surface_distance", "Å", lambda residue: (f"A:ALA:{residue}", "midplane"),
     ("Signed distance (Å)", "Δ signed distance (Å)")),
    ("residue_occlusion", "Fraction", lambda residue: (f"A:ALA:{residue}",),
     ("Occlusion (Fraction)", "Δ occlusion (Fraction)")),
])
def test_sequence_profile_quantity_labels_fit_admitted_canvas(tmp_path, monkeypatch, estimator, units, group, labels):
    from mdscope.reporting import spatial

    key = MeasurementKey(estimator, "short", "sequence-id")
    rows = [record(key, group(residue), (residue,), value, system=system, reference=reference, units=units)
            for residue in (1, 2, 3) for system, reference, value in ((A, None, .4), (B, None, .6), (B, A, .2))]
    stats, out = tmp_path / "statistics", tmp_path / "figures"
    write_statistics(stats, rows)
    save = spatial.save_figure

    def check_layout(fig, identifier, destination, formats, style):
        fig.set_dpi(style.dpi)
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        footer, heading = sorted((text.get_window_extent(renderer) for text in fig.texts), key=lambda box: box.y0)
        for axis in fig.axes:
            label = axis.yaxis.label.get_window_extent(renderer)
            assert 0 <= label.x0 < label.x1 <= fig.bbox.width
            assert 0 <= footer.y1 < label.y0 < label.y1 < heading.y0 <= fig.bbox.height
        assert tuple(axis.get_ylabel() for axis in fig.axes) == labels
        return save(fig, identifier, destination, formats, style)

    monkeypatch.setattr(spatial, "save_figure", check_layout)
    publish_project(config(figure(key, "profile"), study_label="Synthetic lattice bilayer", formats=["png"]), stats, out)
    entry, = manifest(out)["figures"]
    assert entry["plan"]["eligible"] and len(entry["artifacts"]) == 1
    assert (out / "records.jsonl").read_bytes() == (stats / "records.jsonl").read_bytes()


def test_saved_history_requires_opt_in_and_does_not_publish_replica_records_by_default(tmp_path):
    key = MeasurementKey("single_origin_msd", "history", "msd-id")
    stats = tmp_path / "stats"
    rows = [replace(record(key, ("upper",), (time,), time ** 2, units="Å²"), record_kind="replica",
                    replica=(A, "r1")) for time in (0., 1., 3.)]
    write_statistics(stats, rows)
    baseline, explicit = tmp_path / "baseline", tmp_path / "history"
    publish_project(config(figure(key, "profile")), stats, baseline)
    publish_project(config(figure(key, "profile", history=True)), stats, explicit)
    assert not manifest(baseline)["figures"][0]["plan"]["eligible"]
    assert manifest(explicit)["figures"][0]["artifacts"]
    assert (baseline / "records.jsonl").read_bytes() == (explicit / "records.jsonl").read_bytes()


def test_profile_budget_refuses_before_generation(tmp_path):
    key = MeasurementKey("density_1d", "line", "density-id")
    stats = tmp_path / "stats"
    write_statistics(stats, [record(key, ("lipid",), (float(x),), 1., system=s, units="nm⁻³")
                             for x in range(20) for s in (A, B)])
    output = tmp_path / "refused"
    with pytest.raises(ValueError, match="budget"):
        publish_project(config(figure(key, "profile")), stats, output, budget_bytes=1024)
    assert not output.exists()


def test_saved_step_intervals_are_split_at_unobserved_knots(tmp_path, monkeypatch):
    from mdscope.reporting import spatial

    key = MeasurementKey("event_survival_function", "steps", "survival-id")
    rows = []
    for time, value in [(0., .8), (1., .6), (2., None), (3., .4), (4., .3)]:
        for system in (A, B):
            row = record(key, ("target", "partner"), (time,), value, system=system,
                         state=ObservationState.MISSING_OBSERVATION if value is None else ObservationState.OBSERVED)
            if value is not None:
                row = replace(row, confidence_interval=(value - .1, value + .1), confidence_level=.95,
                              interval_method="replica_clusters", bootstrap_draws=9, uncertainty_status="supported",
                              resampling_algorithm=RESAMPLING_ALGORITHM)
            rows.append(row)
    stats = tmp_path / "stats"
    write_statistics(stats, rows)
    extents = []
    save = spatial.save_figure

    def capture(figure, *args):
        for axis in figure.axes:
            for collection in axis.collections:
                if isinstance(collection, PolyCollection):
                    for path in collection.get_paths():
                        xs = path.vertices[:, 0]
                        extents.append((min(xs), max(xs)))
        return save(figure, *args)

    monkeypatch.setattr(spatial, "save_figure", capture)
    out = tmp_path / "out"
    publish_project(config(figure(key, "profile")), stats, out)
    assert sorted(extents) == [(0., 1.), (0., 1.), (3., 4.), (3., 4.)]
    assert (stats / "records.jsonl").read_bytes() == (out / "records.jsonl").read_bytes()


def test_matched_profile_does_not_bridge_omitted_system_or_contrast_coordinates(tmp_path, monkeypatch):
    from mdscope.reporting import spatial

    key = MeasurementKey("multi_origin_msd", "diffusion", "motion")
    rows = [record(key, ("lipid",), (t,), 2 * t, units="Å²")
            for t in (0., 1., 3.)]
    rows += [record(key, ("lipid",), (t,), t, system=B, units="Å²") for t in (1., 2., 3.)]
    rows += [record(key, ("lipid",), (t,), -t, system=B, reference=A, units="Å²") for t in (0., 3.)]
    rows.sort(key=lambda r: r.metric_coordinate)
    stats, output = tmp_path / "stats", tmp_path / "out"
    write_statistics(stats, rows)
    captured = []
    save = spatial.save_figure

    def capture(fig, *args):
        captured.extend((tuple(line.get_xdata()), line.get_label()) for ax in fig.axes for line in ax.lines)
        return save(fig, *args)

    monkeypatch.setattr(spatial, "save_figure", capture)
    publish_project(config(figure(key, "profile")), stats, output)
    points = [x for x, _ in captured]
    assert (0., 1.) in points and (1., 2., 3.) in points
    assert (0., 1., 3.) not in points and (0., 3.) not in points
    assert (1., 2., 3.) == next(x for x, label in captured if label == "B")
    assert (0.,) == next(x for x, label in captured if label == "B − A")


def test_slices_with_unequal_values_share_norm_and_mark_omitted_cells(tmp_path, monkeypatch):
    from mdscope.reporting import spatial

    key = MeasurementKey("density_3d", "volume", "grid")
    rows = []
    for x in (0., 1.):
        for y in (0., 1.):
            for z in (0., 1.):
                coord = (x, y, z)
                rows.append(record(key, ("waters",), coord, (x + y + 1) * 10**z, units="nm⁻³"))
                if coord != (0., 0., 0.):
                    rows.append(record(key, ("waters",), coord, 2 * (x + y + 1) * 10**z, system=B, units="nm⁻³"))
                    rows.append(record(key, ("waters",), coord, (x + y + 1) * 10**z, system=B, reference=A,
                                       units="nm⁻³"))
    stats, output = tmp_path / "stats", tmp_path / "out"
    write_statistics(stats, rows)
    norm, marked = [], []
    save = spatial.save_figure

    def capture(fig, *args):
        norm.append([c.get_clim() for ax in fig.axes for c in ax.collections
                     if c.get_array() is not None and c.get_clim()[0] is not None][:3])
        return save(fig, *args)

    marks = spatial.draw_cell_marks

    def capture_marks(ax, cells, *args):
        marked.extend(cells)
        return marks(ax, cells, *args)

    monkeypatch.setattr(spatial, "save_figure", capture)
    monkeypatch.setattr(spatial, "draw_cell_marks", capture_marks)
    publish_project(config(figure(key, "profile", slices=[{"axis": "z", "at": p} for p in (0., 1.)])),
                    stats, output)
    assert norm == [[(0., 60.), (0., 60.), (-30., 30.)]] * 2
    assert marked.count((0., 0., "|")) == 2


def test_large_spatial_is_skipped_before_decoding_and_never_overwrites(tmp_path, monkeypatch):
    from mdscope.reporting import layout, prepare, saved_products

    key = MeasurementKey("density_2d", "large_grid", "grid")
    stats, output = tmp_path / "stats", tmp_path / "out"
    write_statistics(stats, (record(key, ("water",), (float(i), float(j)), 1., system=system, units="nm⁻²")
                             for i in range(30) for j in range(30) for system in (A, B)))
    cfg = config(figure(key, "profile"))
    # Its 3,600 map cells are charged 2 KiB each (rendering costs about 0.5 KiB a cell), so it is drawn
    # within 240 MiB; charged as artists, 16 KiB each, it is skipped at 30 MiB before any record is decoded.
    (drawn,) = publish_project(cfg, stats, tmp_path / "drawn", budget_bytes=240 << 20)
    assert drawn["status"] == "generated" and drawn["artifacts"]
    monkeypatch.setattr(prepare, "MAP_CELL_BYTES", layout.ARTIST_BYTES)
    monkeypatch.setattr(saved_products, "_decode_record", lambda *args: pytest.fail("oversized projection decoded"))
    (decision,) = publish_project(cfg, stats, tmp_path / "skipped", budget_bytes=30 << 20)
    assert decision["status"] == "skipped" and "artists need" in decision["reason"]
    output.mkdir()
    protected = output / "existing"
    protected.write_bytes(b"previous generation")
    with pytest.raises(FileExistsError):
        publish_project(cfg, stats, output, budget_bytes=30 << 20)
    assert protected.read_bytes() == b"previous generation"


def test_disposable_composition_extends_the_authority_without_touching_science(tmp_path, monkeypatch):
    """A new composition is one authority entry plus one page generator.

    The disposable lollipop view is registered exactly where a production
    composition would be (``contracts.reporting.COMPOSITIONS`` and
    ``reporting.spatial.PAGE_COMPOSITIONS``), selected through the same
    configuration key, and draws the same prepared ordered series. Nothing
    in estimators, execution, evidence or inference is involved.
    """
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from mdscope.contracts import reporting as authority
    from mdscope.reporting import spatial

    key = MeasurementKey("multi_origin_msd", "motion", "prepared")
    rows = [record(key, ("lipid",), (x,), y, system=system, units="Å²")
            for x, y in [(1., 1.), (3., 9.), (5., 25.)] for system in (A, B)]
    stats, reference, alternate = (tmp_path / n for n in ("stats", "reference", "lollipop"))
    write_statistics(stats, rows)
    publish_project(config(figure(key, "profile"), formats=["svg"]), stats, reference)
    stems = []

    def lollipops(prepared, systems, _annotations, style):
        fig = Figure()
        FigureCanvasAgg(fig)
        ax = fig.subplots()
        for series in prepared.ordered[("lipid",)]:
            xs, ys = zip(*((x, row.value) for x, row in zip(series.coordinates, series.rows, strict=True)
                           if row is not None and row.value is not None), strict=True)
            stems.append((xs, ys))
            ax.stem(xs, ys, label=systems[series.identity[0]][0])
        ax.set(xlabel="Lag (ps)", ylabel=prepared.summary.units, title="Disposable lollipops")
        yield fig

    monkeypatch.setitem(authority.COMPOSITIONS, "lollipop", authority.Composition(
        "lollipop", "saved", "profile", ("ordered",), "Disposable stems of ordered profiles"))
    monkeypatch.setitem(spatial.PAGE_COMPOSITIONS, "lollipop", lollipops)
    cfg = config({"measurement": asdict(key), "composition": "lollipop"}, formats=["svg"])
    publish_project(cfg, stats, alternate)
    assert stems == [((1., 3., 5.), (1., 9., 25.))] * 2
    assert (reference / "records.jsonl").read_bytes() == (alternate / "records.jsonl").read_bytes()
    assert manifest(alternate)["statistics_manifest_sha256"] == manifest(reference)["statistics_manifest_sha256"]
    entry, = manifest(alternate)["figures"]
    assert entry["plan"]["composition"] == "lollipop"
    assert entry["plan"]["id"] != manifest(reference)["figures"][0]["plan"]["id"]
    assert "Disposable lollipops" in (alternate / entry["artifacts"][0]).read_text()


def test_shifted_spatial_grid_between_groups_is_rejected(tmp_path):
    key = MeasurementKey("density_2d", "shifted_grid", "grid")
    stats, output = tmp_path / "stats", tmp_path / "out"
    write_statistics(stats, (record(key, (group,), (x, y), 1., system=system, units="nm⁻²")
                             for group, axis in (("headgroups", (0., 1.)), ("water", (1., 2.)))
                             for x in axis for y in (0., 1.) for system in (A, B)))
    with pytest.raises(ValueError, match="complete matched Cartesian grid"):
        publish_project(config(figure(key, "profile")), stats, output)
    assert not output.exists()


def test_categorical_alignment_distinguishes_absence_missing_and_zero(tmp_path_factory, monkeypatch):
    from mdscope.reporting import spatial

    root = tmp_path_factory.getbasetemp() / "publication-review-categorical"
    stats, output = root / "statistics", root / "publication"
    key = MeasurementKey("composition_enrichment", "categorical_support", "review")
    def row(i, value, **options):
        return record(key, (f"Category {i:02}",), (), value, units="Fold", **options)

    missing = ObservationState.MISSING_OBSERVATION
    absent = ObservationState.ABSENT_POPULATION
    rows = [row(0, None, state=absent), row(0, None, system=B, state=missing),
            row(1, 0.), row(1, .4, system=B, screen="screened"),
            row(1, None, system=B, reference=A, state=missing),
            *[row(i, 1.) for i in range(2, 25) if i != 23],
            replace(row(23, .6), record_kind="replica", replica=(A, "r1")),
            row(24, .5, system=B, reference=A)]
    write_statistics(stats, sorted(rows, key=lambda item: item.group))
    setup = config(figure(key, "categorical"), study_label="Synthetic engineering stress test", formats=["svg", "png"])
    setup["publication"]["systems"].append({"system": "C", "color": "#444444"})
    seen = []
    save = spatial.save_figure

    def capture(fig, *options):
        seen.append([(axis.get_legend_handles_labels()[1],
                      [(text.get_text(), text.get_position()[1]) for text in axis.texts],
                      [tuple(offset) for collection in axis.collections if hasattr(collection, "get_offsets")
                       for offset in collection.get_offsets()]) for axis in fig.axes])
        return save(fig, *options)

    monkeypatch.setattr(spatial, "save_figure", capture)
    publish_project(setup, stats, output)
    first, second = seen
    assert first[0][0] == second[0][0] == ["A", "B", "C"]
    assert first[1][0] == second[1][0] == ["B − A"]
    assert any(text == "|" and y == pytest.approx(23.2) for text, y in first[0][1])
    assert dict(second[0][1])["C: row omitted"] == pytest.approx(.2)
    assert ("|", pytest.approx(22.8)) in first[0][1]
    assert any(text == "+" for text, _ in first[0][1])
    assert any(text == "×" for text, _ in first[0][1])
    assert any(text == "□" for text, _ in first[0][1])
    assert any(text == "|" for text, _ in first[1][1])
    assert (0., .8) == pytest.approx(first[0][2][0])
    assert second[1][2] == [(.5, 0.)]
    assert (output / "records.jsonl").read_bytes() == (stats / "records.jsonl").read_bytes()


def test_sequence_profile_skips_excessive_annotation_artists_before_read(tmp_path, monkeypatch):
    from mdscope.reporting import saved_products

    key = MeasurementKey("dssp", "saved", "annotation-bound")
    stats, output = tmp_path / "stats", tmp_path / "out"
    write_statistics(stats, [record(key, ("A", "A:ALA:1", "helix"), (1,), .4, system=system) for system in (A, B)])
    config_items = [{"kind": "line", "chain": "A", "position": 1, "label": f"Landmark {i}"} for i in range(250)]
    monkeypatch.setattr(saved_products, "_decode_record", lambda *_: pytest.fail("decoded an unadmitted sequence panel"))
    (decision,) = publish_project(config(figure(key, "profile"), annotations={"sequence": config_items}), stats,
                                  output, budget_bytes=18 << 20)
    assert decision["status"] == "skipped" and "artists need" in decision["reason"]
    assert sorted(path.name for path in output.iterdir()) == ["manifest.json", "records.jsonl"]


def test_publication_context_requires_matching_canonical_fingerprint(tmp_path):
    from mdscope.reporting.interpretation import confidence_label

    assert confidence_label(.925) == "92.5%"
    from tests.statistics.test_composition import REQUEST

    stats, output = tmp_path / "stats", tmp_path / "publication"
    record_key = REQUEST.key
    write_statistics(stats, [record(record_key, ("CHL", "contact"), (), 0., units="Fold")])
    wrong = replace(REQUEST, criterion_values=(("cutoff_A", "17"),))
    with pytest.raises(ValueError, match="fingerprint"):
        publish_project(config(figure(record_key, "categorical")), stats, output, measurement_context=(wrong,))
    assert not output.exists()


def test_scalar_publication_splits_circular_confidence_arc_at_seam(tmp_path, monkeypatch):
    from matplotlib.collections import LineCollection

    from mdscope.reporting import render

    key = MeasurementKey("dihedral_angle", "torsion", "torsion-id")
    support = dict(circular_period=360., confidence_interval=(-2., 3.), confidence_level=.95,
                   interval_method="direct_hierarchical_moving_block", uncertainty_status="supported",
                   bootstrap_draws=32, resampling_algorithm=RESAMPLING_ALGORITHM)
    rows = [replace(record(key, ("torsion",), (), value, system=system, reference=reference,
                           units="°"), **support)
            for value, system, reference in ((179., A, None), (0., B, None), (-179., B, A))]
    stats = tmp_path / "stats"
    write_statistics(stats, rows)
    segments = []
    save = render.save_figure

    def capture(fig, *args):
        for axis in fig.axes:
            for collection in axis.collections:
                if isinstance(collection, LineCollection):
                    segments.extend(segment.tolist() for segment in collection.get_segments())
        return save(fig, *args)

    monkeypatch.setattr(render, "save_figure", capture)
    config_scalar = {"publication": {key: value for key, value in config()["publication"].items()
                                      if key not in ("figures", "baseline")}}
    out = tmp_path / "figures"
    publish_project(config_scalar, stats, out)
    assert [[0., 177.], [0., 180.]] in segments
    assert [[0., -180.], [0., -178.]] in segments
    assert [[179., 0.], [180., 0.]] in segments
    assert [[-180., 0.], [-176., 0.]] in segments
    assert (stats / "records.jsonl").read_bytes() == (out / "records.jsonl").read_bytes()
