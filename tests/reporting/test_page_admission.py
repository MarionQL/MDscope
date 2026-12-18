"""Scalar, structural and pairwise pages take the shared style and are admitted before drawing."""

import pytest

from mdscope.contracts.measurements import MeasurementKey
from mdscope.reporting import layout
from mdscope.reporting.production import publish_project
from mdscope.statistics.manifest import write_statistics
from tests.reporting.test_saved_pairwise import pair_records
from tests.reporting.test_saved_profiles import A, B, config, figure, record

STYLED = {"font_size": 14, "small_font_size": 12, "line_scale": 2, "size_scale": 1.5}
OVERSIZED = {"dpi": 600, "size_scale": 3}
SYSTEMS = [{"system": "A", "color": "#AA4B26"},
           {"system": "B", "color": "#006971"}]


def _scalar(root):
    key = MeasurementKey("area_per_lipid", "default", "apl-id")
    rows = []
    for leaflet, a, b in (("lower", 62., 64.), ("upper", 61., 65.)):
        rows += [record(key, (leaflet,), (), a, units="Å²/lipid"), record(key, (leaflet,), (), b, system=B,
                                                                          units="Å²/lipid"),
                 record(key, (leaflet,), (), b - a, system=B, reference=A, units="Å²/lipid")]
    write_statistics(root, rows)
    return lambda style: {"publication": {"systems": SYSTEMS, "formats": ["svg"], "style": style}}


def _structural(root):
    key = MeasurementKey("rmsf", "backbone", "rmsf-id")
    rows = []
    for position in range(1, 6):
        group = ("A", f"A:ALA:{position}")
        a, b = .5 + .1 * position, .7 + .1 * position
        rows += [record(key, group, (position,), a, units="Å"), record(key, group, (position,), b, system=B, units="Å"),
                 record(key, group, (position,), b - a, system=B, reference=A, units="Å")]
    write_statistics(root, rows)
    return lambda style: {"publication": {"systems": SYSTEMS, "formats": ["svg"], "style": style}}


def _pairwise(root):
    key = MeasurementKey("contact_occupancy", "directed", "pair-id")
    rows = [row for group, left, right in ((("a", "x"), .1, .3), (("a", "y"), .2, .1), (("b", "x"), .4, .4))
            for row in pair_records(key, group, left, right)]
    write_statistics(root, rows)
    return lambda style: config(figure(key, "pairwise"), style=style)


FAMILIES = {"scalar": _scalar, "structural": _structural, "pairwise": _pairwise}


def _capture(monkeypatch):
    """Page size, smallest text and widest line of every saved page."""
    from mdscope.reporting import profiles, render, spatial

    pages = {}
    save = render.save_figure

    def capture(figure, identifier, destination, formats, style):
        texts = [text.get_fontsize() for text in figure.findobj(lambda a: hasattr(a, "get_fontsize"))
                 if getattr(text, "get_text", lambda: "")()]
        widths = [line.get_linewidth() for line in figure.findobj(lambda a: hasattr(a, "get_xydata"))]
        pages[identifier] = (tuple(figure.get_size_inches()), min(texts), max(widths, default=0))
        return save(figure, identifier, destination, formats, style)

    for module in (render, profiles, spatial):
        monkeypatch.setattr(module, "save_figure", capture)
    return pages


@pytest.mark.parametrize("family", sorted(FAMILIES))
def test_non_default_style_propagates_to_every_page(family, tmp_path, monkeypatch):
    cfg = FAMILIES[family](tmp_path / "statistics")
    pages = _capture(monkeypatch)
    publish_project(cfg({}), tmp_path / "statistics", tmp_path / "default")
    default = dict(pages)
    pages.clear()
    publish_project(cfg(STYLED), tmp_path / "statistics", tmp_path / "styled")
    assert default and default.keys() == pages.keys()
    for identifier, (size, small, width) in default.items():
        styled_size, styled_small, styled_width = pages[identifier]
        assert styled_size == pytest.approx((1.5 * size[0], 1.5 * size[1]))
        assert styled_small >= 12 > small
        assert width == 0 or styled_width == pytest.approx(2 * width)
    exports = [(tmp_path / name / "records.jsonl").read_bytes() for name in ("default", "styled")]
    assert exports[0] == exports[1] == (tmp_path / "statistics" / "records.jsonl").read_bytes()


@pytest.mark.parametrize("family", sorted(FAMILIES))
def test_oversized_pages_are_skipped_before_any_figure_is_allocated(family, tmp_path, monkeypatch):
    import matplotlib.figure

    cfg = FAMILIES[family](tmp_path / "statistics")
    allocated = []
    original = matplotlib.figure.Figure.__init__

    def track(self, *args, **kwargs):
        allocated.append(kwargs.get("figsize"))
        original(self, *args, **kwargs)

    monkeypatch.setattr(matplotlib.figure.Figure, "__init__", track)
    decisions = publish_project(cfg(OVERSIZED), tmp_path / "statistics", tmp_path / "large", budget_bytes=128 << 20)
    # The oversized page is skipped before any figure is allocated; the exact export is still published.
    assert not allocated and decisions and {item["status"] for item in decisions} == {"skipped"}
    assert all("lower style.dpi or style.size_scale" in item["reason"] for item in decisions)
    assert ((tmp_path / "large" / "records.jsonl").read_bytes()
            == (tmp_path / "statistics" / "records.jsonl").read_bytes())
    assert sorted(path.name for path in (tmp_path / "large").iterdir()) == ["manifest.json", "records.jsonl"]


def test_page_admission_uses_the_rendered_page_size():
    from mdscope.contracts.reporting import figure_style

    default, large = figure_style(), figure_style(OVERSIZED)
    for page in (lambda s: layout.scalar_page(2, [4], s)[0], lambda s: layout.structural_page(True, 2, s),
                 lambda s: layout.atlas_tile(3, 2, 2, s)):
        width, height = page(default)
        assert page(large) == pytest.approx((3 * width, 3 * height))
        assert layout.page_charge(*page(large), 10, large) > 100 * layout.page_charge(width, height, 10, default)


def test_a_scalar_page_whose_every_estimate_is_missing_keeps_its_layout(tmp_path, monkeypatch):
    import warnings

    from mdscope.contracts.outputs import ObservationState
    from mdscope.reporting import render

    key = MeasurementKey("rmsd", "core", "rmsd-id")
    missing = ObservationState.MISSING_OBSERVATION
    write_statistics(tmp_path / "statistics", [
        record(key, ("core",), (), None, units="Å", state=missing),
        record(key, ("core",), (), None, system=B, units="Å", state=missing),
        record(key, ("core",), (), None, system=B, reference=A, units="Å", state=missing)])
    drawn = {}
    save = render.save_figure

    def capture(figure, identifier, destination, formats, style):
        absolute = figure.axes[0]
        drawn["xlim"], drawn["missing"] = absolute.get_xlim(), [text.get_position()[0] for text in absolute.texts]
        return save(figure, identifier, destination, formats, style)

    monkeypatch.setattr(render, "save_figure", capture)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        decisions = publish_project({"publication": {"systems": SYSTEMS, "formats": ["svg"]}},
                                    tmp_path / "statistics", tmp_path / "publication")
    assert [item["status"] for item in decisions] == ["generated"]
    # Each system keeps its slot and its "Missing" mark inside the panel.
    low, high = drawn["xlim"]
    assert drawn["missing"] == [0, 1] and low < 0 and high > 1
