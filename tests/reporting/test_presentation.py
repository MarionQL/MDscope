"""System and replica presentation: labels, stable default colors, replica legends (#406)."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pytest  # noqa: E402

from mdscope.config import resolve_config  # noqa: E402
from mdscope.config.reporting import publication_config, publication_plan, system_presentation  # noqa: E402
from mdscope.contracts.reporting import SYSTEM_PALETTE, replica_label  # noqa: E402
from mdscope.reporting.prepare import OrderedSeries  # noqa: E402
from mdscope.reporting.spatial import _ordered_panel  # noqa: E402
from mdscope.reporting.layout import DEFAULT_STYLE  # noqa: E402


def study(*systems, **definitions):
    return {"systems": {name: {"topology": "t.pdb", "replicas": {"r1": {"trajectory": "r1.xtc"}},
                               **definitions.get(name, {})} for name in systems}}


def test_default_colors_follow_configured_order_and_skip_explicit_colors():
    cfg = study("a", "b", "c", "d")
    colors = {name: color for name, (_, color) in system_presentation(cfg).items()}
    assert colors == dict(zip("abcd", SYSTEM_PALETTE))
    # An explicit color wins and leaves the palette to the others, never assigned twice.
    cfg = study("a", "b", "c", "d", c={"color": SYSTEM_PALETTE[0]})
    colors = {name: color for name, (_, color) in system_presentation(cfg).items()}
    assert colors == {"a": SYSTEM_PALETTE[1], "b": SYSTEM_PALETTE[2], "c": SYSTEM_PALETTE[0], "d": SYSTEM_PALETTE[3]}
    assert len(set(colors.values())) == 4


def test_publication_subsets_and_orders_keep_each_system_color_and_label():
    cfg = study("glyc", "noglyc", "mutant", glyc={"label": "With glycolipids"})
    full = system_presentation(cfg)
    for chosen in (["noglyc", "glyc"], ["mutant", "glyc"], ["glyc", "noglyc", "mutant"]):
        published = publication_config({**cfg, "publication": {"systems": chosen}}, ())
        systems, *_ = publication_plan(published)
        assert list(systems) == chosen
        assert all(systems[name] == full[name] for name in chosen)
    assert full["glyc"][0] == "With glycolipids" and full["noglyc"][0] == "noglyc"


@pytest.mark.parametrize("definition, message", [
    ({"color": "#12345"}, "quoted hex color"),
    ({"color": "red"}, "quoted hex color"),
    ({"label": ""}, "label must be a nonblank string"),
    ({"role": "with_glycolipids"}, "role was removed"),
])
def test_invalid_or_removed_presentation_is_refused(definition, message):
    with pytest.raises(ValueError, match=message):
        resolve_config(study("a", a=definition))


def test_replica_labels_name_replica_series_and_fall_back_to_the_replica_name():
    cfg = study("a", "b")
    cfg["systems"]["a"]["replicas"]["r1"]["label"] = "Replicate 1"
    resolve_config(cfg)
    systems = system_presentation(cfg)
    assert replica_label(systems, ("a", "r1")) == "Replicate 1"
    assert replica_label(systems, ("b", "r1")) == "r1"
    figure, ax = plt.subplots()
    series = [OrderedSeries(("a", None, ("a", "r1")), (0., 1.), (None, None)),
              OrderedSeries(("b", None, ("b", "r1")), (0., 1.), (None, None))]
    _ordered_panel(ax, series, systems, step=False, contrast=False, style=DEFAULT_STYLE)
    assert [text for text in ax.get_legend_handles_labels()[1]] == [
        "a · Replicate 1 (unavailable)", "b · r1 (unavailable)"]
    plt.close(figure)


def test_estimates_without_an_interval_keep_their_system_color():
    """Hollow marks a missing interval; color still names the system, so many systems stay distinguishable."""
    from matplotlib.colors import to_hex

    from mdscope.contracts.measurements import MeasurementKey
    from mdscope.reporting.profiles import category_estimate
    from mdscope.reporting.render import _draw_estimates
    from tests.reporting.test_saved_profiles import record

    key = MeasurementKey("radius_of_gyration", "core", "synthetic")
    systems = {name: (name, color) for name, color in zip("abcd", SYSTEM_PALETTE)}
    rows = [record(key, ("core",), (), .1 * i, system=name) for i, name in enumerate(systems)]
    fig, (estimates, categories) = plt.subplots(1, 2)
    _draw_estimates(estimates, rows, systems, "Missing", 30, DEFAULT_STYLE)
    for y, row in enumerate(rows):
        category_estimate(categories, row, y, systems, contrast=False)
    for ax in (estimates, categories):
        edges = [to_hex(points.get_edgecolors()[0]) for points in ax.collections]
        faces = [to_hex(points.get_facecolors()[0]) for points in ax.collections]
        assert edges == [color.lower() for color in SYSTEM_PALETTE[:4]]
        assert set(faces) == {"#ffffff"}
    plt.close(fig)
