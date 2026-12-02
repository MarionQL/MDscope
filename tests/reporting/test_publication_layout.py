"""Actual text extents stay on fixed publication canvases."""
import matplotlib.pyplot as plt

from mdscope.reporting import contact_review, motif_joint_review, prototype_draw
from mdscope.reporting.prototype_data import SavedProducts
from mdscope.statistics.manifest import read_statistics_manifest
from tests.reporting.test_catalog_extended import extended as extended
from tests.reporting.test_motif_joint_catalog import motif_project as motif_project


def _check_canvas(fig):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    text = [*fig.texts]
    for axis in fig.axes:
        text.extend([axis.xaxis.label, axis.yaxis.label, axis.title])
    for label in text:
        if not label.get_text():
            continue
        bounds = label.get_window_extent(renderer)
        assert bounds.x0 >= 0 and bounds.y0 >= 0, label.get_text()
        assert bounds.x1 <= fig.bbox.width and bounds.y1 <= fig.bbox.height, label.get_text()


def test_motif_titles_stay_inside_single_and_multiple_panel_canvases(motif_project):
    root, _, systems = motif_project
    products = SavedProducts(root, synthetic=True)
    manifest = read_statistics_manifest(root / "manifest.json")
    values = motif_joint_review._saved_torsions(products, manifest, systems)
    with plt.rc_context(prototype_draw.STYLE):
        for subset in [values, values.loc[values.torsion_identity.eq(values.torsion_identity.iloc[0])]]:
            for _, fig in motif_joint_review.torsion_pages(subset, systems, systems, ("teal", "orange")):
                try:
                    _check_canvas(fig)
                finally:
                    plt.close(fig)


def test_regional_contact_axis_labels_stay_inside_canvas(extended):
    root, _, systems = extended
    products = SavedProducts(root, synthetic=True)
    manifest = read_statistics_manifest(root / "manifest.json")
    rows = contact_review.prepare_contact_rows(products, manifest, systems)
    with plt.rc_context(prototype_draw.STYLE):
        for _, fig in contact_review.contact_pages(rows, systems, systems, ("teal", "orange")):
            try:
                _check_canvas(fig)
            finally:
                plt.close(fig)
