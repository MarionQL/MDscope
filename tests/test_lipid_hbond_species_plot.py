import numpy as np
import pandas as pd

from mdscope.reporting.plotting import _lipid_hbond_pair_matrix


def test_lipid_hbond_pair_matrix():
    def table(pairs, occupancies):
        return pd.DataFrame({"interaction_class": pairs, "occupancy": occupancies})

    first = table(["GM1a__PSM", "GM1a__PSM", "PSM__PSM"], [0.8, 0.7, 0.2])
    second = table(["GM1a__GM1a", "PSM__PSM"], [0.4, 0.3])
    third = table(["CER160__PSM"], [0.5])
    pairs, matrix = _lipid_hbond_pair_matrix([first, second, third, None])
    assert pairs == ["CER160__PSM", "GM1a__GM1a", "GM1a__PSM", "PSM__PSM"]
    np.testing.assert_allclose(matrix, [
        [np.nan, np.nan, 0.5, np.nan],
        [0, 0.4, np.nan, np.nan],
        [1.5, 0, np.nan, np.nan],
        [0.2, 0.3, 0, np.nan],
    ], equal_nan=True)


def test_lipid_hbond_plot_prioritizes_glycolipids(monkeypatch, tmp_path):
    from mdscope.reporting import plotting

    table = pd.DataFrame({
        "interaction_class": ["BGAL__GM1a", "CER160__PSM", "BGAL__CHL1",
                              "GM1a__GM1a", "CHL1__GM1a", "CHL1__PSM"],
        "occupancy": [0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
    })
    def inspect(fig, path, cfg, plot_id):
        ax = fig.axes[0]
        assert [tick.get_text() for tick in ax.get_yticklabels()] == [
            "GM1a – GM1a", "GM1a – BGAL", "GM1a – CHL1",
            "BGAL – CHL1", "CER160 – PSM", "CHL1 – PSM",
        ]
        np.testing.assert_allclose(ax.images[0].get_array()[:, 0],
                                   [0.4, 0.1, 0.5, 0.3, 0.2, 0.6])
        assert ax.images[0].get_clim() == (0, 0.6)
        plotting.plt.close(fig)

    monkeypatch.setattr(plotting, "_save_selected", inspect)
    plotting._plot_lipid_hbond_pairs({}, tmp_path, ["rep1"], [table])
