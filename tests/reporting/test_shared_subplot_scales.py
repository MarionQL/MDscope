"""Production subplot scaling: consistent units mean comparable visual limits."""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest

from mdscope.reporting.shared_scales import synchronize_y_axes


def test_shared_axis_scales_two_unequal_panels_and_ignores_empty():
    fig, axes = plt.subplots(1, 3)
    axes[0].plot([0, 1], [1, 2])
    axes[1].plot([0, 1], [100, 200])
    axes[2].text(.5, .5, "No finite data")
    bounds = synchronize_y_axes(axes)
    assert bounds[0] < 1 and bounds[1] > 200
    assert all(ax.get_ylim() == pytest.approx(bounds) for ax in axes)
    plt.close(fig)


def test_shared_axis_symmetric_difference_and_zero_constant():
    fig, axes = plt.subplots(1, 2)
    axes[0].plot([0, 1], [-4, -2])
    axes[1].plot([0, 1], [0, 1])
    low, high = synchronize_y_axes(axes, symmetric=True)
    assert -low == pytest.approx(high)
    plt.close(fig)
    fig, axes = plt.subplots(1, 2)
    axes[0].plot([0, 1], [0, 0])
    axes[1].plot([0, 1], [0, 0])
    low, high = synchronize_y_axes(axes)
    assert low < 0 < high
    plt.close(fig)


def test_no_measured_data_does_not_create_limits():
    fig, axes = plt.subplots(1, 2)
    axes[0].text(.5, .5, "not measured")
    assert synchronize_y_axes(axes) is None
    plt.close(fig)


def _plot_config():
    return {
        "plots": {"enabled": True, "distributions": False,
                  "autocorrelation": False, "bootstrap_tables": False},
        "systems": {
            "control": {"replicates": [{"label": "rep1"}]},
            "treated": {"replicates": [{"label": "rep1"}]},
        },
    }








