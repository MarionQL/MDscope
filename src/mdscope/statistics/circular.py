"""Circular degree reductions and confidence arcs around a canonical center."""

import numpy as np


def wrap_degrees(values):
    """Represent degrees in the half-open interval [-180, 180)."""
    return (values + 180.) % 360. - 180.


def circular_mean(values):
    """Mean unit direction, undefined when its resultant vanishes."""
    if not len(values):
        return np.nan
    direction = np.exp(1j * np.deg2rad(values)).mean()
    return float(wrap_degrees(np.angle(direction, deg=True))) if abs(direction) > 1e-12 else np.nan


def circular_offsets(center, draws):
    """Return lifted offsets only with a unique supported semicircle."""
    if not np.isfinite(draws).all():
        return None
    offsets = wrap_degrees(np.asarray(draws) - center)
    if np.ptp(offsets) >= 180. or np.max(np.abs(offsets)) >= 180. - 1e-12:
        return None
    return offsets
