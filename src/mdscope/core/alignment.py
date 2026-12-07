"""Unweighted rigid-body fit of one frame onto reference coordinates (Kabsch)."""
from __future__ import annotations

import numpy as np


def fit_transform(
    mobile_fit: np.ndarray,
    reference_fit: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return the unweighted rigid-body transform mobile -> reference."""
    mobile_fit = np.asarray(mobile_fit, dtype=np.float64)
    reference_fit = np.asarray(reference_fit, dtype=np.float64)
    if mobile_fit.shape != reference_fit.shape:
        raise ValueError(
            "Alignment coordinate arrays must have identical shapes: "
            f"mobile={mobile_fit.shape}, reference={reference_fit.shape}"
        )
    if mobile_fit.ndim != 2 or mobile_fit.shape[1] != 3:
        raise ValueError(
            f"Alignment coordinates must have shape (N, 3), got {mobile_fit.shape}"
        )
    if len(mobile_fit) < 3:
        raise ValueError("Alignment requires at least three atoms")
    mobile_center = mobile_fit.mean(axis=0)
    reference_center = reference_fit.mean(axis=0)
    mobile_centered = mobile_fit - mobile_center
    reference_centered = reference_fit - reference_center
    covariance = mobile_centered.T @ reference_centered
    u, _, vt = np.linalg.svd(covariance)
    rotation = u @ vt
    if np.linalg.det(rotation) < 0.0:
        u[:, -1] *= -1.0
        rotation = u @ vt
    return mobile_center, rotation, reference_center


def apply_transform(
    coordinates: np.ndarray,
    transform: tuple[np.ndarray, np.ndarray, np.ndarray],
) -> np.ndarray:
    """Apply a previously calculated rigid-body transform."""
    mobile_center, rotation, reference_center = transform
    moved = np.asarray(coordinates, dtype=np.float64) - mobile_center
    moved = moved @ rotation
    moved += reference_center
    return moved


def has_fit_rank(positions):
    """A rigid orientation requires at least two independent centered axes."""
    return np.linalg.matrix_rank(positions - positions.mean(axis=0)) >= 2
