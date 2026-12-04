"""Independent planar APL baseline with a literal unequal-leaflet oracle."""
from types import SimpleNamespace

import numpy as np

from mdscope.observables.membrane import MembraneState, membrane_metrics


def main():
    # In the selected plane, vectors (8, 0) and (4, 3) enclose an area
    # of 24 square angstroms. The second vector has length 5, so 8*5
    # would give the wrong answer. The projection and counts are fixed.
    cell = np.array([[8., 0., 0.], [4., 3., 0.], [0., 0., 20.]])
    universe = SimpleNamespace(
        dimensions=np.array([8., 5., 20.]),
        trajectory=SimpleNamespace(ts=SimpleNamespace(triclinic_dimensions=cell)),
    )
    state = MembraneState(enabled=True, apl=True, n_upper=2, n_lower=3)
    expected = {
        'area_per_lipid_upper_A2': 12.,
        'area_per_lipid_lower_A2': 8.,
        'area_per_lipid_A2': 10.,
    }
    actual = membrane_metrics(universe, state)
    assert actual == expected, (expected, actual)
    print(f'APL geometry and equal-leaflet aggregation PASS: {actual}')


if __name__ == '__main__':
    main()
