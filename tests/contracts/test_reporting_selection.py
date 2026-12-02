"""The accepted catalog is available without loading renderers or saved data."""

import subprocess
import sys

import pytest

from mdscope.contracts.reporting import COMPOSITION_BINDINGS, validate_composition_ids


def test_accepted_catalog_remains_exact_and_lightweight():
    assert len(COMPOSITION_BINDINGS) == 69
    subprocess.run([sys.executable, "-c", """
import sys
from mdscope.contracts.reporting import COMPOSITION_BINDINGS
assert len(COMPOSITION_BINDINGS) == 69
assert 'matplotlib' not in sys.modules
assert 'MDAnalysis' not in sys.modules
assert 'mdscope.reporting.catalog' not in sys.modules
"""], check=True)


def test_empty_exact_selection_and_obsolete_ids():
    validate_composition_ids([])
    validate_composition_ids(None)
    validate_composition_ids(["rmsd.distribution_effects"])
    with pytest.raises(ValueError, match="obsolete"):
        validate_composition_ids(["time_series:rmsd_A:timeseries"])
    with pytest.raises(ValueError, match="duplicate"):
        validate_composition_ids(["rmsd.distribution_effects"] * 2)


def test_renderer_bindings_derive_from_one_contract():
    from mdscope.reporting.catalog import COMPOSITIONS

    assert set(COMPOSITIONS) == set(COMPOSITION_BINDINGS)
    for identifier, callback in COMPOSITIONS.items():
        module, function, arguments = COMPOSITION_BINDINGS[identifier]
        assert (callback.func.__module__, callback.func.__name__, callback.keywords) == (
            module, function, arguments)
