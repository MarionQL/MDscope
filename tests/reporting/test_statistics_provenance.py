"""Recorded resampling recipes: version 3 generations and attested, untouched version 2 history (#366)."""

from dataclasses import replace
import hashlib
import json

import numpy as np
import pytest

from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import ObservationState, PhysicalWindow
from mdscope.contracts.statistics import (LEGACY_RESAMPLING_ALGORITHM, RESAMPLING_ALGORITHM, InferencePolicy,
                                          STATISTICS_VERSION)
from mdscope.core.provenance import file_digest
from mdscope.reporting.saved_products import iter_statistical_records, read_statistics_inventory
from mdscope.statistics.manifest import write_statistics
from mdscope.statistics.scalar import infer_scalar

REQUEST, = measurement_requests({"analyses": {"membrane": {"enabled": True, "headgroup_selection": "name P"}}})
POLICY = InferencePolicy(seed=4, draws=50, block_frames=2, min_effective=2, min_blocks=2)


def _records():
    """Supported replica and system intervals beside an unsupported single-frame replica."""
    rng = np.random.default_rng(1)
    times = np.arange(40, dtype=float)

    def series():
        for j, n in ((1, 40), (2, 40), (3, 1)):
            values = rng.normal(60, 1, n)
            yield (("p", "s", str(j)), times[:n], values, np.full(n, ObservationState.OBSERVED, np.uint8),
                   "g" * 64, "e" * 64)

    return list(infer_scalar(REQUEST.key, ("lower",), "Å²", PhysicalWindow(0., 39.), series(), POLICY,
                             ("identity",)))


class _Plan:
    def __init__(self, inventory):
        self.record_keys = tuple(inventory)


def _read(root, attestation=None):
    _, _, inventory = read_statistics_inventory(root, budget_bytes=1 << 20, attestation=attestation)
    return list(iter_statistical_records(root, inventory, _Plan(inventory), budget_bytes=1 << 20))


def _rewrite(source, destination, row, receipt):
    """Copy a generation with edited rows and receipt, recomputing every range digest and offset."""
    destination.mkdir()
    manifest = json.loads((source / "manifest.json").read_text())
    lines = (source / "records.jsonl").read_bytes().splitlines(keepends=True)
    payload, offset, start = b"", 0, 0
    for item in manifest["scalars"]:
        chunk = b"".join((json.dumps(row(json.loads(line)), sort_keys=True) + "\n").encode()
                         for line in lines[start:start + item["rows"]])
        start += item["rows"]
        item.update(offset=offset, bytes=len(chunk), sha256=hashlib.sha256(chunk).hexdigest())
        offset += len(chunk)
        payload += chunk
    (destination / "records.jsonl").write_bytes(payload)
    manifest.update(bytes=len(payload), sha256=hashlib.sha256(payload).hexdigest())
    (destination / "manifest.json").write_text(json.dumps(receipt(manifest)))
    return destination


def _historical(row):
    row = dict(row)
    del row["resampling_algorithm"]
    return row


def _version_2(manifest):
    manifest = dict(manifest, version=2)
    del manifest["resampling_algorithm"]
    return manifest


def test_new_generations_record_the_coordinate_keyed_recipe(tmp_path):
    records = _records()
    supported = [r for r in records if r.uncertainty_status == "supported"]
    assert supported and all(r.resampling_algorithm == RESAMPLING_ALGORITHM for r in supported)
    assert all(r.resampling_algorithm is None for r in records if r.uncertainty_status != "supported")
    write_statistics(tmp_path / "v3", records)
    manifest = json.loads((tmp_path / "v3" / "manifest.json").read_text())
    assert (manifest["version"], manifest["resampling_algorithm"]) == (STATISTICS_VERSION, RESAMPLING_ALGORITHM)
    assert _read(tmp_path / "v3") == records
    # A generation never mixes recipes, nor records a recipe without draws.
    for changed in (replace(supported[0], resampling_algorithm=None),
                    replace(supported[0], resampling_algorithm=LEGACY_RESAMPLING_ALGORITHM),
                    replace(records[-1], resampling_algorithm=RESAMPLING_ALGORITHM)):
        with pytest.raises(ValueError, match="one resampling algorithm"):
            write_statistics(tmp_path / "refused", [changed])


def test_version_2_intervals_need_an_attested_recipe_and_are_never_rewritten(tmp_path):
    """Version 2 was written by the legacy sequential recipe and by draft Philox generations alike."""
    records = _records()
    write_statistics(tmp_path / "v3", records)
    history = _rewrite(tmp_path / "v3", tmp_path / "v2", _historical, _version_2)
    before = {name: file_digest(history / name) for name in ("manifest.json", "records.jsonl")}
    digest = file_digest(history / "manifest.json")
    # Unattested, its supported intervals are refused rather than labelled from the version.
    with pytest.raises(ValueError, match="attest it for this statistics manifest digest or regenerate"):
        _read(history)
    # An attestation names this exact generation and a known recipe; points and intervals are as saved.
    for recipe in (LEGACY_RESAMPLING_ALGORITHM, RESAMPLING_ALGORITHM):
        assert _read(history, (digest, recipe)) == [
            replace(r, resampling_algorithm=recipe if r.bootstrap_draws else None) for r in records]
    for attestation in (("0" * 64, LEGACY_RESAMPLING_ALGORITHM), (digest, "pcg64"), [digest, RESAMPLING_ALGORITHM]):
        with pytest.raises(ValueError, match="must name this statistics manifest digest and a known recipe"):
            _read(history, attestation)
    # A version 3 generation records its recipe and takes no attestation.
    with pytest.raises(ValueError, match="takes no attestation"):
        _read(tmp_path / "v3", (file_digest(tmp_path / "v3" / "manifest.json"), RESAMPLING_ALGORITHM))
    assert {name: file_digest(history / name) for name in before} == before
    assert sorted(p.name for p in history.iterdir()) == ["manifest.json", "records.jsonl"]


def test_version_2_point_estimates_without_draws_need_no_attestation(tmp_path):
    points = [r for r in _records() if not r.bootstrap_draws]
    assert points and all(r.resampling_algorithm is None for r in points)
    write_statistics(tmp_path / "v3", points)
    history = _rewrite(tmp_path / "v3", tmp_path / "v2", _historical, _version_2)
    assert _read(history) == points


@pytest.mark.parametrize("row, receipt, message", [
    # A version 2 receipt or row cannot claim a recorded recipe.
    (lambda r: r, _version_2, "differs from its generation"),
    (_historical, lambda m: dict(_version_2(m), resampling_algorithm=RESAMPLING_ALGORITHM), "does not record"),
    (_historical, lambda m: dict(_version_2(m), resampling_algorithm=LEGACY_RESAMPLING_ALGORITHM),
     "does not record"),
    # A version 3 generation must record its recipe on the receipt and on every row.
    (lambda r: r, lambda m: dict(m, resampling_algorithm=LEGACY_RESAMPLING_ALGORITHM), "does not record"),
    (_historical, lambda m: m, "lacks its generation's resampling recipe"),
    (lambda r: r, lambda m: dict(m, version=4), "Invalid statistics receipt"),
])
def test_contradictory_recipe_provenance_is_refused(tmp_path, row, receipt, message):
    write_statistics(tmp_path / "v3", _records())
    edited = _rewrite(tmp_path / "v3", tmp_path / "edited", row, receipt)
    with pytest.raises(ValueError, match=message):
        _read(edited)
