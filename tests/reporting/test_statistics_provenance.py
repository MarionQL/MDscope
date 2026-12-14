"""Recorded resampling recipes (#366) and refusal of earlier statistics generations (#406)."""

from dataclasses import replace
import hashlib
import json

import numpy as np
import pytest

from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import ObservationState, PhysicalWindow
from mdscope.contracts.statistics import RESAMPLING_ALGORITHM, InferencePolicy, STATISTICS_VERSION
from mdscope.core.provenance import file_digest
from mdscope.reporting.saved_products import iter_statistical_records, read_statistics_inventory
from mdscope.statistics.manifest import write_statistics
from mdscope.statistics.scalar import infer_scalar

REQUEST, = measurement_requests({"analyses": {"membrane": {"area_per_lipid": {"default": {"anchors": "name P"}}}}})
POLICY = InferencePolicy(seed=4, draws=50, block_frames=2, min_effective=2, min_blocks=2)


def _records():
    """Supported replica and system intervals beside an unsupported single-frame replica."""
    rng = np.random.default_rng(1)
    times = np.arange(40, dtype=float)

    def series():
        for j, n in ((1, 40), (2, 40), (3, 1)):
            values = rng.normal(60, 1, n)
            yield (("s", str(j)), times[:n], values, np.full(n, ObservationState.OBSERVED, np.uint8),
                   "g" * 64, "e" * 64)

    return list(infer_scalar(REQUEST.key, ("lower",), "Å²", PhysicalWindow(0., 39.), series(), POLICY,
                             ("identity",)))


class _Plan:
    def __init__(self, inventory):
        self.record_keys = tuple(inventory)


def _read(root):
    _, _, inventory = read_statistics_inventory(root, budget_bytes=1 << 20)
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


def _without_recipe(row):
    row = dict(row)
    del row["resampling_algorithm"]
    return row


def _earlier(version, recipe):
    """A receipt of an earlier generation: version 2 recorded no recipe, version 3 the first Philox recipe."""
    def receipt(manifest):
        manifest = dict(manifest, version=version)
        manifest.pop("resampling_algorithm")
        if recipe is not None:
            manifest["resampling_algorithm"] = recipe
        return manifest
    return receipt


def test_new_generations_record_the_coordinate_keyed_recipe(tmp_path):
    records = _records()
    supported = [r for r in records if r.uncertainty_status == "supported"]
    assert supported and all(r.resampling_algorithm == RESAMPLING_ALGORITHM for r in supported)
    assert all(r.resampling_algorithm is None for r in records if r.uncertainty_status != "supported")
    assert all(r.system == "s" and r.replica in (None, ("s", "1"), ("s", "2"), ("s", "3")) for r in records)
    write_statistics(tmp_path / "current", records)
    manifest = json.loads((tmp_path / "current" / "manifest.json").read_text())
    assert (manifest["version"], manifest["resampling_algorithm"]) == (STATISTICS_VERSION, RESAMPLING_ALGORITHM)
    assert _read(tmp_path / "current") == records
    # A generation never mixes recipes, nor records a recipe without draws.
    for changed in (replace(supported[0], resampling_algorithm=None),
                    replace(supported[0], resampling_algorithm="coordinate_keyed_philox_v1"),
                    replace(records[-1], resampling_algorithm=RESAMPLING_ALGORITHM)):
        with pytest.raises(ValueError, match="one resampling algorithm"):
            write_statistics(tmp_path / "refused", [changed])


@pytest.mark.parametrize("version, recipe, row", [
    (2, None, _without_recipe),
    (3, "coordinate_keyed_philox_v1", lambda r: dict(r, resampling_algorithm="coordinate_keyed_philox_v1")),
])
def test_earlier_generations_are_refused_and_never_rewritten(tmp_path, version, recipe, row):
    """Earlier generations keyed replicas by project and drew under other identities: refused, untouched."""
    write_statistics(tmp_path / "current", _records())
    history = _rewrite(tmp_path / "current", tmp_path / "history", row, _earlier(version, recipe))
    before = {name: file_digest(history / name) for name in ("manifest.json", "records.jsonl")}
    with pytest.raises(ValueError, match=f"version {version} predates the current version"):
        _read(history)
    assert {name: file_digest(history / name) for name in before} == before
    assert sorted(p.name for p in history.iterdir()) == ["manifest.json", "records.jsonl"]


@pytest.mark.parametrize("row, receipt, message", [
    # The current generation records its recipe on the receipt and on every row with draws.
    (lambda r: r, lambda m: dict(m, resampling_algorithm="coordinate_keyed_philox_v1"), "does not record"),
    (lambda r: r, lambda m: {k: v for k, v in m.items() if k != "resampling_algorithm"}, "does not record"),
    (_without_recipe, lambda m: m, "resampling recipe differs from its generation"),
    (lambda r: dict(r, resampling_algorithm="coordinate_keyed_philox_v1") if r["bootstrap_draws"] else r,
     lambda m: m, "resampling recipe differs from its generation"),
    # A row keyed by the removed project namespace is not a current record.
    (lambda r: dict(r, replica=["p", *r["replica"]]) if r["replica"] else r, lambda m: m, r"not a \(system, replica\) identity"),
    (lambda r: dict(r, system=["p", r["system"]]), lambda m: m, r"not a \(system, replica\) identity"),
    (lambda r: r, lambda m: dict(m, version="4"), "Invalid statistics receipt"),
])
def test_contradictory_recipe_or_identity_provenance_is_refused(tmp_path, row, receipt, message):
    write_statistics(tmp_path / "current", _records())
    edited = _rewrite(tmp_path / "current", tmp_path / "edited", row, receipt)
    with pytest.raises(ValueError, match=message):
        _read(edited)
