"""One pack file per evidence generation: range reads, receipts, version 2 generations and durability."""
from dataclasses import replace
import json
import os
import stat

import numpy as np
import pytest

from mdscope.contracts.outputs import EvidenceBatch, EvidenceBinding, FrameGrid
from mdscope.core import evidence_io
from mdscope.core.evidence_io import PACK, iter_evidence, load_evidence_manifest, verify_evidence, write_evidence
from tests.core.test_evidence_bounds import _resign_manifest, as_files_generation

FRAMES, STRIPE = 8, 4
ROLES = ("pair_presence", "pair_eligibility")


def _pairs(root, n_groups, encoding="npy"):
    """Contact occupancy of ``n_groups`` residue pairs in two stripes; the pair's index sets its pattern."""
    from mdscope.config.runs import measurement_requests

    request, = measurement_requests({"analyses": {"contacts": {"contact_occupancy": {"dense": {
        "left": "chainID A", "right": "chainID B", "cutoff_A": 4.0}}}}})
    binding = EvidenceBinding(request.key, "a" * 64, "b" * 64, "c" * 64, True, request.grouping)
    groups = tuple((f"A:ALA:{i}", "B:SOL:1") for i in range(n_groups))
    batches = []
    for start in range(0, FRAMES, STRIPE):
        ordinals = np.arange(start, start + STRIPE)
        grid = FrameGrid(("system", "replica"), ordinals, ordinals, ordinals.astype(float), np.ones(STRIPE, bool),
                         "d" * 64, "source", "trajectory")
        state = np.zeros((STRIPE, n_groups), np.uint8)
        present = (ordinals[:, None] + np.arange(n_groups)) % 3 == 0
        for role, unit, values in zip(ROLES, ("indicator", "eligibility"), (present, np.ones_like(present))):
            batches.append(EvidenceBatch(binding, grid, role, unit, groups, values, state, state == 0))
    return request, groups, write_evidence(root, iter(batches), request, encoding=encoding)


def _read(manifest, root, groups):
    return [(batch.role, batch.groups[0], batch.grid.ordinals.tolist(), batch.values.filled(0).tolist(),
             batch.state.tolist())
            for batch in iter_evidence(manifest, root, replica=manifest.replica, key=manifest.binding.key,
                                       window=manifest.window, groups=groups, roles=ROLES, budget_bytes=16 << 20)]


@pytest.mark.parametrize("encoding", ["npy", "parquet-snappy"])
def test_a_generation_is_two_files_whatever_its_number_of_groups(tmp_path, encoding):
    for n_groups in (1, 40):
        _, groups, manifest = _pairs(tmp_path / str(n_groups), n_groups, encoding)
        root = tmp_path / str(n_groups)
        assert sorted(path.name for path in root.iterdir()) == [PACK, "manifest.json"]
        assert len(manifest.parts) == 2 * (1 + 2 * n_groups)
        assert (root / PACK).stat().st_size == sum(part.nbytes for part in manifest.parts)
        verify_evidence(load_evidence_manifest(root), root)
        assert len(_read(manifest, root, groups)) == 4 * n_groups


def test_a_group_read_costs_its_own_bytes_and_ignores_damage_elsewhere(tmp_path, monkeypatch):
    _, groups, manifest = _pairs(tmp_path / "e", 40)
    root = tmp_path / "e"
    expected = _read(manifest, root, groups[7:8])
    own = [part for part in manifest.parts if part.role is None or part.group == groups[7]]
    decoded = []
    decode = evidence_io._decode
    monkeypatch.setattr(evidence_io, "_decode",
                        lambda payload, part, dtype: decoded.append(len(payload)) or decode(payload, part, dtype))
    other = next(part for part in manifest.parts if part.group == groups[8])
    with open(root / PACK, "r+b") as handle:
        handle.seek(other.offset + other.nbytes - 1)
        last = handle.read(1)
        handle.seek(-1, os.SEEK_CUR)
        handle.write(bytes([last[0] ^ 1]))
    assert _read(manifest, root, groups[7:8]) == expected
    assert sum(decoded) == sum(part.nbytes for part in own)
    with pytest.raises(ValueError, match="Missing or corrupt evidence receipt"):
        _read(manifest, root, groups[8:9])
    with pytest.raises(ValueError, match="Missing or corrupt evidence receipt"):
        verify_evidence(manifest, root)


@pytest.mark.parametrize("encoding", ["npy", "parquet-snappy"])
def test_version_two_generations_are_read_with_the_same_identity_and_values(tmp_path, encoding):
    _, groups, packed = _pairs(tmp_path / "e", 5, encoding)
    root = tmp_path / "e"
    expected = _read(packed, root, groups)
    files = as_files_generation(root)
    assert len(list(root.iterdir())) == len(files.parts) + 1 and not (root / PACK).exists()
    saved = load_evidence_manifest(root)
    assert (saved.version, saved.scientific_id) == (2, packed.scientific_id) and saved.physical_id != packed.physical_id
    verify_evidence(saved, root)
    assert _read(saved, root, groups) == expected
    # A version 2 part is a whole file: bytes after it are still refused.
    with open(root / saved.parts[-1].path, "ab") as handle:
        handle.write(b"x")
    with pytest.raises(ValueError, match="Missing or corrupt evidence receipt"):
        verify_evidence(saved, root)


def _shift(parts, index, by):
    return tuple(replace(part, offset=part.offset + by) if i == index else part for i, part in enumerate(parts))


@pytest.mark.parametrize("forge", [
    lambda m: replace(m, parts=_shift(m.parts, 3, 1)),
    lambda m: replace(m, parts=_shift(m.parts, 3, -1)),
    lambda m: replace(m, parts=_shift(m.parts, 0, -1)),
    lambda m: replace(m, parts=(replace(m.parts[0], offset=None), *m.parts[1:])),
    lambda m: replace(m, parts=(replace(m.parts[0], path="../evidence.pack"), *m.parts[1:])),
    lambda m: replace(m, parts=(m.parts[1], m.parts[0], *m.parts[2:])),
    lambda m: replace(m, version=2),
], ids=["gap", "overlap", "negative", "no_offset", "other_file", "reordered", "version_two"])
def test_parts_must_tile_the_pack(tmp_path, forge):
    _, _, manifest = _pairs(tmp_path / "e", 2)
    _resign_manifest(tmp_path / "e", forge(manifest))
    with pytest.raises(ValueError, match="Invalid evidence part receipt"):
        load_evidence_manifest(tmp_path / "e")


@pytest.mark.parametrize("damage", ["truncated", "extended", "missing", "symlink"])
def test_a_damaged_pack_is_refused(tmp_path, damage):
    root = tmp_path / "e"
    _, groups, manifest = _pairs(root, 2)
    pack = root / PACK
    if damage == "truncated":
        os.truncate(pack, pack.stat().st_size - 1)
    elif damage == "extended":
        with open(pack, "ab") as handle:
            handle.write(b"x")
    else:
        pack.rename(tmp_path / "moved")
        if damage == "symlink":
            pack.symlink_to(tmp_path / "moved")
    for refused in (lambda: verify_evidence(manifest, root), lambda: _read(manifest, root, groups[:1])):
        with pytest.raises(ValueError, match="Missing or corrupt evidence receipt"):
            refused()


def test_the_pack_is_durable_before_its_manifest_names_it(tmp_path, monkeypatch):
    synced, real, save = [], os.fsync, evidence_io.atomic_json
    monkeypatch.setattr(os, "fsync", lambda fd: synced.append(os.fstat(fd)) or real(fd))

    def committed(path, data):
        flushed = [status for status in synced if stat.S_ISREG(status.st_mode)]
        assert [status.st_size for status in flushed] == [(path.parent / PACK).stat().st_size]
        save(path, data)

    monkeypatch.setattr(evidence_io, "atomic_json", committed)
    _pairs(tmp_path / "e", 3)
    assert json.loads((tmp_path / "e/manifest.json").read_text())["version"] == 3
