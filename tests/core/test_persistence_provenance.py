"""Issue #28: historical imports and crash-safe output contracts."""
import hashlib
import json

import pytest

from mdscope import config
from mdscope.core import persistence, provenance


@pytest.mark.parametrize("name", ["ensure_dir", "atomic_json", "durable_bytes", "sync_directory", "sync_file"])
def test_persistence_helpers_are_owned_by_core(name):
    assert not hasattr(config, name)
    assert callable(getattr(persistence, name))


@pytest.mark.parametrize("name", ["config_hash", "environment_metadata"])
def test_provenance_helpers_are_owned_by_core(name):
    assert not hasattr(config, name)
    assert callable(getattr(provenance, name))


def test_atomic_json_roundtrip_and_replace(tmp_path):
    metadata = tmp_path / "nested" / "data.json"
    persistence.atomic_json(metadata, {"x": 1})
    persistence.atomic_json(metadata, {"x": 2})
    assert json.loads(metadata.read_text()) == {"x": 2}
    assert list(metadata.parent.iterdir()) == [metadata]


def test_failed_replace_preserves_existing_file_and_removes_temporary(tmp_path, monkeypatch):
    target = tmp_path / "saved"
    persistence.atomic_json(target, {"value": 1})
    old = target.read_bytes()

    def broken_replace(source, destination):
        raise OSError("injected replacement failure")

    monkeypatch.setattr(persistence.os, "replace", broken_replace)
    with pytest.raises(OSError, match="injected replacement failure"):
        persistence.atomic_json(target, {"value": 2})
    assert target.read_bytes() == old
    assert list(tmp_path.iterdir()) == [target]


def test_written_files_and_their_directory_are_flushed_before_they_count(tmp_path, monkeypatch):
    """A renamed file must already be on stable storage, and so must the directory entry that names it."""
    synced = []
    real = persistence.os.fsync
    monkeypatch.setattr(persistence.os, "fsync", lambda fd: synced.append(persistence.os.fstat(fd).st_mode) or real(fd))
    replaced = []
    real_replace = persistence.os.replace
    monkeypatch.setattr(persistence.os, "replace", lambda *a: replaced.append(len(synced)) or real_replace(*a))
    persistence.atomic_json(tmp_path / "checkpoint.json", {"next_part": 1})
    import stat
    assert replaced == [1] and stat.S_ISREG(synced[0]) and stat.S_ISDIR(synced[1])
    persistence.durable_bytes(tmp_path / "part", b"payload")
    assert (tmp_path / "part").read_bytes() == b"payload" and stat.S_ISREG(synced[2])
    with pytest.raises(FileExistsError):
        persistence.durable_bytes(tmp_path / "part", b"other")


def test_created_directories_are_flushed_into_their_parents(tmp_path, monkeypatch):
    synced = []
    real = persistence.sync_directory
    monkeypatch.setattr(persistence, "sync_directory", lambda path: synced.append(path) or real(path))
    target = tmp_path / "evidence" / "estimator" / "run"
    assert persistence.ensure_dir(target) == target and target.is_dir()
    # Outermost first, so each new name is durable before anything below it.
    assert synced == [tmp_path, tmp_path / "evidence", tmp_path / "evidence" / "estimator"]
    synced.clear()
    assert persistence.ensure_dir(target) == target and synced == []


def test_config_hash_matches_previous_deterministic_contract():
    obj = {"b": [2, 3], "a": {"value": 1}}
    expected = hashlib.sha256(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()[:16]
    assert provenance.config_hash(obj) == expected
    assert provenance.config_hash({"a": {"value": 1}, "b": [2, 3]}) == expected
