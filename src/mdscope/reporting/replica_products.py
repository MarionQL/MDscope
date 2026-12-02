"""Receipt-tracked reads of saved replica products."""

import os
from pathlib import Path

import numpy as np
import pandas as pd

from ..statistics.evidence import file_digest


def replica_paths(products, manifest, systems):
    """Resolve saved output paths against the project root, preserving populations."""
    project = products.folder.parent.parent.resolve()
    population = (manifest.payload or {}).get("replica_population", {})
    for relative in (manifest.payload or {}).get("replicate_paths", []):
        source = Path(relative)
        # Manifests are saved-data inputs. Do not allow a compromised relative
        # path or symlink to read files outside the project generation.
        if source.is_absolute() or ".." in source.parts:
            raise ValueError(f"Unsafe saved replica path: {relative}")
        path = (project / source).resolve()
        if not path.is_relative_to(project):
            raise ValueError(f"Saved replica path escapes project: {relative}")
        matches = [system for system in population if path.name in population.get(system, [])
                   and system in source.parts]
        if len(matches) != 1:
            raise ValueError(f"Ambiguous saved replica output identity: {relative}")
        if matches[0] in systems:
            yield matches[0], path.name, path


def read_replica(products, path, *, arrays=False):
    """Track a numerical file outside statistics without changing its numerical receipt."""
    name = os.path.relpath(path, products.folder)
    before = file_digest(path)
    if arrays:
        with np.load(path, allow_pickle=False) as archive:
            value = {key: archive[key].copy() for key in archive.files}
    else:
        value = pd.read_parquet(path)
    if file_digest(path) != before:
        raise ValueError(f"Saved replica product changed: {path}")
    products.digests[name] = before
    return value


def replica_source(products, path):
    """Record missing expected products so their later arrival invalidates figures."""
    name = os.path.relpath(path, products.folder)
    if not path.is_file():
        products.digests[name] = None
        return False
    return True


def read_json_product(products, path):
    """Read metadata with the same content-stability guarantee as numerical products."""
    import json

    name = os.path.relpath(path, products.folder)
    before = file_digest(path)
    value = json.loads(path.read_text())
    if file_digest(path) != before:
        raise ValueError(f"Saved metadata changed: {path}")
    products.digests[name] = before
    return value


def load_saved_array(products, path):
    """Read an immutable NPY through a memory map; track its content identity.

    Figure painters should slice frames/sites rather than materialize the
    complete matrix. The publication transaction independently re-hashes it.
    """
    source = Path(path)
    name = os.path.relpath(source, products.folder)
    before = file_digest(source)
    value = np.load(source, mmap_mode="r", allow_pickle=False)
    if file_digest(source) != before:
        raise ValueError(f"Saved array changed during read: {source}")
    if name in products.digests and products.digests[name] != before:
        raise ValueError(f"Saved array changed between views: {source}")
    products.digests[name] = before
    return value
