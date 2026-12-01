"""Stable configuration hashing and runtime environment metadata."""
from __future__ import annotations

import hashlib
import json
import platform
import subprocess
import sys
import time
from importlib import metadata
from pathlib import Path
from typing import Any


def config_hash(obj: Any) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()[:16]


def _source_identity() -> dict[str, Any]:
    """Never confuse the caller's checkout with MDscope's own source tree."""
    root = Path(__file__).resolve().parents[3]
    if not (root / ".git").exists():
        return {"git_commit": None, "git_dirty": None,
                "git_unavailable_reason": "MDscope is installed outside a git checkout"}
    try:
        commit = subprocess.check_output(
            ["git", "-C", str(root), "rev-parse", "HEAD"],
            text=True, stderr=subprocess.DEVNULL,
        ).strip()
        changes = subprocess.check_output(
            ["git", "-C", str(root), "status", "--porcelain", "--untracked-files=no"],
            text=True, stderr=subprocess.DEVNULL,
        )
    except (OSError, subprocess.CalledProcessError) as exc:
        return {"git_commit": None, "git_dirty": None,
                "git_unavailable_reason": f"Cannot inspect MDscope source checkout: {type(exc).__name__}"}
    return {"git_commit": commit, "git_dirty": bool(changes.strip()),
            "git_unavailable_reason": None}


def _installed_version(distribution: str) -> str | None:
    try:
        return metadata.version(distribution)
    except metadata.PackageNotFoundError:
        return None


def environment_metadata() -> dict[str, Any]:
    versions = {
        key: _installed_version(distribution)
        for key, distribution in (
            ("mdscope", "mdscope"), ("mdanalysis", "MDAnalysis"),
            ("numpy", "numpy"), ("pandas", "pandas"), ("pyarrow", "pyarrow"),
            ("pyyaml", "PyYAML"), ("matplotlib", "matplotlib"),
            ("freesasa", "freesasa"),
        )
    }
    return {
        "created_unix": time.time(),
        "python": sys.version,
        "platform": platform.platform(),
        "hostname": platform.node(),
        "dependency_versions": versions,
        "mdanalysis": versions["mdanalysis"],  # Retain legacy metadata consumer.
        **_source_identity(),
    }


def file_digest(path):
    """Streaming content identity for saved numerical products and topologies."""
    from hashlib import sha256
    from pathlib import Path
    digest = sha256()
    with Path(path).open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def validate_numerical_provenance(rep, repout):
    """Reject changed attested inputs before any numerical product can mutate."""
    path = Path(repout) / 'numerical_provenance.json'
    if not path.is_file():
        return
    previous = json.loads(path.read_text())
    topology, trajectory = Path(rep.topology), Path(rep.trajectory)
    # A saved-only recovery with removed inputs remains valid; it cannot run
    # new trajectory producers, which already require the source files.
    if topology.is_file() and previous['topology_sha256'] != file_digest(topology):
        raise ValueError('Attested topology identity changed; existing numerical products were preserved')
    if trajectory.is_file():
        stat = trajectory.stat()
        source = {'path':str(trajectory.resolve()),'size':stat.st_size,'mtime_ns':stat.st_mtime_ns}
        if previous['trajectory_source'] != source:
            raise ValueError('Attested trajectory identity changed; existing numerical products were preserved')


def write_numerical_provenance(rep, cfg, repout):
    """Attest inputs while they are available, without reading trajectory bytes.

    A trajectory source is identified by its resolved path and filesystem
    metadata. This deliberately rejects unverified copies during integration.
    Missing inputs never acquire a guessed or backfilled identity.
    """
    from pathlib import Path
    import pandas as pd
    from .persistence import atomic_json
    path = Path(repout) / 'numerical_provenance.json'
    topology, trajectory = Path(rep.topology), Path(rep.trajectory)
    if not topology.is_file() or not trajectory.is_file():
        return
    stat = trajectory.stat()
    source = {'path': str(trajectory.resolve()), 'size': stat.st_size, 'mtime_ns': stat.st_mtime_ns}
    if path.is_file():
        previous = json.loads(path.read_text())
        if previous['topology_sha256'] != file_digest(topology) or previous['trajectory_source'] != source:
            raise ValueError('Numerical input identities changed; cannot attest mixed saved products')
    grids = {}
    # Preserve actual grids (including irregular/partial windows), never infer
    # coverage from the requested stride alone.
    from pyarrow.parquet import read_schema
    from hashlib import sha256
    for folder in ('summary', 'profiles', 'extensions', 'interactions'):
        for product in sorted((Path(repout) / folder).rglob('*.parquet')):
            if 'time_ps' not in read_schema(product).names:
                continue
            times = pd.read_parquet(product, columns=['time_ps']).time_ps.drop_duplicates().sort_values()
            grids[product.relative_to(repout).as_posix()] = {
                'n_times': len(times), 'time_grid_sha256': sha256(times.to_numpy(dtype='<f8').tobytes()).hexdigest(),
                'start_ps': float(times.min()) if len(times) else None,
                'end_ps': float(times.max()) if len(times) else None,
            }
    atomic_json(path, {'schema_version': 1, 'condition': rep.system, 'replica': rep.label,
                      'topology_sha256': file_digest(topology), 'trajectory_source': source,
                      'sampling': cfg.get('sampling', {}), 'time_grids': grids,
                      'base_units': {'time': 'ps', 'length': 'angstrom'},
                      'environment': environment_metadata()})
