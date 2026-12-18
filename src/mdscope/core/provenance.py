"""Content identity of saved numerical products and topologies."""
from __future__ import annotations

from hashlib import sha256
import json
from pathlib import Path


def json_digest(data):
    """SHA-256 of ``data`` as canonical JSON: sorted keys, no NaN or infinity."""
    return sha256(json.dumps(data, sort_keys=True, allow_nan=False).encode()).hexdigest()


def file_digest(path):
    """Streaming SHA-256 of a file's bytes."""
    digest = sha256()
    with Path(path).open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()
