"""Content identity of saved numerical products and topologies."""
from __future__ import annotations

from hashlib import sha256
from pathlib import Path


def file_digest(path):
    """Streaming SHA-256 of a file's bytes."""
    digest = sha256()
    with Path(path).open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()
