"""Durable, atomic filesystem output helpers.

Recovery state (checkpoints, receipts) and immutable evidence are written so
that a completed write survives a crash: each file is flushed to stable
storage before it is renamed into place, and the directory holding the new
name is flushed after the rename. Without that, a node failure shortly after
a commit can leave a renamed but empty file.
"""
from __future__ import annotations

import errno
import json
import os
import tempfile
from pathlib import Path
from typing import Any

# Filesystems that cannot flush a directory descriptor report one of these; the rename itself still happened.
_UNSUPPORTED_DIRECTORY_SYNC = {errno.EINVAL, errno.ENOTSUP, errno.EOPNOTSUPP, errno.EBADF, errno.EISDIR}


def ensure_dir(path: str | Path) -> Path:
    """Create ``path`` and its missing ancestors, each durably recorded in its parent.

    A durable commit flushes only the directory holding the new name, so a
    directory created on the way must itself be flushed into its parent, or a
    crash can lose the whole subtree with the committed file in it.
    """
    path = Path(path)
    missing = []
    while not path.exists() and path.parent != path:
        missing.append(path)
        path = path.parent
    for directory in reversed(missing):
        directory.mkdir(exist_ok=True)
        sync_directory(directory.parent)
    return missing[0] if missing else path


def sync_directory(path: str | Path) -> None:
    """Flush a directory's entries (names created, renamed or removed in it) to stable storage."""
    try:
        fd = os.open(path, os.O_RDONLY | getattr(os, "O_DIRECTORY", 0))
    except OSError as exc:
        if exc.errno in _UNSUPPORTED_DIRECTORY_SYNC:
            return
        raise
    try:
        os.fsync(fd)
    except OSError as exc:
        if exc.errno not in _UNSUPPORTED_DIRECTORY_SYNC:
            raise
    finally:
        os.close(fd)


def sync_file(path: str | Path) -> None:
    """Flush an already written file's contents to stable storage."""
    with open(path, "rb") as handle:
        os.fsync(handle.fileno())


def durable_bytes(path: str | Path, data) -> None:
    """Write a new file and flush its contents to stable storage before returning."""
    with open(path, "xb") as handle:
        handle.write(data)
        handle.flush()
        os.fsync(handle.fileno())


def atomic_json(path: str | Path, obj: Any) -> None:
    """Replace ``path`` with ``obj`` as JSON; a crash leaves either the old or the complete new file."""
    path = Path(path)
    ensure_dir(path.parent)
    fd, tmp = tempfile.mkstemp(prefix=path.name, dir=path.parent)
    try:
        with os.fdopen(fd, "w") as handle:
            json.dump(obj, handle, indent=2, default=str)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, path)
        sync_directory(path.parent)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)
