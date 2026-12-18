"""Discover the full-state DSSP executable without running a measurement."""
import re
import shutil
import subprocess


def mkdssp_backend() -> tuple[str, str]:
    """Return the executable and its exact reported version, or fail clearly."""
    executable = shutil.which("mkdssp")
    if executable is None:
        raise ValueError("Full DSSP requires mkdssp on PATH; install dssp from conda-forge")
    try:
        result = subprocess.run([executable, "--version"], check=True, capture_output=True,
                                text=True, timeout=10)
    except (OSError, subprocess.SubprocessError) as exc:
        raise ValueError(f"Cannot query mkdssp --version: {exc}") from exc
    tokens = result.stdout.split()
    if not tokens or not re.fullmatch(r"\d+(?:\.\d+)+(?:[-+._a-zA-Z0-9]*)", tokens[-1]):
        raise ValueError(f"Unrecognized mkdssp version output: {result.stdout.strip()!r}")
    return executable, tokens[-1]
