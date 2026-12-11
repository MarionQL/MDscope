"""Synthetic topology-census system definitions for statistics fixtures (#406).

Fixtures that write evidence without a topology census state the molecule
counts their bindings bind; each species gets a fixed synthetic signature.
"""
from hashlib import sha256

from mdscope.contracts.statistics import SystemDefinition


def census_definition(counts):
    """A ``SystemDefinition`` whose census binds ``counts`` (pairs or a mapping; zero means absent)."""
    counts = dict(counts)
    return SystemDefinition(tuple((name, n, sha256(name.encode()).hexdigest() if n else None)
                                  for name, n in counts.items()), ("names", "resnames"))
