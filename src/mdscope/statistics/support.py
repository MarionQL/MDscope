"""Saved replica support and attainable permutation resolution."""
from collections import Counter
from pathlib import Path
from .permutation_resolution import permutation_floor

def _design_resolution(manifest):
    """Minimum attainable exact two-sided p, or a conservative draw-resolution note."""
    counts = Counter()
    for entry in manifest.get("replicate_paths", []):
        parts = Path(entry).parts
        if len(parts) == 2 and ".." not in parts:
            counts[parts[0]] += 1
    labels = {}
    for entry in manifest.get("replicate_paths", []):
        parts = Path(entry).parts
        if len(parts) == 2 and ".." not in parts:
            labels.setdefault(parts[0], set()).add(parts[1])
    tests = manifest.get("methods", {}).get("hypothesis_tests", {})
    def floor(left, right):
        # Pair identities are required: count matched labels, not the smaller size.
        matched = len(labels.get(left, set()) & labels.get(right, set()))
        return permutation_floor(counts[left], counts[right], n_matched=matched, tests=tests)
    return counts, floor


