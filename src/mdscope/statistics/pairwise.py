"""Unfiltered pair points, the exact section 5 occupancy screen and bounded pair inference.

Every eligible pair identity of every compared system gets its replica,
equal-replica system and optional direct contrast points. The screen is
computed from the same evidence's binary pair presence on complete support,
before any draw, and only qualifying identities receive temporal and
replica-cluster draws. Inference reuses ``infer_scalar``: draws are keyed by
the identity, group and replica or system, never by tile or orientation, so
tiling and reversal leave every record unchanged.
"""

from collections import defaultdict
from dataclasses import asdict, dataclass
from fractions import Fraction
from pathlib import Path

import numpy as np

from ..contracts.measurements import estimator_definition
from ..contracts.outputs import EvidenceBinding, ObservationState, PhysicalWindow
from ..contracts.statistics import InferencePolicy
from ..core.evidence_io import iter_evidence, load_evidence_manifest, verify_evidence
from .scalar import infer_scalar
from .selection import SCREEN_THRESHOLD, occupancy_union

# Frame numerator and denominator roles of each screened pair estimator. A
# replica estimate is Σ numerator / Σ denominator over its observed frames; a
# product of roles multiplies them, and no denominator role means one per frame.
_TERMS = {
    "contact_occupancy": (("pair_presence",), ()),
    "hydrogen_bond_occupancy": (("pair_presence",), ()),
    "contact_count": (("physical_pair_count",), ()),
    "atom_pair_contact_count": (("atom_pair_count",), ()),
    "hydrogen_bond_count": (("triplet_count",), ()),
    "contact_neighbors_per_entity": (("incidence_count",), ("incidence_population",)),
    "hbonded_neighbors_per_entity": (("incidence_count",), ("incidence_population",)),
    "hbonds_per_reference_entity": (("triplet_incidence",), ("incidence_population",)),
    # Observed contact share / possible-pair share: (C_ab P_total) / (C_total P_ab).
    "contact_pair_enrichment": (("physical_pair_count", "possible_total"),
                                ("contact_total", "observed_possible_pairs")),
}
PAIR_SCREENED_ESTIMATORS = frozenset(_TERMS)
# Denominators that vary with the frame's events need the ratio of sums.
_RATIO_OF_SUMS = frozenset({"contact_pair_enrichment"})


@dataclass(frozen=True)
class PairSource:
    """One replica's saved pair evidence and its system's configured scientific definition."""

    root: Path
    binding: EvidenceBinding
    definition: str


def _admit(request, sources, policy, read_budget):
    if (request.key.estimator_id not in _TERMS or request.key.scientific_id != request.scientific_fingerprint()
            or not sources):
        raise ValueError("Pair inference requires an exact screened pair request and its evidence")
    if (any(type(n) is not int or n < 1 for n in (policy.draws, policy.min_effective, policy.min_blocks))
            or (policy.block_frames is not None and (type(policy.block_frames) is not int or policy.block_frames < 1))
            or type(policy.seed) is not int or policy.seed < 0):
        raise ValueError("Invalid pair resampling policy")
    manifests, definitions, axes = {}, {}, set()
    for replica, source in sorted(sources.items()):
        manifest = load_evidence_manifest(source.root)
        if (manifest.binding != source.binding or manifest.replica != replica or manifest.binding.key != request.key
                or manifest.coordinate_role != "source" or manifest.dependencies):
            raise ValueError(f"Incompatible saved pair evidence for {replica}")
        if not source.definition or definitions.setdefault(replica[:2], source.definition) != source.definition:
            raise ValueError(f"Incompatible scientific pair definitions within {replica[:2]}")
        axes.add(manifest.binding.grouping_axes)
        verify_evidence(manifest, source.root, budget_bytes=read_budget)
        manifests[replica] = manifest
    if len(axes) != 1:
        raise ValueError("Compared pair evidence must share its grouping axes")
    return manifests, definitions


def _read_tile(manifest, root, replica, key, window, tile, roles, budget):
    """Window-projected frame times, states and role values of the tile's groups in one replica."""
    present = {stream.group for stream in manifest.streams}
    # A group outside this replica's grouping is an absent population, on the replica's own frames.
    probe = tuple(group for group in tile if group in present) or (manifest.streams[0].group,)
    parts = defaultdict(list)
    for batch in iter_evidence(manifest, root, replica=replica, key=key, window=window, groups=probe,
                               roles=roles, budget_bytes=budget):
        parts[batch.groups[0], batch.role].append((batch.grid.time_ps.copy(), batch.state[:, 0].copy(),
                                                   batch.values[:, 0].filled(0).astype(float)))
    out = {}
    for group in tile:
        if group not in present:
            times = np.concatenate([t for t, _, _ in parts[probe[0], roles[0]]])
            out[group] = (times, np.full(len(times), ObservationState.ABSENT_POPULATION, np.uint8), None)
            continue
        times = np.concatenate([t for t, _, _ in parts[group, roles[0]]])
        state = np.concatenate([s for _, s, _ in parts[group, roles[0]]])
        out[group] = (times, state, {role: np.concatenate([v for _, _, v in parts[group, role]]) for role in roles})
    return out


def _occupancy(series):
    """Exact replica occupancy on complete support; ``False`` for an absent population."""
    _, state, values = series
    if values is None or np.all(state == ObservationState.ABSENT_POPULATION):
        return False
    if not np.all(state == ObservationState.OBSERVED):
        return None
    return Fraction(int(values["pair_presence"].sum()), len(state))


def _screen(replicas, occupancies, threshold):
    """Equal-replica system occupancies for the union screen; absent systems are left out."""
    systems = defaultdict(list)
    for replica in replicas:
        systems[replica[:2]].append(occupancies[replica])
    mapping = {}
    for system, values in systems.items():
        if all(value is False for value in values):
            continue
        resolved = all(isinstance(value, Fraction) for value in values)
        mapping[system] = sum(values) / len(values) if resolved else None
    return occupancy_union(mapping, threshold=threshold)


def _frame_values(series, terms, ratio):
    """Per-frame estimate inputs: NaN off observed support, or (numerator, denominator) columns."""
    _, state, values = series
    observed = state == ObservationState.OBSERVED
    if values is None:
        return np.full((len(state), 2) if ratio else len(state), np.nan)
    numerator = np.prod([values[role] for role in terms[0]], axis=0)
    denominator = np.prod([values[role] for role in terms[1]], axis=0) if terms[1] else np.ones(len(state))
    if ratio:
        return np.where(observed[:, None], np.column_stack([numerator, denominator]), np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(observed & (denominator > 0), numerator / denominator, np.nan)


def _ratio(values):
    total = values[:, 1].sum()
    return values[:, 0].sum() / total if total > 0 else np.nan


def _linearized(values):
    """The ratio's linearization, whose autocorrelation sets the block length."""
    return (values[:, 0] - np.nan_to_num(_ratio(values[np.isfinite(values).all(axis=1)])) * values[:, 1],)


def infer_pairwise(request, sources, policy=InferencePolicy(), *, contrast=None, threshold=SCREEN_THRESHOLD,
                   budget_bytes=64 << 20, tile_groups=256):
    """Yield every pair identity's unfiltered records, with inference only where the screen qualifies.

    ``sources`` maps each replica to its ``PairSource``. Groups are the union
    over all replicas; a replica without a group has an absent population
    there. Records of each group carry its screen status: ``qualified``,
    ``screened``, ``unresolved`` or ``unavailable``. ``tile_groups`` bounds
    the groups decoded together and never changes a record.
    """
    read_budget = budget_bytes // 2
    manifests, definitions = _admit(request, sources, policy, read_budget)
    if contrast is not None and (len(contrast) != 2 or len(set(contrast)) != 2 or set(contrast) != set(definitions)):
        raise ValueError("Choose two explicitly configured independent systems")
    if type(tile_groups) is not int or tile_groups < 1:
        raise ValueError("Pair tiles need at least one group")
    definition = estimator_definition(request.key.estimator_id)
    terms = _TERMS[definition.id]
    ratio = definition.id in _RATIO_OF_SUMS
    roles = tuple(dict.fromkeys(("pair_presence", *terms[0], *terms[1])))
    starts, stops = [m.window.start_ps for m in manifests.values()], [m.window.stop_ps for m in manifests.values()]
    if policy.window_ps is not None:
        requested = PhysicalWindow(*policy.window_ps)
        starts.append(requested.start_ps)
        stops.append(requested.stop_ps)
    window = PhysicalWindow(max(starts), min(stops))
    frames = sum(m.frames.stop - m.frames.start for m in manifests.values())
    # Decoded roles, state, times and scalar per-frame scratch of one group across replicas.
    per_group = frames * (17 * len(roles) + 64) + 32 * policy.draws * (len(manifests) + len(definitions) + 1)
    if per_group > read_budget:
        raise ValueError("One pair group's evidence and draws exceed the inference budget")
    tile_groups = min(tile_groups, read_budget // per_group)
    identity = (asdict(request.key), asdict(window), asdict(policy),
                [(r, m.scientific_id, definitions[r[:2]]) for r, m in manifests.items()])
    groups = sorted({stream.group for m in manifests.values() for stream in m.streams})
    for start in range(0, len(groups), tile_groups):
        tile = tuple(groups[start:start + tile_groups])
        loaded = {replica: _read_tile(manifest, sources[replica].root, replica, request.key, window, tile, roles,
                                      read_budget)
                  for replica, manifest in manifests.items()}
        for group in tile:
            screen = _screen(manifests, {r: _occupancy(loaded[r][group]) for r in manifests}, threshold)

            def series(group=group, loaded=loaded):
                for replica, manifest in manifests.items():
                    times, state, _ = loaded[replica][group]
                    yield (replica, times, _frame_values(loaded[replica][group], terms, ratio), state,
                           manifest.grid_sha256, manifest.scientific_id)

            yield from infer_scalar(request.key, group, definition.units, window, series(), policy, identity,
                                    contrast, nonlinear=_ratio if ratio else None,
                                    diagnostics=_linearized if ratio else None, screen=screen)
