"""Unfiltered points, the exact section 5 occupancy screen and bounded inference of contact-family products.

Every group of every compared system gets its replica, equal-replica system
and optional direct contrast points. Only a pairwise result shape is an
interaction identity: both axes are entities (residues or bonded molecular
types), or a bridge's target pair and bridge type. Such a group is screened,
before any draw, on the same evidence's binary presence of that identity on
complete support, and only qualifying identities receive temporal and
replica-cluster draws. A union axis (selection-wide totals, participation
profiles, nonpair coordination of a union target) is not screened and keeps
its inference. Inference reuses ``infer_scalar``, whose draws are keyed by
canonical draw coordinates, never by tile, batch or orientation, so tiling
and reversal leave every record unchanged.
"""

from collections import Counter, defaultdict
from dataclasses import asdict
from fractions import Fraction
import json

import numpy as np

from ..core.resources import available_bytes
from ..errors import needs
from ..contracts.measurements import estimator_definition
from ..contracts.outputs import ObservationState
from ..contracts.statistics import InferencePolicy
from ..core.evidence_io import iter_evidence
from .common import (covered_contrasts, KEY_BYTES, RECORD_BYTES, admit_input, check_contrasts, system_windows,
                     contrast_record_bytes, ratio_linearization, ratio_of_sums, validate_policy)
from .scalar import infer_scalar
from .selection import SCREEN_THRESHOLD, occupancy_union

# Frame numerator and denominator roles of each estimator, shared with the
# derived reducers' linear observables (#368). A frame's estimate
# is the product of its numerator roles over the product of its denominator
# roles (one when there are none), averaged over observed frames; estimators
# in _RATIO_OF_SUMS instead divide the sums.
FRAME_TERMS = {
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
    # Coordination products (section 4). Occupancy, connected fraction and unique
    # H-bonded partners are equal-target means: each frame's summed per-target
    # evidence over the eligible target population (one for a union or residue).
    "coordination_count": (("unique_partner_count",), ()),
    "normalized_coordination_count": (("unique_partner_count",), ("site_population",)),
    "coordination_occupancy": (("occupied_target_count",), ("target_population",)),
    "connected_partner_fraction": (("connected_fraction_sum",), ("target_population",)),
    "residue_occlusion": (("touched_site_count",), ("site_population",)),
    "unique_hbonded_partner_count": (("unique_partner_count",), ("target_population",)),
    "shared_entity_bridge_occupancy": (("shared_presence",), ()),
}
# The role whose nonzero frame value is the identity's binary presence under the
# same criterion: a target (or any target entity of a population) with at least
# one partner (or touched site) of the type is that target × type identity in
# contact; a bridge is its own presence.
_PRESENCE = {"coordination_count": "unique_partner_count", "normalized_coordination_count": "unique_partner_count",
             "coordination_occupancy": "occupied_target_count", "connected_partner_fraction": "unique_partner_count",
             "residue_occlusion": "touched_site_count", "unique_hbonded_partner_count": "unique_partner_count",
             "shared_entity_bridge_occupancy": "shared_presence"}
# Bytes per frame, summed over replicas, of one group's inference: its retained
# per-frame estimates and block prefixes (16), the larger of one replica's role
# products and quotient or its autocorrelation FFT buffers (96), and one
# resampled copy of a ratio's frame pairs (16).
INFERENCE_FRAME_BYTES = 128
# Denominators that vary with the frame's events need the ratio of sums.
_RATIO_OF_SUMS = frozenset({"contact_pair_enrichment"})


def group_inventory(manifests):
    """Pair identities by system; every replica of one system must publish the same canonical identities.

    Producers label residues ``chain:RESNAME:resid`` and bonded species by
    type, and unordered pairs in label order, so equal identities across
    replicas are the same biological pair whatever the topology order.
    """
    identities = {}
    for replica, manifest in manifests.items():
        groups = frozenset(stream.group for stream in manifest.streams)
        if identities.setdefault(replica[0], groups) != groups:
            raise ValueError(f"Pair identities differ between replicas of {replica[0]}; "
                             f"{replica} does not correspond to its system")
    return identities


def _read_tile(manifest, root, replica, key, window, tile, roles, budget):
    """Window-projected frame times, states and role values of the tile's groups in one replica.

    Stripes are decoded one lease at a time straight into arrays sized by the
    manifest's frame count, so the tile is held once, with one time column per
    replica; no stripe list or concatenated copy is kept.
    """
    present = {stream.group for stream in manifest.streams}
    read = tuple(group for group in tile if group in present)
    # A group outside this replica's grouping is an absent population, on the replica's own frames.
    probe = read or (manifest.streams[0].group,)
    size = manifest.frames.stop - manifest.frames.start
    times = np.empty(size)
    state = {group: np.empty(size, np.uint8) for group in read}
    values = {(group, role): np.empty(size) for group in read for role in roles}
    used, stop = {}, 0
    for batch in iter_evidence(manifest, root, replica=replica, key=key, window=window, groups=probe,
                               roles=roles if read else roles[:1], budget_bytes=budget):
        group = batch.groups[0]
        start = used.get((group, batch.role), 0)
        stop = start + len(batch.grid.time_ps)
        used[group, batch.role] = stop
        times[start:stop] = batch.grid.time_ps
        if read:
            state[group][start:stop] = batch.state[:, 0]
            values[group, batch.role][start:stop] = batch.values[:, 0].filled(0)
        # Release this read lease before the next stripe is decoded.
        del batch
    if not stop:
        raise ValueError(f"Replica {replica} has no sampled frame in the inference window "
                         f"[{window.start_ps}, {window.stop_ps}] ps")
    times = times[:stop]
    out = {}
    for group in tile:
        if group not in present:
            out[group] = (times, np.full(stop, ObservationState.ABSENT_POPULATION, np.uint8), None)
        else:
            out[group] = (times, state[group][:stop], {role: values[group, role][:stop] for role in roles})
    return out


def pair_shaped(request):
    """Whether the request's groups are interaction identities that the occupancy screen applies to."""
    kinds = json.loads(dict(request.criterion_values)["axis_kinds"])
    return "union" not in kinds


def presence_occupancy(series, presence):
    """Exact replica occupancy on complete support; ``False`` for an absent population."""
    _, state, values = series
    if values is None or np.all(state == ObservationState.ABSENT_POPULATION):
        return False
    if not np.all(state == ObservationState.OBSERVED):
        return None
    return Fraction(int(np.count_nonzero(values[presence])), len(state))


def screen_occupancies(replicas, occupancies, threshold=SCREEN_THRESHOLD):
    """Equal-replica system occupancies for the union screen; absent systems are left out."""
    systems = defaultdict(list)
    for replica in replicas:
        systems[replica[0]].append(occupancies[replica])
    mapping = {}
    for system, values in systems.items():
        if all(value is False for value in values):
            continue
        resolved = all(isinstance(value, Fraction) for value in values)
        mapping[system] = sum(values) / len(values) if resolved else None
    return occupancy_union(mapping, threshold=threshold)


def frame_terms(values, terms):
    """One frame quotient's numerator and denominator: products of its ``FRAME_TERMS`` roles (one when none)."""
    numerator = np.prod([values[role] for role in terms[0]], axis=0)
    denominator = (np.prod([values[role] for role in terms[1]], axis=0) if terms[1]
                   else np.ones(len(numerator)))
    return numerator, denominator


def _frame_values(series, terms, ratio):
    """Per-frame estimate inputs: NaN off observed support, or (numerator, denominator) columns."""
    _, state, values = series
    observed = state == ObservationState.OBSERVED
    if values is None:
        return np.full((len(state), 2) if ratio else len(state), np.nan)
    numerator, denominator = frame_terms(values, terms)
    if ratio:
        return np.where(observed[:, None], np.column_stack([numerator, denominator]), np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(observed & (denominator > 0), numerator / denominator, np.nan)


def infer_pairwise(request, sources, policy=InferencePolicy(), *, contrasts=(), threshold=SCREEN_THRESHOLD,
                   budget_bytes=None, tile_groups=256, incompatible=None):
    """Yield every group's unfiltered records, with inference unless a pairwise identity is screened out.

    ``sources`` maps each replica to its ``contracts.statistics.ReplicaSource``
    and is admitted by ``common.admit_input``. Groups are the union over
    systems of their canonical pair identities; a system without a group has
    an absent population there. Records of a pairwise group carry its screen
    status, ``qualified``, ``screened``, ``unresolved`` or ``unavailable``;
    groups with a union axis are ``not_applicable`` and always inferred.
    ``tile_groups`` bounds the groups decoded together and never changes a
    record. A replica without a frame in the common window is refused.
    """
    budget_bytes = available_bytes(budget_bytes)
    if request.key.estimator_id not in FRAME_TERMS:
        raise ValueError("Pair inference requires an exact contact or hydrogen-bond pair or coordination request")
    validate_policy(policy)
    if type(tile_groups) is not int or tile_groups < 1:
        raise ValueError("Pair tiles need at least one group")
    manifests, systems, read_budget, available = admit_input(request, sources, budget_bytes)
    group_inventory(manifests)
    contrasts = check_contrasts(contrasts, systems)
    definition = estimator_definition(request.key.estimator_id)
    terms = FRAME_TERMS[definition.id]
    ratio = definition.id in _RATIO_OF_SUMS
    screened = pair_shaped(request)
    presence = _PRESENCE.get(definition.id, "pair_presence")
    roles = tuple(dict.fromkeys(((presence,) if screened else ()) + terms[0] + terms[1]))
    windows = system_windows(manifests, policy)
    contrasts = covered_contrasts(contrasts, windows, incompatible)
    frames = sum(m.frames.stop - m.frames.start for m in manifests.values())
    # After reserving the projected reader, the remaining allowance holds what
    # is live while a group is inferred, across all replicas: one time column, every
    # tile group's states and role values, the inferred group's scratch
    # (INFERENCE_FRAME_BYTES per frame), its replica, system and one contrast's draw
    # distributions and its records (contrast records while held) with their draw coordinates.
    per_group = frames * (1 + 8 * len(roles))
    largest = max(Counter(replica[0] for replica in manifests).values())
    fixed = (8 * frames + INFERENCE_FRAME_BYTES * frames
             + 32 * policy.draw_budget * (len(manifests) + len(systems) + 1)
             + RECORD_BYTES * (len(manifests) + len(systems)) + contrast_record_bytes(contrasts) + KEY_BYTES * largest * largest)
    if fixed + per_group > available:
        raise ValueError(needs("One pair group's evidence and draws", fixed + per_group, available)
                         + "; run with more memory, "
                         "lower the draw count or narrow the inference window")
    tile_groups = min(tile_groups, (available - fixed) // per_group)
    identity = (asdict(request.key), asdict(policy),
                [(r, m.scientific_id, asdict(systems[r[0]])) for r, m in manifests.items()])
    groups = sorted({stream.group for m in manifests.values() for stream in m.streams})
    for start in range(0, len(groups), tile_groups):
        tile = tuple(groups[start:start + tile_groups])
        loaded = {replica: _read_tile(manifest, sources[replica].root, replica, request.key, windows[replica[0]], tile,
                                      roles,
                                      read_budget)
                  for replica, manifest in manifests.items()}
        for group in tile:
            # Each group's columns leave the tile as it is inferred and are released with its records.
            columns = {replica: loaded[replica].pop(group) for replica in manifests}
            screen = (screen_occupancies(manifests, {r: presence_occupancy(columns[r], presence) for r in manifests},
                                         threshold) if screened else None)
            yield from infer_scalar(request.key, group, definition.units, windows,
                                    _group_series(manifests, columns, terms, ratio), policy, identity,
                                    contrasts, nonlinear=ratio_of_sums if ratio else None,
                                    diagnostics=ratio_linearization if ratio else None, screen=screen)
            del columns
        # The completed tile is released before the next one is decoded.
        del loaded


def _group_series(manifests, columns, terms, ratio):
    """One group's per-replica frame estimates, computed as ``infer_scalar`` reaches each replica."""
    for replica, manifest in manifests.items():
        times, state, _ = columns[replica]
        yield (replica, times, _frame_values(columns[replica], terms, ratio), state,
               manifest.grid_sha256, manifest.scientific_id)
