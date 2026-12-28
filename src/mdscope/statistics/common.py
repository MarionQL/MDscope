"""Shared replica admission and deterministic, coordinate-keyed moving-block draws.

``admit_replicas`` is the one admission of saved evidence for every inference
family: exact request and binding receipts, equivalent system definitions and
bound populations within each system, and verified evidence. Cross-replica
correspondence is equality of the canonical group identities producers
publish; estimators add only their own evidence-shape checks.
"""

import hashlib
import json

import numpy as np

from ..contracts.outputs import PhysicalWindow
from ..core.evidence_io import load_evidence_manifest, manifest_decode_bytes, manifest_retained_bytes, projected_read_bytes, verify_evidence


def check_contrasts(contrasts, systems):
    """Refuse direct contrasts unless each names two distinct systems whose evidence is being inferred.

    ``contrasts`` is a tuple of ordered ``(reference, target)`` pairs, empty
    for none. Any number of systems and contrasts may be inferred together:
    each system's mean and draws are keyed by its own name, window and
    replicas, and each contrast reads only its two systems over the window
    they share, so neither the other systems nor the other contrasts change it. An ordered pair may appear once; its reversal is a
    distinct ordered contrast projected from the same canonical record.
    """
    contrasts = tuple(contrasts)
    if any(len(pair) != 2 or len(set(pair)) != 2 or not set(pair) <= set(systems) for pair in contrasts):
        raise ValueError("Choose two explicitly configured independent systems for each contrast; the saved "
                         f"evidence holds {', '.join(sorted(map(str, systems)))}")
    if len(set(map(tuple, contrasts))) != len(contrasts):
        raise ValueError("An ordered contrast is requested more than once")
    return tuple(map(tuple, contrasts))


# Bytes per replica, system or contrast record (fields, receipts and windows),
# and per draw coordinate key of a system's occurrence × replica streams.
RECORD_BYTES, KEY_BYTES = 4096, 256


def contrast_record_bytes(contrasts):
    """Bytes of the contrast records held at once: the one being built and every one awaiting its reversal.

    ``scalar.direct_contrasts`` keeps a canonical record only while the
    reverse order of its pair is still to be yielded, so at most the pairs
    requested in both orders are held besides the current one.
    """
    pairs = {tuple(pair) for pair in contrasts}
    reversed_ = sum((target, reference) in pairs for reference, target in pairs) // 2
    return RECORD_BYTES * (bool(pairs) + reversed_)


def compatible_contrasts(contrasts, signatures, reason, incompatible=None):
    """Keep the contrasts whose two systems share one between-system signature.

    ``signatures`` maps each system that has the group to what a direct
    comparison needs equal (site chemistry, fit correspondence and site
    population); a system missing from it does not publish the group, and
    a contrast of two such systems does not compare the group at all, so it
    is neither inferred nor reported. An empty signature is an absent
    population, comparable with any system.
    Another contrast is passed to ``incompatible(pair, reason)``, or refused
    when no reporter is given. System estimates are unaffected either way.
    """
    kept = []
    for reference, target in contrasts:
        if reference not in signatures and target not in signatures:
            continue
        if reference not in signatures or target not in signatures:
            compatible = False
        else:
            left, right = signatures[reference], signatures[target]
            compatible = not left or not right or left == right
        if compatible:
            kept.append((reference, target))
        elif incompatible is None:
            raise ValueError(reason)
        else:
            incompatible((reference, target), reason)
    return tuple(kept)


def validate_policy(policy):
    """Refuse resampling settings that cannot define a reproducible draw."""
    if (any(type(n) is not int or n < 1 for n in (policy.draw_budget, policy.min_effective, policy.min_blocks))
            or (policy.block_frames is not None and (type(policy.block_frames) is not int or policy.block_frames < 1))
            or type(policy.seed) is not int or policy.seed < 0):
        raise ValueError("Invalid inference resampling policy")


# Saved manifests, from JSON file sizes (qualification measurements at c62516a1581c1a98072248044d09f986891f1ec4):
# - persistent: a retained manifest (receipts and part inventory) and the inventory iter_evidence
#   holds while its column decodes, measured at most 0.75 of 16 KiB + 5 bytes per file byte;
# - transient: one whole decode (admit_replicas' load or iter_evidence's per-column staleness
#   reload, with its own inventory and digest scratch), measured at most 0.81 of 16 KiB + 10
#   bytes per file byte (Python 3.11; 0.47 on 3.12 and 3.13). It overlaps no decoded stripe.
def admit_inputs(kind, inputs, budget_bytes, *, manifests_reserved=False):
    """Reserve retained manifests, then reuse verification space for projection and numerical work.

    All parents coexist, but only one reload or projected stripe is live at once.
    The retained manifest estimate also covers inventories used while projecting.
    """
    sources = [source for _, group in inputs for source in group.values()]
    persistent = 0 if manifests_reserved else sum(manifest_retained_bytes(source.root) for source in sources)
    reload = max((manifest_decode_bytes(source.root, source.binding.key) for source in sources), default=0)
    remaining = budget_bytes - persistent
    if remaining < reload:
        raise ValueError(f"{kind} inference is refused before its parent manifests are loaded: its retained "
                         f"manifests need {persistent:,} bytes of memory beside a {reload:,}-byte decoder lease "
                         f"but {budget_bytes:,} are available in all; run with more memory")
    admitted = {parent.key: admit_replicas(parent, group, budget_bytes=remaining) for parent, group in inputs}
    lease = max(projected_read_bytes(manifest, group[replica].root)
                for parent, group in inputs for replica, manifest in admitted[parent.key][0].items())
    if lease > remaining:
        raise ValueError(f"{kind} projection needs {lease:,} bytes of memory beside the retained manifests, "
                         f"but only {remaining:,} are available; run with more memory")
    return admitted, lease, remaining - lease


def admit_input(request, sources, budget_bytes, *, manifests_reserved=False):
    """Return verified replicas, definitions, reader capacity and remaining numerical space."""
    admitted, lease, available = admit_inputs(request.key.estimator_id, [(request, sources)], budget_bytes,
                                              manifests_reserved=manifests_reserved)
    return *admitted[request.key], lease, available


def admit_replicas(request, sources, *, budget_bytes):
    """Admit exact saved evidence of equivalent replicas, grouped by system.

    Returns the verified manifests by replica and the configured system
    definition by system key. Every replica of one system must carry an
    equal topology-derived definition and bind equal marker and eligible
    molecular populations, and a bound population must equal the census.
    Marker counts of a replica-specific population are the replica's own;
    an eligible population that counts it must still be equal.
    """
    if request.key.scientific_id != request.scientific_fingerprint() or not sources:
        raise ValueError("Saved inference requires an exact configured request and evidence")
    manifests, systems, populations = {}, {}, {}
    for replica, source in sorted(sources.items()):
        manifest = load_evidence_manifest(source.root)
        binding = manifest.binding
        if (binding != source.binding or binding.key != request.key or manifest.replica != replica
                or binding.grouping_axes != request.grouping or manifest.coordinate_role != request.coordinate_role
                or tuple(key for key, _ in manifest.dependencies) != request.dependencies):
            raise ValueError(f"Incompatible saved {request.key.estimator_id} identity for {replica}")
        system = replica[0]
        if systems.setdefault(system, source.system) != source.system:
            raise ValueError(f"Incompatible scientific replica definitions for {system}")
        # A replica-specific population's count is the replica's own; it is held to the replica's census when
        # the saved sources are read, and never compared between replicas.
        variable = source.system.replica_specific()
        markers = tuple(entry for entry in binding.marker_population if entry[0] not in variable)
        bound = (markers, binding.eligible_population)
        if populations.setdefault(system, bound) != bound:
            first = populations[system][1]
            changed = {str(name).partition("=")[0] for name, *_ in set(first) ^ set(binding.eligible_population)}
            # Eligible entries name a species (``species`` or ``species=sites``) or a residue (``chain:RES:id``).
            depends = sorted(name for name in variable
                             if any(entry == name or f":{name}:" in entry for entry in changed))
            if depends:
                raise ValueError(f"{request.key.estimator_id}/{request.key.run_id} counts the replica-specific "
                                 f"population {', '.join(depends)}, whose bound molecules differ between replicas of "
                                 f"{system}: a measurement whose groups or denominators depend on it compares only "
                                 "replicas that bind equal counts. Use separate systems, or a measurement that does "
                                 "not count it")
            raise ValueError(f"Bound molecular populations differ between replicas of {system}")
        census = source.system.counts()
        if binding.bonded_population_bound and dict(markers) != {name: n for name, n in census.items() if n}:
            raise ValueError(f"The attested topology census differs from the bound molecular population for {replica}")
        verify_evidence(manifest, source.root, budget_bytes=budget_bytes)
        manifests[replica] = manifest
    return manifests, systems


def common_window(manifests, policy):
    """Inclusive intersection of every replica's physical coverage and the policy window."""
    starts = [m.window.start_ps for m in manifests.values()]
    stops = [m.window.stop_ps for m in manifests.values()]
    if policy.window_ps is not None:
        requested = PhysicalWindow(*policy.window_ps)
        starts.append(requested.start_ps)
        stops.append(requested.stop_ps)
    if max(starts) > min(stops):
        raise ValueError("The admitted replicas and inference window share no physical coverage")
    return PhysicalWindow(max(starts), min(stops))


def system_windows(manifests, policy):
    """Each system's inclusive window: its own replicas' shared physical coverage within the policy window.

    A system's window never depends on another system's coverage; a direct
    contrast uses the window its two systems share (``scalar.pair_window``).
    """
    by_system = {}
    for replica, manifest in manifests.items():
        by_system.setdefault(replica[0], {})[replica] = manifest
    windows = {}
    for system, members in by_system.items():
        try:
            windows[system] = common_window(members, policy)
        except ValueError:
            raise ValueError(f"The replicas of {system} and the inference window share no physical coverage") from None
    return windows


NO_SHARED_COVERAGE = "The two contrasted systems share no physical coverage"


def covered_contrasts(contrasts, windows, incompatible=None):
    """Keep the contrasts whose two systems' windows overlap: each is inferred on their shared window.

    A pair with no shared coverage is passed to ``incompatible(pair,
    reason)``, or refused before any record is written when no reporter is
    given. Pairs naming a system without a window are left to the caller.
    """
    kept = []
    for pair in contrasts:
        left, right = (windows.get(system) for system in pair)
        if left is None or right is None or max(left.start_ps, right.start_ps) <= min(left.stop_ps, right.stop_ps):
            kept.append(pair)
            continue
        if incompatible is None:
            raise ValueError(f"{NO_SHARED_COVERAGE}: {pair[0]} and {pair[1]}")
        incompatible(pair, NO_SHARED_COVERAGE)
    return tuple(kept)


def draw_key(seed, *coordinate):
    """128-bit stream key of one canonical draw coordinate, without its draw ordinal.

    ``coordinate`` is the identity recipe of the historical engine: the
    measurement, window, policy and admitted receipts, then group, system or
    replica slot and role. It never contains a contrast orientation, tile or
    batch number.
    """
    payload = json.dumps([seed, *coordinate], separators=(",", ":"), ensure_ascii=True)
    return int.from_bytes(hashlib.blake2b(payload.encode(), digest_size=16).digest(), "little")


def system_identity(identity, system):
    """A draw identity restricted to one system's replicas.

    Every adapter's identity ends with one entry per admitted replica, each
    beginning with its ``(system, replica)`` key. A system's draws are keyed
    by its own entries only, so adding, removing or re-executing another
    system never changes them (docs/science/statistics.md).
    """
    *head, entries = identity
    return (*head, [entry for entry in entries if entry[0][0] == system])


def draw_rng(key, ordinal):
    """The generator of draw ``ordinal`` at one coordinate, seekable without earlier draws.

    Each ordinal owns a disjoint Philox stream (2**128 outputs apart), so a
    draw is identical whichever batch, worker, tile or order computes it.
    ``Philox(key).jumped(ordinal)`` adds ``ordinal`` to the third word of the
    256-bit counter; the stream is constructed at that counter directly,
    without the jump's copy of a fresh generator.
    """
    return np.random.Generator(np.random.Philox(key=key, counter=np.array([0, 0, ordinal, 0], dtype=np.uint64)))


class DrawStream:
    """The generators ``draw_rng(key, ordinal)`` of one key, repositioned instead of rebuilt.

    Setting the counter costs a tenth of constructing a generator. ``at``
    returns one shared generator, so finish an ordinal's numbers before
    asking for the next.
    """

    def __init__(self, key):
        self._generator = draw_rng(key, 0)
        self._state = self._generator.bit_generator.state

    def at(self, ordinal):
        # The saved state also discards the buffered words the previous ordinal left behind.
        self._state["state"]["counter"][2] = ordinal
        self._generator.bit_generator.state = self._state
        return self._generator


def temporal_support(times, values, policy):
    """Initial positive-lag autocorrelation sequence of the framewise estimate."""
    if len(values) < 2 or not np.isfinite(values).all():
        return 0, None
    steps = np.diff(times)
    if not np.allclose(steps, steps[0], rtol=1e-5, atol=1e-8):
        return 0, None
    if np.ptp(values) == 0:
        return policy.block_frames or 2, float(len(values))
    centered = values - values.mean()
    power = np.abs(np.fft.rfft(centered, n=2 * len(centered))) ** 2
    correlation = np.fft.irfft(power)[:len(centered)]
    if correlation[0] == 0:
        g = 1.
    else:
        lags = correlation[1:] / correlation[0]
        stop = np.flatnonzero(lags <= 0)
        g = 1. + 2. * lags[:stop[0] if stop.size else len(lags)].sum()
    block = policy.block_frames or int(np.ceil(2 * g))
    return block, float(len(values) / g)


def moving_blocks(n, block, rng):
    """Return contiguous block boundaries for exactly n sampled positions."""
    full, tail = divmod(n, block)
    starts = np.empty(full + bool(tail), dtype=np.int64)
    starts[:full] = rng.integers(0, n - block + 1, size=full)
    stops = starts + block
    if tail:
        starts[full] = rng.integers(0, n - tail + 1)
        stops[full] = starts[full] + tail
    return starts, stops


def ratio_of_sums(values):
    """Sum of column 0 over the sum of column 1; NaN when the denominator total is not positive."""
    total = values[:, 1].sum()
    return values[:, 0].sum() / total if total > 0 else np.nan


def ratio_linearization(values):
    """The ratio of sums' linearization ``a − r·b``, whose autocorrelation sets the block length."""
    return (values[:, 0] - np.nan_to_num(ratio_of_sums(values[np.isfinite(values).all(axis=1)])) * values[:, 1],)


def ratio_influence(values):
    """Per-row linearization ``(a_t − r b_t)/b̄`` of the ratio of sums, its dependence diagnostic.

    NaN for every row unless every row is finite and the ratio is defined.
    """
    values = np.asarray(values, dtype=float)
    ratio = ratio_of_sums(values) if np.isfinite(values).all() else np.nan
    if not np.isfinite(ratio):
        return (np.full(len(values), np.nan),)
    return ((values[:, 0] - ratio * values[:, 1]) / values[:, 1].mean(),)


def interval(draws):
    return tuple(float(x) for x in np.quantile(draws, [0.025, 0.975], method="linear"))
