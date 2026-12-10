"""Independent denominators and joint moving-block draws for saved state evidence."""

import numpy as np
import pytest

from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import EvidenceBatch, EvidenceBinding, FrameGrid, ObservationState
from mdscope.contracts.statistics import InferencePolicy, ReplicaSource, SystemDefinition
from mdscope.core.evidence_io import write_evidence
from mdscope.statistics.dispatch import infer_configured

SYSTEMS = (("fixture", "A"), ("fixture", "B"))
POLICY = InferencePolicy(draws=64, block_frames=2, min_effective=2, min_blocks=2)


def saved_states(root, request, role, unit, replica, groups, values, observed):
    values = np.asarray(values)
    observed = np.broadcast_to(observed, values.shape)
    binding = EvidenceBinding(request.key, "a" * 64, "b" * 64, "c" * 64, False, request.grouping)
    count = len(values)
    grid = FrameGrid(replica, np.arange(count), np.arange(count), np.arange(count, dtype=float),
                     np.ones(count, bool), "d" * 64, "source", "trajectory")
    state = np.where(observed, ObservationState.OBSERVED, ObservationState.MISSING_OBSERVATION).astype("uint8")
    root = root / "-".join(replica)
    write_evidence(root, (EvidenceBatch(binding, grid, role, unit, groups, values, state, observed),),
                   request, encoding="npy")
    return ReplicaSource(root, binding, SystemDefinition((("target", 1),), "fixture", replica[1]))


def test_conformational_occupancy_joint_draws_and_valid_zero(tmp_path):
    request, = measurement_requests({"analyses": {"geometry": {"runs": {"angle": {
        "estimator": "conformational_categories", "sites": [f"index {i}" for i in range(4)],
        "bins": [["negative", -180, 0], ["positive", 0, 90], ["never", 90, 180]],
    }}}}})
    groups = tuple(("angle", category) for category in ("negative", "positive", "never"))
    sources = {}
    for system, locations in zip(SYSTEMS, ((2, 3), (5, 6))):
        for index, location in enumerate(locations):
            replica = (*system, str(index))
            negative = np.tile(np.arange(8) < location, 4)
            values = np.column_stack((negative, ~negative, np.zeros_like(negative))).astype(float)
            sources[replica] = saved_states(tmp_path, request, "eligible_state", "indicator", replica, groups,
                                           values, True)
    by_key = {request.key: sources}
    rows = list(infer_configured(request, by_key, POLICY, contrast=SYSTEMS))
    contrasts = {row.group[-1]: row for row in rows if row.record_kind == "contrast"}
    assert contrasts["negative"].value == pytest.approx(3 / 8)
    assert contrasts["positive"].value == pytest.approx(-3 / 8)
    assert contrasts["never"].value == 0
    assert contrasts["never"].observation_status == ObservationState.OBSERVED
    low, high = contrasts["negative"].confidence_interval
    assert contrasts["positive"].confidence_interval == pytest.approx((-high, -low))
    reversed_ = list(infer_configured(request, by_key, POLICY, contrast=SYSTEMS[::-1]))
    for row in (r for r in reversed_ if r.record_kind == "contrast"):
        previous = contrasts[row.group[-1]]
        assert row.value == -previous.value
        assert row.confidence_interval == tuple(-bound for bound in previous.confidence_interval[::-1])


    # A missing observation leaves the valid-frame denominator. Scientific zero
    # is still observed in the unvisited bin. Incomplete cadence precludes CIs.
    replica = (*SYSTEMS[0], "partial")
    finite = np.ones((8, 1), bool)
    finite[:2] = False
    negative = np.arange(8) < 4
    values = np.column_stack((negative, ~negative, np.zeros_like(negative))).astype(float)
    source = saved_states(tmp_path, request, "eligible_state", "indicator", replica, groups, values, finite)
    rows = list(infer_configured(request, {request.key: {replica: source}}, POLICY))
    negative, = (row for row in rows if row.group[-1] == "negative" and row.record_kind == "replica")
    assert negative.value == pytest.approx(2 / 6)
    assert negative.eligible_count == 6 and negative.confidence_interval is None

    values[0, :] = 0
    replica = (*SYSTEMS[0], "invalid")
    source = saved_states(tmp_path, request, "eligible_state", "indicator", replica, groups, values, True)
    with pytest.raises(ValueError, match="exactly one configured state bin"):
        list(infer_configured(request, {request.key: {replica: source}}, POLICY))


def test_dssp_saved_codes_profiles_and_supported_sequence_differences(tmp_path_factory, monkeypatch):
    tmp_path = tmp_path_factory.getbasetemp() / "publication-review-373-dssp"
    tmp_path.mkdir()
    import json

    from mdscope.contracts.measurements import DSSP_STATES
    from mdscope.reporting.production import publish_project
    from mdscope.reporting import spatial
    from mdscope.statistics.manifest import write_statistics

    def request_for(groups):
        request, = measurement_requests({"analyses": {"dssp": {"runs": {"joined": {
            "selection": "protein", "backend_version": "fixture", "state_groups": groups,
        }}}}})
        return request

    request = request_for({"helix": "GIH", "strand": "BE"})
    assert request.key == request_for({"strand": "EB", "helix": "HIG"}).key
    with pytest.raises(ValueError, match="distinct codes"):
        request_for({"bad": "HH"})
    groups = tuple((chain, f"{chain}:ALA:{residue}")
                   for chain, length in (("A", 5), ("B", 3)) for residue in range(1, length + 1))
    sources = {}
    for side, system in enumerate(SYSTEMS):
        for index in range(2):
            replica = (*system, str(index))
            values = np.full((24, len(groups)), DSSP_STATES.index("C"), dtype=np.uint8)
            values[:, :4] = DSSP_STATES.index("G" if side else "E")
            values[::2, 4] = DSSP_STATES.index("H")
            observed = np.ones_like(values, dtype=bool)
            observed[0, 4] = False
            sources[replica] = saved_states(tmp_path, request, "residue_state", "DSSP code", replica, groups,
                                           values, observed)

    rows = list(infer_configured(request, {request.key: sources}, POLICY, contrast=SYSTEMS))
    reversed_ = list(infer_configured(request, {request.key: sources}, POLICY, contrast=SYSTEMS[::-1]))
    contrasts = {row.group: row for row in rows if row.record_kind == "contrast"}
    for group, row in contrasts.items():
        inverse, = (other for other in reversed_ if other.record_kind == "contrast" and other.group == group)
        assert inverse.value == -row.value
        if row.confidence_interval:
            assert inverse.confidence_interval == tuple(-limit for limit in row.confidence_interval[::-1])
    changed = contrasts["A", "A:ALA:1", "helix"]
    assert changed.value == 1 and changed.confidence_interval == (1., 1.)
    partial = next(row for row in rows if row.record_kind == "replica" and row.group == ("A", "A:ALA:5", "helix"))
    assert partial.eligible_count == 23 and partial.value == pytest.approx(11 / 23)
    assert partial.confidence_interval is None
    zero = contrasts["B", "B:ALA:1", "helix"]
    assert zero.value == 0 and zero.observation_status == ObservationState.OBSERVED

    stats, output = tmp_path / "statistics", tmp_path / "figures"
    write_statistics(stats, rows)
    bands = []
    save = spatial.save_figure

    def capture(fig, *args):
        bands.extend((axes.get_title(), len(axes.patches)) for axes in fig.axes)
        return save(fig, *args)

    monkeypatch.setattr(spatial, "save_figure", capture)
    from dataclasses import asdict

    setup = {"saved_publication": {
        "systems": [{"project": s[0], "system": s[1], "role": role} for s, role in
                    zip(SYSTEMS, ("without_glycolipids", "with_glycolipids"))],
        "figures": [{"measurement": asdict(request.key), "family": "profile"}], "formats": ["png", "svg"],
    }}
    (tmp_path / "publication.yaml").write_text(json.dumps(setup, indent=2) + "\n")
    publish_project(setup, stats, output)
    assert ("Chain A · helix · direct contrast", 1) in bands
    assert ("Chain B · helix · direct contrast", 0) in bands
    assert (stats / "records.jsonl").read_bytes() == (output / "records.jsonl").read_bytes()
    receipts = json.loads((output / "manifest.json").read_text())
    assert all(figure["artifacts"] for figure in receipts["figures"])


@pytest.mark.parametrize("mismatch", ["missing residue", "ambiguous axis"])
def test_dssp_refuses_inexact_chain_correspondence(tmp_path, mismatch):
    request, = measurement_requests({"analyses": {"dssp": {"runs": {"full": {
        "selection": "protein", "backend_version": "fixture",
    }}}}})
    groups = (("A", "A:ALA:1"), ("A", "A:ALA:1A"))
    if mismatch == "missing residue":
        groups = (groups[0], ("A", "A:GLY:2"))
    sources = {}
    for index in range(2):
        replica = (*SYSTEMS[0], str(index))
        selection = groups[:1] if index == 1 and mismatch == "missing residue" else groups
        assignments = np.zeros((8, len(selection)), dtype=np.uint8)
        sources[replica] = saved_states(tmp_path, request, "residue_state", "DSSP code", replica,
                                       selection, assignments, True)
    reason = "exact dssp group" if mismatch == "missing residue" else "unique numeric positions"
    with pytest.raises(ValueError, match=reason):
        list(infer_configured(request, {request.key: sources}, POLICY))


def test_framewise_manifest_budget_refuses_before_decode(tmp_path, monkeypatch):
    from mdscope.core.evidence_io import manifest_retained_bytes, manifest_decode_bytes
    from mdscope.statistics import common

    request, = measurement_requests({"analyses": {"dssp": {"runs": {"full": {
        "selection": "protein", "backend_version": "fixture",
    }}}}})
    replica = (*SYSTEMS[0], "r1")
    group = (("A", "A:ALA:1"),)
    source = saved_states(tmp_path, request, "residue_state", "DSSP code", replica, group,
                          np.zeros((8, 1), dtype=np.uint8), True)
    root = source.root
    required = manifest_retained_bytes(root) + manifest_decode_bytes(root, request.key)

    def refuse(*args, **kwargs):
        pytest.fail("A rejected manifest must not be decoded")

    monkeypatch.setattr(common, "load_evidence_manifest", refuse)
    with pytest.raises(ValueError, match="before its parent manifests are loaded"):
        list(infer_configured(request, {request.key: {replica: source}}, POLICY, budget_bytes=required - 1))


@pytest.mark.parametrize(("frames", "replicas", "indicators"), [(512, 6, 8), (1024, 8, 24)])
def test_framewise_indicator_working_set_budget(tmp_path_factory, monkeypatch, frames, replicas, indicators):
    import json
    import tracemalloc

    from mdscope.core.evidence_io import manifest_decode_bytes, manifest_retained_bytes
    from mdscope.statistics import framewise

    root = tmp_path_factory.mktemp("framewise-budget")
    edges = np.linspace(-180, 180, indicators + 1)
    bins = [[f"s{i}", float(low), float(high)] for i, (low, high) in enumerate(zip(edges, edges[1:]))]
    request, = measurement_requests({"analyses": {"geometry": {"runs": {"turn": {
        "estimator": "conformational_categories", "sites": [f"index {i}" for i in range(4)], "bins": bins,
    }}}}})
    groups = tuple(("turn", item[0]) for item in bins)
    sources = {}
    for index in range(replicas):
        replica = (*SYSTEMS[index % len(SYSTEMS)], str(index))
        values = (np.arange(frames)[:, None] % indicators == np.arange(indicators)).astype(float)
        sources[replica] = saved_states(root, request, "eligible_state", "indicator", replica, groups, values, True)
    policy = InferencePolicy(draws=4, block_frames=2, min_effective=2, min_blocks=2)
    retained = sum(manifest_retained_bytes(source.root) for source in sources.values())
    decoder = max(manifest_decode_bytes(source.root, request.key) for source in sources.values())
    working = (512 * frames * replicas + 128 * policy.draws * (len(SYSTEMS) + 2)
               + 512 * replicas**2 + 64 * frames * replicas * indicators)
    required = max(2 * (retained + working) - 1, retained + working + decoder)

    def no_indicators(*args, **kwargs):
        pytest.fail("Indicator working set allocated before admission")

    with monkeypatch.context() as rejected:
        rejected.setattr(framewise, "_conformational_categories", no_indicators)
        with pytest.raises(ValueError, match="framewise inference exceeds the byte budget"):
            for _ in infer_configured(request, {request.key: sources}, policy, budget_bytes=required - 1):
                pass

    tracemalloc.start()
    try:
        emitted = sum(1 for _ in infer_configured(request, {request.key: sources}, policy, budget_bytes=required))
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    assert emitted == indicators * (replicas + len(SYSTEMS))
    assert 0 < peak <= required
    artifact = tmp_path_factory.getbasetemp() / "publication-review-373" / f"framewise-budget-{frames}.json"
    artifact.parent.mkdir(exist_ok=True)
    artifact.write_text(json.dumps({
        "frames_per_replica": frames, "replicas": replicas, "indicators": indicators,
        "admitted_budget_bytes": required, "refusal_before_indicators_bytes": required - 1,
        "retained_manifest_charge_bytes": retained, "largest_decoder_bytes": decoder,
        "numerical_working_set_charge_bytes": working, "python_tracemalloc_peak_bytes": peak,
        "records": emitted,
    }, indent=2) + "\n")
