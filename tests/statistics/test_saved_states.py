"""Independent denominators and joint moving-block draws for saved state evidence."""

from dataclasses import replace

import numpy as np
import pytest

from mdscope.config.runs import measurement_requests
from mdscope.contracts.measurements import DSSP_STATES
from mdscope.contracts.outputs import (EvidenceBatch, EvidenceBinding, FrameGrid, ObservationState,
                                       RMSD_CORRESPONDENCE_PREFIX)
from mdscope.contracts.statistics import InferencePolicy, ReplicaSource
from mdscope.core.evidence_io import write_evidence
from tests.system_definitions import census_definition
from mdscope.statistics.dispatch import infer_configured

SYSTEMS = ("A", "B")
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
    return ReplicaSource(root, binding, census_definition((("target", 1),)))


@pytest.mark.parametrize("policy", [POLICY, replace(POLICY, draws=None)], ids=["fixed", "adaptive"])
def test_conformational_occupancy_joint_draws_and_valid_zero(tmp_path, policy):
    request, = measurement_requests({"analyses": {"geometry": {"conformational_categories": {"angle": {
        "sites": [f"index {i}" for i in range(4)],
        "bins": [["negative", -180, 0], ["positive", 0, 90], ["never", 90, 180]],
    }}}}})
    groups = tuple(("angle", category) for category in ("negative", "positive", "never"))
    sources = {}
    for system, locations in zip(SYSTEMS, ((2, 3), (5, 6))):
        for index, location in enumerate(locations):
            replica = (system, str(index))
            negative = np.tile(np.arange(8) < location, 4)
            values = np.column_stack((negative, ~negative, np.zeros_like(negative))).astype(float)
            sources[replica] = saved_states(tmp_path, request, "eligible_state", "indicator", replica, groups,
                                           values, True)
    by_key = {request.key: sources}
    rows = list(infer_configured(request, by_key, policy, contrasts=(SYSTEMS,)))
    contrasts = {row.group[-1]: row for row in rows if row.record_kind == "contrast"}
    assert contrasts["negative"].value == pytest.approx(3 / 8)
    assert contrasts["positive"].value == pytest.approx(-3 / 8)
    assert contrasts["never"].value == 0
    assert contrasts["never"].observation_status == ObservationState.OBSERVED
    low, high = contrasts["negative"].confidence_interval
    assert contrasts["positive"].confidence_interval == pytest.approx((-high, -low))
    reversed_ = list(infer_configured(request, by_key, policy, contrasts=(SYSTEMS[::-1],)))
    for row in (r for r in reversed_ if r.record_kind == "contrast"):
        previous = contrasts[row.group[-1]]
        assert row.value == -previous.value
        assert row.confidence_interval == tuple(-bound for bound in previous.confidence_interval[::-1])


    # A missing observation leaves the valid-frame denominator. Scientific zero
    # is still observed in the unvisited bin. Incomplete cadence precludes CIs.
    replica = (SYSTEMS[0], "partial")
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
    replica = (SYSTEMS[0], "invalid")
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
        request, = measurement_requests({"analyses": {"structure": {"dssp": {"joined": {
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
            replica = (system, str(index))
            values = np.full((24, len(groups)), DSSP_STATES.index("C"), dtype=np.uint8)
            values[:, :4] = DSSP_STATES.index("G" if side else "E")
            values[::2, 4] = DSSP_STATES.index("H")
            observed = np.ones_like(values, dtype=bool)
            observed[0, 4] = False
            sources[replica] = saved_states(tmp_path, request, "residue_state", "DSSP code", replica, groups,
                                           values, observed)

    rows = list(infer_configured(request, {request.key: sources}, POLICY, contrasts=(SYSTEMS,)))
    reversed_ = list(infer_configured(request, {request.key: sources}, POLICY, contrasts=(SYSTEMS[::-1],)))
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

    setup = {"publication": {"baseline": False,
        "systems": [{"system": s, "color": color} for s, color in zip(SYSTEMS, ("#AA4B26", "#006971"))],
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
    request, = measurement_requests({"analyses": {"structure": {"dssp": {"full": {
        "selection": "protein", "backend_version": "fixture",
    }}}}})
    groups = (("A", "A:ALA:1"), ("A", "A:ALA:1A"))
    if mismatch == "missing residue":
        groups = (groups[0], ("A", "A:GLY:2"))
    sources = {}
    for index in range(2):
        replica = (SYSTEMS[0], str(index))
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

    request, = measurement_requests({"analyses": {"structure": {"dssp": {"full": {
        "selection": "protein", "backend_version": "fixture",
    }}}}})
    replica = (SYSTEMS[0], "r1")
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

    from mdscope.core.evidence_io import projected_read_bytes, load_evidence_manifest, manifest_retained_bytes
    from mdscope.statistics import framewise

    root = tmp_path_factory.mktemp("framewise-budget")
    edges = np.linspace(-180, 180, indicators + 1)
    bins = [[f"s{i}", float(low), float(high)] for i, (low, high) in enumerate(zip(edges, edges[1:]))]
    request, = measurement_requests({"analyses": {"geometry": {"conformational_categories": {"turn": {
        "sites": [f"index {i}" for i in range(4)], "bins": bins,
    }}}}})
    groups = tuple(("turn", item[0]) for item in bins)
    sources = {}
    for index in range(replicas):
        replica = (SYSTEMS[index % len(SYSTEMS)], str(index))
        values = (np.arange(frames)[:, None] % indicators == np.arange(indicators)).astype(float)
        sources[replica] = saved_states(root, request, "eligible_state", "indicator", replica, groups, values, True)
    policy = InferencePolicy(draws=4, block_frames=2, min_effective=2, min_blocks=2)
    retained = sum(manifest_retained_bytes(source.root) for source in sources.values())
    decoder = max(projected_read_bytes(load_evidence_manifest(s.root), s.root) for s in sources.values())
    working = (512 * frames * replicas + 128 * policy.draws * (len(SYSTEMS) + 2)
               + 512 * replicas**2 + 64 * frames * replicas * indicators
               + 256 * (indicators * (len(SYSTEMS) + 2) + replicas + len(SYSTEMS)))
    required = retained + working + decoder

    def no_indicators(*args, **kwargs):
        pytest.fail("Indicator working set allocated before admission")

    with monkeypatch.context() as rejected:
        rejected.setattr(framewise, "_conformational_categories", no_indicators)
        with pytest.raises(ValueError, match="framewise inference need"):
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


def _framewise_study(tmp_path, request, role, unit, design, *, correspondence=None):
    """Save ``{system: (groups, (replica values, ...))}``; a frame's value is its replica's constant."""
    sources = {}
    for system, (groups, levels) in design.items():
        for index, level in enumerate(levels):
            replica = (system, str(index))
            values = np.tile(np.r_[level - .5, level + .5], (8, 1)).reshape(16, 1)[:, [0] * len(groups)]
            if correspondence is None:
                sources[replica] = saved_states(tmp_path, request, role, unit, replica, groups, values, True)
                continue
            # One canonical fit and measurement correspondence per system (oligomers of different size).
            fit = "fit-" + correspondence[system]
            binding = EvidenceBinding(request.key, "a" * 64, "b" * 64, "c" * 64, False, request.grouping,
                                      fit_correspondence=correspondence[system])
            grid = FrameGrid(replica, np.arange(16), np.arange(16), np.arange(16, dtype=float),
                             np.ones(16, bool), "d" * 64, "fitted", "trajectory", fit)
            state = np.full(values.shape, ObservationState.OBSERVED, "uint8")
            root = tmp_path / "-".join(replica)
            write_evidence(root, (EvidenceBatch(binding, grid, role, unit, groups, values, state,
                                                np.ones(values.shape, bool)),), request, encoding="npy")
            source = ReplicaSource(root, binding, census_definition((("target", 1),)), fit)
            sources[replica] = source
    return sources


def _infer_reported(request, sources, contrasts):
    reported = []
    rows = list(infer_configured(request, {request.key: sources}, POLICY, contrasts=contrasts,
                                 incompatible=lambda pair, reason: reported.append((pair, reason))))
    return rows, reported


def _separately(request, sources, rows, contrasts):
    """Each kept contrast is the record of its own single-contrast inference; system rows are the no-contrast rows."""
    for pair in contrasts:
        alone, _ = _infer_reported(request, sources, (pair,))
        assert [r for r in alone if r.record_kind == "contrast"] == [
            r for r in rows if r.record_kind == "contrast" and (r.reference_system, r.system) == pair]
    assert [r for r in rows if r.record_kind != "contrast"] == [
        r for r in _infer_reported(request, sources, ())[0] if r.record_kind != "contrast"]


def test_rmsd_fit_correspondence_is_compared_per_contrast(tmp_path):
    """Hexamers H1/H2 and octamers O1/O2 bind different canonical fit and measurement sites."""
    request, = measurement_requests({"fits": {"core": {"selection": "name CA"}}, "analyses": {"structure": {
        "rmsd": {"backbone": {"selection": "name CA", "fit": "core"}}}}})
    groups = (("backbone",),)
    design = {"H1": (groups, (1., 2.)), "H2": (groups, (3., 4.)), "O1": (groups, (2., 2.)), "O2": (groups, (5., 7.))}
    prefix = RMSD_CORRESPONDENCE_PREFIX
    correspondence = {"H1": prefix + "hex", "H2": prefix + "hex", "O1": prefix + "oct", "O2": prefix + "oct"}
    sources = _framewise_study(tmp_path, request, "aligned_rmsd", "Å", design, correspondence=correspondence)
    contrasts = (("H1", "H2"), ("O1", "O2"), ("H2", "O1"), ("H2", "H1"))
    rows, reported = _infer_reported(request, sources, contrasts)
    # Every system keeps its estimate: the mean of its replica means.
    assert {r.system: r.value for r in rows if r.record_kind == "system"} == pytest.approx(
        {"H1": 1.5, "H2": 3.5, "O1": 2., "O2": 6.})
    kept = {(r.reference_system, r.system): r for r in rows if r.record_kind == "contrast"}
    assert list(kept) == [("H1", "H2"), ("O1", "O2"), ("H2", "H1")]
    assert kept["H1", "H2"].value == pytest.approx(2.) and kept["O1", "O2"].value == pytest.approx(4.)
    low, high = kept["H1", "H2"].confidence_interval
    assert kept["H2", "H1"].value == pytest.approx(-2.) and kept["H2", "H1"].confidence_interval == (-high, -low)
    assert reported == [(("H2", "O1"), "RMSD needs both systems to publish one canonical fit and measurement "
                                        "correspondence")]
    _separately(request, sources, rows, contrasts[:2] + contrasts[3:])
    with pytest.raises(ValueError, match="canonical fit and measurement correspondence"):
        list(infer_configured(request, {request.key: sources}, POLICY, contrasts=contrasts))
    # Within one system the correspondence stays strict.
    other = _framewise_study(tmp_path / "other", request, "aligned_rmsd", "Å", {"H1": (groups, (1., 2.))},
                             correspondence={"H1": prefix + "oct"})
    mixed = {("H1", "0"): sources[("H1", "0")], ("H1", "1"): other[("H1", "1")]}
    with pytest.raises(ValueError, match="reference sites within H1"):
        list(infer_configured(request, {request.key: mixed}, POLICY))


def test_dssp_residues_are_inferred_over_the_systems_that_publish_them(tmp_path):
    """Hexamers publish A:GLY:2; octamers publish A:ALA:2 at the same position, never matched to it."""
    request, = measurement_requests({"analyses": {"structure": {"dssp": {"full": {
        "selection": "protein", "backend_version": "fixture",
    }}}}})
    shared, glycine, alanine = ("A", "A:LEU:1"), ("A", "A:GLY:2"), ("A", "A:ALA:2")
    helix, coil = DSSP_STATES.index("H"), DSSP_STATES.index("C")
    sources = {}
    for system, residue, helical in (("H1", glycine, (2, 4)), ("H2", glycine, (6, 8)),
                                     ("O1", alanine, (4, 4)), ("O2", alanine, (8, 8))):
        for index, count in enumerate(helical):
            replica = (system, str(index))
            # Residue 1 is helical in ``count`` of every 8 frames; residue 2 in the complementary frames.
            first = np.tile(np.arange(8) < count, 2)
            codes = np.column_stack((np.where(first, helix, coil), np.where(first, coil, helix))).astype(np.uint8)
            sources[replica] = saved_states(tmp_path, request, "residue_state", "DSSP code", replica,
                                            (shared, residue), codes, True)
    contrasts = (("H1", "H2"), ("O1", "O2"), ("H1", "O1"), ("O2", "H2"))
    rows, reported = _infer_reported(request, sources, contrasts)
    contrast = {(r.group, r.reference_system, r.system): r.value for r in rows if r.record_kind == "contrast"}
    # Shared residue: every pair is compared, with helix occupancies count/8 averaged over replicas.
    assert contrast[(*shared, "H"), "H1", "H2"] == pytest.approx(.5)
    assert contrast[(*shared, "H"), "H1", "O1"] == pytest.approx(.125)
    assert contrast[(*shared, "H"), "O2", "H2"] == pytest.approx(-.125)
    # Position 2: only same-residue systems are compared; the cross pairs are reported once per residue.
    assert contrast[(*glycine, "H"), "H1", "H2"] == pytest.approx(-.5)
    assert contrast[(*alanine, "H"), "O1", "O2"] == pytest.approx(-.5)
    assert not any(key[0] in (glycine[0],) and key[1] in (glycine[1], alanine[1]) and {key[-2], key[-1]} not in (
        {"H1", "H2"}, {"O1", "O2"}) for key in contrast)
    reason = "A compared system does not publish the exact dssp group"
    assert sorted(reported) == sorted([(("H1", "O1"), reason), (("O2", "H2"), reason)] * 2)
    systems = {(r.group[:2], r.system) for r in rows if r.record_kind == "system"}
    assert systems == {(shared, s) for s in ("H1", "H2", "O1", "O2")} | {
        (glycine, "H1"), (glycine, "H2"), (alanine, "O1"), (alanine, "O2")}
    # Joint categorical draws: the helix and coil intervals of one residue are exact mirrors.
    bounds = {(r.group, r.reference_system, r.system): r.confidence_interval
              for r in rows if r.record_kind == "contrast"}
    low, high = bounds[(*glycine, "H"), "H1", "H2"]
    assert bounds[(*glycine, "C"), "H1", "H2"] == pytest.approx((-high, -low))
    _separately(request, sources, rows, contrasts[:2])


def test_residue_distance_groups_are_compared_only_between_systems_that_publish_them(tmp_path):
    request, = measurement_requests({"analyses": {"geometry": {"minimum_distance_proximity": {"contacts": {
        "sites": ["resid 1-5", "resid 10"]}}}}})
    shared, glycine, alanine = ("A:LEU:1", "lipid"), ("A:GLY:2", "lipid"), ("A:ALA:2", "lipid")
    design = {"H1": ((shared, glycine), (3., 5.)), "H2": ((shared, glycine), (6., 8.)),
              "O1": ((shared, alanine), (4., 4.)), "O2": ((shared, alanine), (9., 9.))}
    sources = _framewise_study(tmp_path, request, "complete_minimum", "Å", design)
    contrasts = (("H1", "H2"), ("O2", "O1"), ("H2", "O2"))
    rows, reported = _infer_reported(request, sources, contrasts)
    contrast = {(r.group, r.reference_system, r.system): r for r in rows if r.record_kind == "contrast"}
    assert {key: row.value for key, row in contrast.items()} == pytest.approx({
        (shared, "H1", "H2"): 3., (shared, "O2", "O1"): -5., (shared, "H2", "O2"): 2.,
        (glycine, "H1", "H2"): 3., (alanine, "O2", "O1"): -5.})
    assert {row.metric_coordinate for row in contrast.values()} == {(1,), (2,)}
    assert reported == [(("H2", "O2"), "A compared system does not publish the exact minimum_distance_proximity "
                                       "group")] * 2
    _separately(request, sources, rows, contrasts[:2])
    # Within one system every replica must publish the same residues.
    other = _framewise_study(tmp_path / "other", request, "complete_minimum", "Å",
                             {"H1": ((shared, alanine), (3., 5.))})
    mixed = {("H1", "0"): sources[("H1", "0")], ("H1", "1"): other[("H1", "1")]}
    with pytest.raises(ValueError, match="group or unit inventory"):
        list(infer_configured(request, {request.key: mixed}, POLICY))


@pytest.mark.parametrize("residues", [2, 16])
def test_framewise_group_metadata_is_resolved_per_group_and_charged(tmp_path, monkeypatch, residues):
    """Each group's replicas and contrasts exist only while it is inferred; the charge scales with the groups."""
    import weakref

    from mdscope.core.evidence_io import projected_read_bytes, load_evidence_manifest, manifest_retained_bytes
    from mdscope.statistics import framewise
    from mdscope.statistics.common import contrast_record_bytes

    request, = measurement_requests({"analyses": {"geometry": {"minimum_distance_proximity": {"contacts": {
        "sites": ["resid 1-99", "resid 100"]}}}}})
    shared = tuple((f"A:LEU:{i}", "lipid") for i in range(1, residues + 1))
    design = {"H1": (shared + (("A:GLY:200", "lipid"),), (3., 5.)),
              "H2": (shared + (("A:GLY:200", "lipid"),), (6., 8.)),
              "O1": (shared + (("A:ALA:200", "lipid"),), (4., 4.)),
              "O2": (shared + (("A:ALA:200", "lipid"),), (9., 9.))}
    sources = _framewise_study(tmp_path, request, "complete_minimum", "Å", design)
    contrasts = (("H1", "H2"), ("O2", "O1"), ("H2", "O2"))

    # Boundary: enough draws that the charged working set, not the evidence stripe lease, binds the budget.
    # The group inventories of every system and one group's replicas, systems and contrasts are charged.
    many = InferencePolicy(draws=4000, block_frames=2, min_effective=2, min_blocks=2)
    retained = sum(manifest_retained_bytes(source.root) for source in sources.values())
    decoder = max(projected_read_bytes(load_evidence_manifest(s.root), s.root) for s in sources.values())
    replicas, systems, streams = len(sources), len(design), residues + 1
    working = (512 * 16 * replicas + 128 * many.draws * (systems + 2) + 512 * replicas ** 2
               + contrast_record_bytes(contrasts)
               + 256 * (streams * (systems + 2) + replicas + systems + len(contrasts)))
    required = retained + working + decoder

    class Admitted(Exception):
        pass

    def admitted(*args, **kwargs):
        raise Admitted

    for budget, outcome in ((required - 1, ValueError), (required, Admitted)):
        with monkeypatch.context() as boundary:
            boundary.setattr(framewise, "_column", admitted)
            with pytest.raises(outcome) as raised:
                list(framewise.infer_framewise(request, sources, many, budget_bytes=budget, contrasts=contrasts,
                                               incompatible=lambda *_: None))
            if outcome is ValueError:
                assert "framewise inference need" in str(raised.value)

    class Pairs(list):
        """The compatible contrasts of one group, observable by weak reference."""

    resolved, compatible = [], framewise.compatible_contrasts

    def tracked(*args):
        pairs = Pairs(compatible(*args))
        resolved.append(weakref.ref(pairs))
        return pairs

    monkeypatch.setattr(framewise, "compatible_contrasts", tracked)
    reported, rows = [], []
    order = sorted({group for groups, _ in design.values() for group in groups})
    for row in framewise.infer_framewise(request, sources, POLICY, budget_bytes=1 << 26, contrasts=contrasts,
                                         incompatible=lambda pair, reason: reported.append(pair)):
        # Resolved when its group is inferred, and every earlier group's metadata is released.
        assert len(resolved) == order.index(row.group) + 1
        assert [ref() is not None for ref in resolved] == [False] * (len(resolved) - 1) + [True]
        rows.append(row)
    assert reported == [("H2", "O2")] * 2
    assert len([r for r in rows if r.record_kind == "contrast"]) == 3 * residues + 2
    monkeypatch.setattr(framewise, "compatible_contrasts", compatible)
    _separately(request, sources, rows, contrasts[:2])


@pytest.mark.parametrize("residues", [4, 32])
def test_framewise_inference_decodes_each_manifest_a_constant_number_of_times(tmp_path, monkeypatch, residues):
    """Reading a replica's groups one at a time reuses its checked inventory instead of reloading the manifest."""
    from mdscope.core import evidence_io

    request, = measurement_requests({"analyses": {"geometry": {"minimum_distance_proximity": {"contacts": {
        "sites": ["resid 1-99", "resid 100"]}}}}})
    groups = tuple((f"A:LEU:{i}", "lipid") for i in range(1, residues + 1))
    sources = _framewise_study(tmp_path, request, "complete_minimum", "Å",
                               {"H1": (groups, (3., 5.)), "H2": (groups, (6., 8.))})
    loads = []
    real = evidence_io._load_manifest
    monkeypatch.setattr(evidence_io, "_load_manifest", lambda root: loads.append(root) or real(root))
    rows = list(infer_configured(request, {request.key: sources}, POLICY, contrasts=(("H1", "H2"),)))
    assert len({row.group for row in rows}) == residues
    # Admission and the first projection of each replica; never one reload per group.
    assert len(loads) == 2 * len(sources)


def test_a_changed_manifest_file_is_refused_after_its_inventory_was_reused(tmp_path):
    from mdscope.core.evidence_io import iter_evidence, load_evidence_manifest

    request, = measurement_requests({"analyses": {"geometry": {"minimum_distance_proximity": {"contacts": {
        "sites": ["resid 1-99", "resid 100"]}}}}})
    groups = (("A:LEU:1", "lipid"), ("A:LEU:2", "lipid"))
    source = _framewise_study(tmp_path, request, "complete_minimum", "Å", {"H1": (groups, (3.,))})[("H1", "0")]
    manifest = load_evidence_manifest(source.root)

    def read(group):
        return list(iter_evidence(manifest, source.root, replica=manifest.replica, key=request.key,
                                  window=manifest.window, groups=(group,), roles=("complete_minimum",),
                                  budget_bytes=16 << 20))

    assert read(groups[0]) and read(groups[1])
    path = source.root / "manifest.json"
    path.write_text(path.read_text().replace('"complete": true', '"complete": false'))
    with pytest.raises(ValueError):
        read(groups[0])
