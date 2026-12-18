"""Nonlinear RMSF draw references adapted from bc10d53."""

from math import sqrt

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.analyses.structure.rmsf import residue_rmsf
from mdscope.config.runs import measurement_requests
from mdscope.contracts.statistics import InferencePolicy, ReplicaSource
from mdscope.pipeline.observers import FitReference, build_observers, evidence_root, plan_replica
from mdscope.pipeline.streaming import run_replica
from tests.system_definitions import census_definition
from mdscope.statistics.rmsf import infer_rmsf


def test_site_first_weighted_draws_match_explicit_positions():
    points = np.zeros((4, 3, 3))
    points[:, :, 0] = [[0, 0, 7], [2, 0, 7], [0, 4, 7], [2, np.nan, 7]]
    for indices, expected in [([0, 1, 2, 3], (1 + 4 * sqrt(2) / 3) / 2),
                              ([0, 0, 0, 0], 0), ([0, 1, 1, 3], sqrt(3) / 4)]:
        counts = np.bincount(indices, minlength=4)
        np.testing.assert_allclose(residue_rmsf(points[indices], [0, 0, 1]), [expected, 0])
        np.testing.assert_allclose(residue_rmsf(points, [0, 0, 1], weights=counts), [expected, 0])
    assert np.isnan(residue_rmsf(points[[3]], [0, 0, 1])[0])


def test_saved_aligned_rmsf_chain_profiles_and_temporal_ci(tmp_path):
    topology = mda.Universe.empty(5, n_residues=3, atom_resindex=[0, 0, 0, 1, 2], trajectory=True)
    topology.add_TopologyAttr("names", ["N", "CA", "C", "CA", "CA"])
    topology.add_TopologyAttr("chainIDs", ["FIT", "FIT", "FIT", "A", "B"])
    topology.add_TopologyAttr("resnames", ["ALA", "GLY", "ALA"])
    topology.add_TopologyAttr("resids", [1, 2, 2])
    fit = FitReference(np.arange(3), np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.]]))
    request, = measurement_requests({"fits": {"core": {"selection": "chainID FIT"}}, "analyses": {"structure": {
        "rmsf": {"backbone": {"selection": "index 3 4", "fit": "core"}}}}})
    replica = ("condition", "r1")
    plan = plan_replica((request,), topology, tmp_path, replica=replica, trajectory_id="aligned", fits=fit)
    xyz = np.zeros((42, 5, 3))
    xyz[:, :3] = fit.positions
    xyz[:, 3, 0] = np.arange(len(xyz)) % 2 * 2
    xyz[:, 4, 0] = 7

    def reader():
        return topology.copy().load_new(xyz, format=MemoryReader, dt=1.)

    manifest = run_replica(plan, build_observers(plan), reader, tmp_path, chunk_frames=8,
                           encoding="npy")[request.key]
    assert manifest.fit_reference_id == plan.fit_ids[request.key]
    root = evidence_root(tmp_path, request.key)
    assert {(s.group, s.intrinsic_axes) for s in manifest.streams} == {
        (("A", "A:GLY:2"), (("GLY:CA",), ("x", "y", "z"))),
        (("B", "B:ALA:2"), (("ALA:CA",), ("x", "y", "z"))),
    }
    policy = InferencePolicy(draws=64, block_frames=2)
    for group, value in [(("A", "A:GLY:2"), 1.), (("B", "B:ALA:2"), 0.)]:
        source = ReplicaSource(root, plan.bindings[request.key], PROTEIN)
        temporal, system = infer_rmsf(request, {replica: source}, group, policy, fit_definition="matched fit")
        assert temporal.value == pytest.approx(value)
        assert temporal.confidence_interval == pytest.approx((value, value))
        assert system.value == pytest.approx(value) and system.confidence_interval is None


PROTEIN = census_definition((("protein", 1),))


def _rmsf_replica(root, request, replica, amplitude, *, offset=0., resname="GLY", fit_positions=None, leading=0,
                  fit_chain="FIT"):
    """Save one aligned replica whose Cα alternates by 2·amplitude, so its RMSF is amplitude.

    ``leading`` unrelated water residues shift every topology index.
    """
    n = leading + 4
    topology = mda.Universe.empty(n, n_residues=leading + 2, atom_resindex=[*range(leading), *[leading] * 3, leading + 1],
                                  trajectory=True)
    topology.add_TopologyAttr("names", ["OW"] * leading + ["N", "CA", "C", "CA"])
    topology.add_TopologyAttr("chainIDs", ["W"] * leading + [fit_chain] * 3 + ["A"])
    topology.add_TopologyAttr("resnames", ["HOH"] * leading + ["ALA", resname])
    topology.add_TopologyAttr("resids", [*range(100, 100 + leading), 1, 2])
    reference = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.]]) if fit_positions is None else fit_positions
    fit = FitReference(np.arange(leading, leading + 3), reference)
    plan = plan_replica((request,), topology, root, replica=replica, trajectory_id="-".join(replica), fits=fit)
    xyz = np.zeros((40, n, 3))
    xyz[:, leading:leading + 3] = reference
    xyz[:, -1, 0] = offset + np.arange(len(xyz)) % 2 * 2 * amplitude
    run_replica(plan, build_observers(plan),
                lambda: topology.copy().load_new(xyz, format=MemoryReader, dt=1.), root,
                chunk_frames=16, encoding="npy")
    return ReplicaSource(evidence_root(root, request.key), plan.bindings[request.key],
                         census_definition((("protein", 1),)))


GROUP = ("A", "A:GLY:2")


def fitted(run):
    """One RMSF run fitted on the three-atom residue before the measured chain, wherever water shifts it."""
    return {"fits": {"core": {"selection": "not chainID A W"}},
            "analyses": {"structure": {"rmsf": {"ca": {**run, "fit": "core"}}}}}


def test_saved_multi_replica_nonlinear_direct_contrast_oracle(tmp_path):
    request, = measurement_requests(fitted({"selection": "index 3"}))
    # Replica RMSF values are exact under every two-frame moving-block draw.
    # The second P replica is displaced by 5 Å: pooling coordinates across
    # replicas would add that offset, but the system estimate averages replica RMSF.
    design = {("P", "1"): (1., 0.), ("P", "2"): (2., 5.),
              ("Q", "1"): (2., 0.), ("Q", "2"): (4., 0.)}
    sources = {replica: _rmsf_replica(tmp_path / "-".join(replica), request, replica, amplitude, offset=offset)
               for replica, (amplitude, offset) in design.items()}
    policy = InferencePolicy(draws=200, block_frames=2)
    systems = ("P", "Q")
    rows = list(infer_rmsf(request, sources, GROUP, policy, fit_definition="matched fit", contrasts=(systems,)))
    replicas = {row.replica: row for row in rows if row.record_kind == "replica"}
    for replica, (amplitude, _) in design.items():
        assert replicas[replica].value == pytest.approx(amplitude)
    estimates = {row.system: row for row in rows if row.record_kind == "system"}
    assert estimates[systems[0]].value == pytest.approx(1.5)
    assert estimates[systems[1]].value == pytest.approx(3.)
    # Hierarchical system draws can only be replica means: {1, 1.5, 2} and {2, 3, 4}.
    for system, support in ((systems[0], (1., 2.)), (systems[1], (2., 4.))):
        low, high = estimates[system].confidence_interval
        assert support[0] - 1e-12 <= low <= estimates[system].value <= high <= support[1] + 1e-12
    contrast, = (row for row in rows if row.record_kind == "contrast")
    assert (contrast.reference_system, contrast.system) == systems
    assert contrast.value == pytest.approx(1.5)
    assert contrast.interval_method == "direct_hierarchical_moving_block"
    low, high = contrast.confidence_interval
    assert 0 - 1e-12 <= low <= 1.5 <= high <= 3 + 1e-12 and low < high
    reverse = list(infer_rmsf(request, sources, GROUP, policy, fit_definition="matched fit",
                              contrasts=(systems[::-1],)))[-1]
    assert reverse.value == pytest.approx(-1.5) and reverse.confidence_interval == pytest.approx((-high, -low))


def test_rmsf_admission_refuses_site_and_fit_mismatches(tmp_path):
    request, = measurement_requests(fitted({"selection": "chainID A"}))
    base = _rmsf_replica(tmp_path / "a", request, ("P", "1"), 1.)
    mutant = _rmsf_replica(tmp_path / "b", request, ("Q", "1"), 1., resname="ALA")
    # A substituted residue is a different canonical identity, never an implicit match.
    with pytest.raises(ValueError, match="publishes no RMSF evidence for canonical residue"):
        list(infer_rmsf(request, {("P", "1"): base, ("Q", "1"): mutant}, GROUP,
                        fit_definition="matched fit"))
    # One topology must use one exact fit reference across replicas.
    shifted = _rmsf_replica(tmp_path / "c", request, ("P", "2"), 1.,
                            fit_positions=np.array([[0, 0, 0], [2, 0, 0], [0, 1, 0.]]))
    with pytest.raises(ValueError, match="fit correspondence"):
        list(infer_rmsf(request, {("P", "1"): base, ("P", "2"): shifted}, GROUP,
                        fit_definition="matched fit"))
    # Equal residue identity in a differently indexed topology corresponds; the site mode must match.
    shifted_index = _rmsf_replica(tmp_path / "d", request, ("P", "3"), 1., leading=2)
    rows = list(infer_rmsf(request, {("P", "1"): base, ("P", "3"): shifted_index}, GROUP,
                           InferencePolicy(draws=16, block_frames=2), fit_definition="matched fit"))
    assert [row.value for row in rows if row.record_kind == "replica"] == pytest.approx([1., 1.])
    # Across topologies the canonical fit sites and their reference coordinates must
    # correspond, whatever fit label the caller supplies.
    other_sites = _rmsf_replica(tmp_path / "e", request, ("P", "4"), 1., leading=2, fit_chain="FIX")
    other_reference = _rmsf_replica(tmp_path / "f", request, ("P", "5"), 1., leading=2,
                                    fit_positions=np.array([[0, 0, 0], [2, 0, 0], [0, 1, 0.]]))
    for replica, other in ((("P", "4"), other_sites), (("P", "5"), other_reference)):
        assert other.binding.fit_correspondence and other.binding.topology_id != base.binding.topology_id
        with pytest.raises(ValueError, match="fit correspondence"):
            list(infer_rmsf(request, {("P", "1"): base, replica: other}, GROUP,
                            InferencePolicy(draws=16, block_frames=2), fit_definition="matched fit"))


def test_mixed_inventories_infer_each_compatible_contrast_and_report_the_rest(tmp_path):
    """Two compatible system pairs and a cross pair in one admitted study.

    D1/D2 publish GLY 2 and T1/T2 publish ALA 2 (residues only one kind of
    assembly has). D1→T1 reads no residue both systems publish. Each
    compatible contrast is the record a separate inference of that contrast
    alone gives, and a pair neither of whose systems publishes a residue is
    not a comparison of it.
    """
    from mdscope.statistics.dispatch import infer_configured

    request, = measurement_requests(fitted({"selection": "index 3"}))
    design = {"D1": ("GLY", 1., 2.), "D2": ("GLY", 2., 4.), "T1": ("ALA", 1., 3.), "T2": ("ALA", 3., 5.)}
    sources = {(system, number): _rmsf_replica(tmp_path / f"{system}-{number}", request, (system, number),
                                               amplitude, resname=resname)
               for system, (resname, *amplitudes) in design.items()
               for number, amplitude in zip("12", amplitudes)}
    policy = InferencePolicy(draws=64, block_frames=2)
    contrasts = (("D1", "D2"), ("T1", "T2"), ("D1", "T1"))

    def infer(pairs):
        reported = []
        rows = list(infer_configured(request, {request.key: sources}, policy, contrasts=pairs,
                                     fit_definition="matched fit",
                                     incompatible=lambda pair, reason: reported.append((pair, reason))))
        return rows, reported

    rows, reported = infer(contrasts)
    # Every system keeps its estimate of the residue it publishes, and nothing else.
    estimates = {(row.group, row.system): row.value for row in rows if row.record_kind == "system"}
    assert estimates == pytest.approx({(("A", "A:GLY:2"), "D1"): 1.5, (("A", "A:GLY:2"), "D2"): 3.,
                                       (("A", "A:ALA:2"), "T1"): 2., (("A", "A:ALA:2"), "T2"): 4.})
    # The cross pair is reported once per published residue, never inferred or fabricated.
    assert reported == [(("D1", "T1"), "A compared system does not publish the canonical group")] * 2
    direct = [row for row in rows if row.record_kind == "contrast"]
    assert [(row.group, row.reference_system, row.system) for row in direct] == [
        (("A", "A:GLY:2"), "D1", "D2"), (("A", "A:ALA:2"), "T1", "T2")]
    for row in direct:
        alone, _ = infer(((row.reference_system, row.system),))
        assert [r for r in alone if r.record_kind == "contrast" and r.group == row.group] == [row]
    assert [r for r in rows if r.record_kind != "contrast"] == [
        r for r in infer(())[0] if r.record_kind != "contrast"]
    # Without a reporter the unsupported comparison is refused, as before.
    with pytest.raises(ValueError, match="does not publish the canonical group"):
        list(infer_configured(request, {request.key: sources}, policy, contrasts=contrasts,
                              fit_definition="matched fit"))


def test_incompatible_fit_correspondence_is_reported_per_contrast(tmp_path):
    request, = measurement_requests(fitted({"selection": "index 3"}))
    other = np.array([[0, 0, 0], [2, 0, 0], [0, 1, 0.]])
    design = {"P": (None, 1., 2.), "Q": (None, 2., 3.), "R": (other, 1., 4.), "S": (other, 2., 2.)}
    sources = {(system, number): _rmsf_replica(tmp_path / f"{system}-{number}", request, (system, number),
                                               amplitude, fit_positions=positions)
               for system, (positions, *amplitudes) in design.items()
               for number, amplitude in zip("12", amplitudes)}
    policy = InferencePolicy(draws=32, block_frames=2)
    reported = []
    rows = list(infer_rmsf(request, sources, GROUP, policy, fit_definition="matched fit",
                           contrasts=(("P", "Q"), ("R", "S"), ("Q", "R")),
                           incompatible=lambda pair, reason: reported.append((pair, reason))))
    assert reported == [(("Q", "R"), "Incompatible scientific RMSF fit correspondence or site population")]
    assert [(r.reference_system, r.system) for r in rows if r.record_kind == "contrast"] == [("P", "Q"), ("R", "S")]
    assert {r.system: r.value for r in rows if r.record_kind == "system"} == pytest.approx(
        {"P": 1.5, "Q": 2.5, "R": 2.5, "S": 2.})
    for pair in (("P", "Q"), ("R", "S")):
        alone = list(infer_rmsf(request, sources, GROUP, policy, fit_definition="matched fit", contrasts=(pair,)))
        assert alone == [r for r in rows if r.record_kind != "contrast" or (r.reference_system, r.system) == pair]


def test_mixed_inventories_publish_compatible_subsets_from_saved_statistics(tmp_path, monkeypatch):
    """The mixed study through the statistics writer and saved-only publication.

    D1/D2 publish GLY 2 and T1/T2 publish ALA 2: two different residues on
    one sequence position. Each compatible subset is drawn with its own
    residue and contrast; a publication holding both residues refuses the
    profile, naming them, and never draws them on one axis position.
    """
    import json

    from mdscope.reporting import profiles
    from mdscope.reporting.production import publish_project
    from mdscope.statistics.dispatch import infer_configured
    from mdscope.statistics.manifest import write_statistics

    request, = measurement_requests(fitted({"selection": "index 3"}))
    design = {"D1": ("GLY", 1., 2.), "D2": ("GLY", 2., 4.), "T1": ("ALA", 1., 3.), "T2": ("ALA", 3., 5.)}
    sources = {(system, number): _rmsf_replica(tmp_path / f"{system}-{number}", request, (system, number),
                                               amplitude, resname=resname)
               for system, (resname, *amplitudes) in design.items()
               for number, amplitude in zip("12", amplitudes)}
    names = {"glycine": ("D1", "D2"), "alanine": ("T1", "T2"), "cross": ("D1", "T1")}
    incompatible = {}

    def report(pair, reason):  # as ``mdscope statistics`` counts them
        incompatible[(request.key, *pair, reason)] = incompatible.get((request.key, *pair, reason), 0) + 1

    rows = list(infer_configured(request, {request.key: sources}, InferencePolicy(draws=32, block_frames=2),
                                 contrasts=tuple(names.values()), fit_definition="matched fit", incompatible=report))
    stats = tmp_path / "statistics"
    write_statistics(stats, rows, contrasts=names, incompatible=incompatible)
    receipt = json.loads((stats / "manifest.json").read_text())
    assert [(r["reference"], r["target"], r["groups"]) for r in receipt["incompatible_contrasts"]] == [("D1", "T1", 2)]
    assert {tuple(r["group"]): r["systems"] for r in receipt["scalars"]} == {
        ("A", "A:GLY:2"): ["D1", "D2"], ("A", "A:ALA:2"): ["T1", "T2"]}

    drawn = []
    panel = profiles._profile_panel

    def capture(ax, records, *args, **kwargs):
        drawn.extend((r.record_kind, r.reference_system, r.system, r.group[1], r.value) for r in records)
        return panel(ax, records, *args, **kwargs)

    monkeypatch.setattr(profiles, "_profile_panel", capture)

    def publish(tag, systems, **options):
        drawn.clear()
        setup = {"systems": [{"system": s, "label": f"Assembly {s}", "color": color}
                             for s, color in zip(systems, ("#AA4B26", "#006971", "#5B3A8E", "#3E7A2E"))],
                 "formats": ["svg"], "study_label": "Mixed oligomer inventories", **options}
        output = tmp_path / f"publication-{tag}"
        publish_project({"publication": setup}, stats, output)
        assert (output / "records.jsonl").read_bytes() == (stats / "records.jsonl").read_bytes()
        return json.loads((output / "manifest.json").read_text())

    expected = {(r.record_kind, r.reference_system, r.system, r.group[1], r.value) for r in rows
                if r.record_kind != "replica"}
    for tag, systems, options, residue, pair in (
            ("glycine", ("D1", "D2"), {"contrasts": ["glycine"]}, "A:GLY:2", ("D1", "D2")),
            ("alanine", ("T2", "T1"), {}, "A:ALA:2", ("T1", "T2"))):
        published = publish(tag, systems, **options)
        decision, = published["decisions"]
        assert decision["status"] == "generated" and decision["composition"] == "structural_profile"
        assert published["contrasts"] == {tag: {"reference": pair[0], "target": pair[1]}}
        # Only the subset's residue, system estimates and contrast are drawn, exactly as inferred.
        assert set(drawn) == {item for item in expected if item[3] == residue and item[2] in systems}
        assert {item[1:3] for item in drawn if item[0] == "contrast"} == {pair}

    # Different residues on one position are refused for the profile, by name; the publication still completes.
    for tag, systems in (("all", ("D1", "D2", "T1", "T2")), ("cross", ("D1", "T1"))):
        decision, = publish(tag, systems)["decisions"]
        assert decision["status"] == "unsupported" and not drawn
        assert "Sequence position 2 holds different saved residues" in decision["reason"]
        assert "A:GLY:2" in decision["reason"] and "A:ALA:2" in decision["reason"]
    # An explicitly selected profile refuses the whole publication instead, and writes nothing.
    with pytest.raises(ValueError, match="never matched by position"):
        publish("explicit", ("D1", "T1"), baseline=False,
                figures=[{"measurement": {"estimator_id": "rmsf", "run_id": "ca",
                                          "scientific_id": request.key.scientific_id}, "family": "profile"}])
    assert not (tmp_path / "publication-explicit").exists()

    # A receipt without recorded range systems plans every range, as before, so the subset is refused, not drawn.
    receipt["scalars"] = [{k: v for k, v in r.items() if k != "systems"} for r in receipt["scalars"]]
    (stats / "manifest.json").write_text(json.dumps(receipt))
    decision, = publish("unrecorded", ("D1", "D2"))["decisions"]
    assert decision["status"] == "unsupported" and "different saved residues" in decision["reason"]

    # Recorded range systems must be the systems of the range's records, read or left unplanned.
    for tag, systems in (("misread", ["D1"]), ("misplanned", ["T1", "T2"])):
        receipt["scalars"] = [{**r, "systems": systems if r["group"][1] == "A:GLY:2" else ["T1", "T2"]}
                              for r in receipt["scalars"]]
        (stats / "manifest.json").write_text(json.dumps(receipt))
        with pytest.raises(ValueError, match=r"records systems .* but its records hold \['D1', 'D2'\]"):
            publish(tag, ("D1", "D2"))
        assert not (tmp_path / f"publication-{tag}").exists()
