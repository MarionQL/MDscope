"""Representative scientific producers exercised through saved-only publication."""

import json

import numpy as np
import pytest

from mdscope.analyses.structure.dssp import dssp_fractions
from mdscope.contracts.measurements import DSSP_STATES
from mdscope.contracts.statistics import ReplicaSource, SystemDefinition
from mdscope.pipeline.observers import evidence_root
from mdscope.reporting.production import publish_project
from mdscope.statistics.derived import infer_paired
from mdscope.statistics.manifest import write_statistics
from mdscope.statistics.pairwise import infer_pairwise
from tests.analyses import test_displacement as motion
from tests.analyses import test_distributions as distribution
from tests.reporting.test_saved_profiles import figure, manifest
from tests.statistics.test_derived import POLICY, REQUESTS, X, Y, _build, _dssp_sasa, _episodes, _paired, _sources


def _publish(root, systems, rows, selections, *, context=(), labels=None, **options):
    stats, output = root / "statistics", root / "publication"
    write_statistics(stats, rows)
    labels = labels or tuple(f"Synthetic system {system}" for _, system in systems)
    setup = {"systems": [{"project": p, "system": s, "label": label, "color": color}
                         for (p, s), color, label in zip(systems, ("#AA4B26", "#006971"), labels, strict=True)],
             "formats": ["svg", "png"], "figures": selections,
             "study_label": "Synthetic scientific demonstration", **options}
    config = {"saved_publication": setup}
    (root / "publication.yaml").write_text(json.dumps(config, indent=2) + "\n")
    publish_project(config, stats, output, measurement_context=context)
    assert (stats / "records.jsonl").read_bytes() == (output / "records.jsonl").read_bytes()
    return output


def test_actual_derived_and_pair_publication(tmp_path_factory):
    root = tmp_path_factory.getbasetemp() / "publication-review-derived"
    built = _build(root / "sources")
    correlation, survival, rmst = (REQUESTS[run] for run in ("correlation", "survival", "rmst"))
    coord, contact = (REQUESTS[run] for run in ("coordination", "pairs"))
    paired = _paired(correlation, built, contrast=(Y, X))
    assert all(len(r.group) == 1 and r.pair_features[0][1] == ("A:GLY:1", "SOL")
               and r.pair_features[1][1] == ("A:GLY:3", "SOL") for r in paired)
    stored = next(r for r in paired if r.record_kind == "contrast")
    assert (stored.system, stored.reference_system) == (X, Y)
    assert stored.value == pytest.approx(
        next(r.value for r in paired if r.record_kind == "system" and r.system == X)
        - next(r.value for r in paired if r.record_kind == "system" and r.system == Y))

    # The same accepted full-state evidence roles feed a genuine paired result.
    labels = {(*X, "1"): "HGECHGEC", (*Y, "1"): "EEEEEEEE"}
    areas = {(*X, "1"): np.arange(8.), (*Y, "1"): np.arange(8.) + 5}
    conditional, parents, sources = _dssp_sasa(root / "dssp-source", labels, areas)
    conditioned = list(infer_paired(conditional, parents, sources, POLICY, contrast=(X, Y)))
    fractions = dssp_fractions(np.array([[DSSP_STATES.index(c)] for c in labels[(*X, "1")]]),
                               np.ones((8, 1), bool), {"helix": "HG"})
    assert next(r.value for r in conditioned if r.record_kind == "system" and r.system == X
                and r.metric_coordinate == ("state_occupancy",)) == fractions["helix"][0]
    assert next(r.value for r in conditioned if r.record_kind == "system" and r.system == Y
                and r.metric_coordinate == ("state_occupancy",)) == 0.

    lookup = {(r.record_kind, r.system, r.metric_coordinate): r for r in conditioned}
    assert lookup["system", X, ()].value == 2.5
    assert lookup["system", Y, ()].conditional_support.status == "state_absent"
    assert lookup["contrast", Y, ()].value is None
    assert lookup["contrast", Y, ("state_occupancy",)].value == -.5

    episodes = _episodes(survival, built, contrast=(X, Y))
    assert any(r.episode_support and r.episode_support.at_risk is not None for r in episodes)
    pair_rows = list(infer_pairwise(contact, _sources(built, "pairs"), POLICY, contrast=(X, Y)))
    contact_pair = ("A:GLY:1", "W:SOL:1")
    assert next(r.value for r in pair_rows if r.group == contact_pair and r.system == X
                and r.record_kind == "system") > .2
    output = _publish(root, (X, Y), [
        *paired, *episodes, *_episodes(rmst, built, contrast=(X, Y)),
        *infer_pairwise(coord, _sources(built, "coordination"), POLICY, contrast=(X, Y)),
        *pair_rows, *conditioned,
    ], [
        figure(correlation.key, "pairwise"), figure(survival.key, "profile"), figure(rmst.key, "pairwise"),
        figure(coord.key, "pairwise"), figure(conditional.key, "categorical"), figure(parents[0].key, "profile"),
        figure(contact.key, "pairwise", connectivity={"local_separation": 2, "tracks": [
            {"label": "Chain A", "nodes": [{"id": contact_pair[0], "position": 1}]},
            {"label": "Chain W", "nodes": [{"id": contact_pair[1], "position": 1}]},
        ]}),
    ], context=(correlation, survival, rmst, coord, contact, conditional, *parents))
    entries = manifest(output)["figures"]
    dssp = next(entry for entry in entries if entry["plan"]["measurement"]["estimator_id"] == "dssp")
    assert not dssp["plan"]["eligible"] and not dssp["artifacts"]
    assert all(entry["artifacts"] for entry in entries if entry is not dssp)
    categories = [entry for entry in entries if entry["plan"]["geometry"] == "categories"]
    quantity_titles = {tuple(entry["plan"]["axes"]): (output / entry["artifacts"][0]).read_text()
                       for entry in categories}
    assert "Conditional Solvent-accessible surface area (SASA)" in quantity_titles[("category",)]
    assert "state never visited" in quantity_titles[("category",)]
    assert "No supported direct contrasts" in quantity_titles[("category",)]
    assert "Ala 2 (chain A)" in quantity_titles[("category",)]
    assert "State occupancy" in quantity_titles[("state_occupancy",)]
    assert "DSSP HG" in quantity_titles[("state_occupancy",)]
    assert "State observations / valid labels" in quantity_titles[("state_occupancy",)]
    assert lookup["system", Y, ("state_occupancy",)].conditional_support.valid_labels == 8
    outcome = quantity_titles[("category",)]
    assert "Mean of valid outcomes in the selected state" in outcome
    episode = next(entry for entry in entries if entry["plan"]["measurement"]["estimator_id"] == "event_survival_function")
    survival_svg = (output / episode["artifacts"][0]).read_text()
    assert "Sample interval 1 ps" in survival_svg and "Observed span" in survival_svg and "Horizon 2 ps" in survival_svg
    receipt = manifest(output)
    assert set(receipt["artifacts"]) == {"records.jsonl", *(f for entry in entries for f in entry["artifacts"])}
    assert {p.name for p in output.iterdir()} == {"manifest.json", *receipt["artifacts"]}
    corr = next(entry for entry in entries if entry["plan"]["measurement"]["estimator_id"] == "correlations")
    svg = (output / corr["artifacts"][0]).read_text()
    assert "Synthetic system X" in svg and "− Synthetic system Y" in svg and "Spearman correlation" in svg
    assert "Gly 1 (chain A)" in svg and "Unique coordinating entities" in svg
    assert any(path.name.endswith("_connections.svg") for path in output.glob("*.svg"))
    assert any(name.endswith("/unsupported") for row in entries for name in row.get("support", {}))
    with (output / "records.jsonl").open() as exported:
        assert next(row["pair_features"] for row in map(json.loads, exported)
                    if row["measurement"]["estimator_id"] == "correlations")[1][1] == ["A:GLY:3", "SOL"]


def test_actual_distribution_and_displacement_publication(tmp_path_factory):
    root = tmp_path_factory.getbasetemp() / "publication-review-physical"
    density, = distribution.requests(review_density=distribution.density(
        "density_3d", [[-4., 0., 4.], [-4., 0., 4.], [-4., 0., 4.]]))
    msd = motion.request("multi_origin_msd", name="review_msd")
    history = motion.request("single_origin_msd", name="review_motion")
    densities, movements, histories = {}, {}, {}
    for index, system in enumerate((X, Y)):
        replica = (*system, "r1")
        xyz = np.stack([distribution.POSITIONS] * 4)
        xyz[:, 1, 2] += 2. * index
        density_root = root / f"density-{index}"
        plan, _ = distribution.stream((density,), density_root, xyz=xyz, replica=replica)
        densities[replica] = ReplicaSource(evidence_root(density_root, density.key), plan.bindings[density.key],
                                          SystemDefinition((("fixture", 1),), "water fixture", system[1]))
        motion_root = root / f"motion-{index}"
        plan, _ = motion.run((msd, history), motion_root, replica=replica,
                             opener=lambda: motion.trajectory(speed=index + 1))
        movements.update(motion.saved(motion_root, msd, plan))
        histories.update(motion.saved(motion_root, history, plan))
    density_rows = list(distribution.infer_distributions(density, densities, contrast=(X, Y)))
    motion_rows = list(motion.infer_displacement(msd, movements, contrast=(X, Y)))
    history_rows = list(motion.infer_displacement(history, histories))
    observed = next(r for r in motion_rows if r.group == ("alpha", "lower") and r.metric_coordinate == (3.,)
                    and r.system == Y and r.record_kind == "contrast")
    assert observed.value == pytest.approx(27.) and observed.confidence_interval is None
    output = _publish(root, (X, Y), [*density_rows, *motion_rows, *history_rows], [
        figure(density.key, "profile", slices=[{"axis": "z", "at": z} for z in (-2., 2.)]),
        figure(msd.key, "profile"), figure(history.key, "profile", history=True),
    ], context=(density, msd, history))
    assert all(entry["artifacts"] for entry in manifest(output)["figures"])


def test_actual_enrichment_publication_has_interpretable_reference(tmp_path_factory):
    from tests.statistics.test_composition import POLICY, REQUEST, SYSTEMS, fixture, infer_composition

    root = tmp_path_factory.getbasetemp() / "publication-review-enrichment"
    _, sources = fixture(root / "sources")
    rows = tuple(infer_composition(REQUEST, sources, POLICY, contrast=SYSTEMS))
    output = _publish(root, SYSTEMS, rows, [figure(REQUEST.key, "categorical")], context=(REQUEST,),
                      labels=("Synthetic condition A", "Synthetic condition B"))
    entry, = manifest(output)["figures"]
    svg = (output / entry["artifacts"][0]).read_text()
    assert all(label in svg for label in ("CHL", "SOD", "SOL", "contact shell",
                                          "Difference in enrichment ratios", "Local / reference mole fraction (ratio)"))
    assert "matched-reference mole fraction" in svg and "Contact cutoff 4 Å" in svg
    assert "neutral ratio 1" in svg and "neutral difference 0" in svg


def test_ordered_connectivity_from_saved_local_long_and_cross_chain_contacts(tmp_path_factory):
    import MDAnalysis as mda
    from MDAnalysis.coordinates.memory import MemoryReader

    from mdscope.config.runs import measurement_requests
    from mdscope.pipeline.observers import build_observers, plan_replica
    from mdscope.pipeline.streaming import run_replica

    root = tmp_path_factory.getbasetemp() / "publication-review-connectivity"
    request, = measurement_requests({"analyses": {"contacts": {"runs": {"ordered_demo": {
        "estimator": "contact_occupancy", "left": "name CA", "right": "name CB", "cutoff_A": 3.,
    }}}}})
    sources = {}
    for side, system in enumerate((X, Y)):
        replica = (*system, "r")
        topo = mda.Universe.empty(4, n_residues=4, atom_resindex=np.arange(4), trajectory=True)
        topo.add_TopologyAttr("bonds", [])
        topo.add_TopologyAttr("names", ["CA", "CB", "CB", "CB"])
        topo.add_TopologyAttr("resnames", ["ALA", "SER", "LEU", "TYR"])
        topo.add_TopologyAttr("resids", [1, 2, 8, 4])
        topo.add_TopologyAttr("chainIDs", ["A", "A", "A", "B"])
        xyz = np.zeros((10, 4, 3))
        for index, count in enumerate(((5, 7, 3), (8, 4, 4))[side], 1):
            xyz[:, index, index % 3] = np.where(np.arange(10) < count, 2., 7.)
        raw = root / "inputs" / system[1]
        planned = plan_replica((request,), topo, raw, replica=replica, trajectory_id=system[1])
        run_replica(planned, build_observers(planned), lambda: topo.copy().load_new(
            xyz, format=MemoryReader, dimensions=np.tile([30, 30, 30, 90, 90, 90], (10, 1))), raw,
            chunk_frames=5, encoding="npy")
        sources[replica] = ReplicaSource(evidence_root(raw, request.key), planned.bindings[request.key],
                                         SystemDefinition((("protein", 1),), "synthetic two-chain peptide", system[1]))
    rows = tuple(infer_pairwise(request, sources, POLICY, contrast=(X, Y)))
    groups = (("A:ALA:1", "A:SER:2"), ("A:ALA:1", "A:LEU:8"), ("A:ALA:1", "B:TYR:4"))
    contrasts = {row.group: row.value for row in rows if row.record_kind == "contrast"}
    assert [contrasts[group] for group in groups] == pytest.approx([.3, -.3, .1])
    tracks = [{"label": chain, "nodes": [{"id": key, "position": pos} for key, pos in entries]}
              for chain, entries in [("Chain A", (("A:ALA:1", 1), ("A:SER:2", 2), ("A:LEU:8", 8))),
                                     ("Chain B", (("B:TYR:4", 4),))]]
    output = _publish(root, (X, Y), rows, [figure(request.key, "pairwise", connectivity={
        "local_separation": 2, "tracks": tracks})], context=(request,))
    svg, = output.glob("*_connections.svg")
    expected = ("Ser 2 (chain A)", "Leu 8 (chain A)", "Tyr 4 (chain B)", "Neutral difference",
                "Interval unavailable", "arrowheads show ordered pair direction")
    text = svg.read_text()
    assert all(term in text for term in expected)
