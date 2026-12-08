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


def _publish(root, systems, rows, selections, **options):
    stats, output = root / "statistics", root / "publication"
    write_statistics(stats, rows)
    setup = {"systems": [{"project": p, "system": s, "color": color}
                         for (p, s), color in zip(systems, ("#AA4B26", "#006971"), strict=True)],
             "formats": ["svg"], "figures": selections, **options}
    publish_project({"saved_publication": setup}, stats, output)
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
    ])
    entries = manifest(output)["figures"]
    dssp = next(entry for entry in entries if entry["plan"]["measurement"]["estimator_id"] == "dssp")
    assert not dssp["plan"]["eligible"] and not dssp["artifacts"]
    assert all(entry["artifacts"] for entry in entries if entry is not dssp)
    categories = [entry for entry in entries if entry["plan"]["geometry"] == "categories"]
    quantity_titles = {tuple(entry["plan"]["axes"]): (output / entry["artifacts"][0]).read_text()
                       for entry in categories}
    assert f"State conditioned mean · {conditional.key.run_id} · Conditional outcome" in quantity_titles[("category",)]
    assert f"State conditioned mean · {conditional.key.run_id} · State occupancy" in quantity_titles[("state_occupancy",)]
    corr = next(entry for entry in entries if entry["plan"]["measurement"]["estimator_id"] == "correlations")
    svg = (output / corr["artifacts"][0]).read_text()
    assert "X − Y" in svg and "coordination_count/coordination" in svg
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
    ])
    assert all(entry["artifacts"] for entry in manifest(output)["figures"])
