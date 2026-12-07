"""Synthetic YAML to saved APL evidence, inference, exact exports and figures."""

from copy import deepcopy
from dataclasses import replace
import json

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest
import yaml

from mdscope.config.runs import measurement_requests
from mdscope.contracts.statistics import ReplicaSource, SystemDefinition
from mdscope.core.provenance import file_digest
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from mdscope.pipeline.streaming import run_replica
from mdscope.reporting import production
from mdscope.config.reporting import scalar_publication_plan
from mdscope.reporting.prepare import plan_figures, prepare_figure
from mdscope.reporting.saved_products import iter_statistical_records, read_statistics_inventory
from mdscope.reporting.render import interval_color
from mdscope.statistics import dispatch
from mdscope.statistics.manifest import write_statistics

YAML = """
analyses:
  membrane:
    enabled: true
    headgroup_selection: name P
scalar_publication:
  formats: [pdf, svg]
  systems:
    - {project: project-a, system: plain, label: Plain, role: without_glycolipids}
    - {project: project-b, system: enriched, label: Enriched, role: with_glycolipids}
  compositions:
    membrane:
      - [area_per_lipid, default, lower]
      - [area_per_lipid, default, upper]
"""


def test_canonical_apl_workflow(tmp_path, monkeypatch):
    cfg = yaml.safe_load(YAML)
    saved = {}
    systems = (("project-a", "plain"), ("project-b", "enriched"))
    for side, system in enumerate(systems):
        # Both independent projects expand the same scientific request.
        request, = measurement_requests(yaml.safe_load(YAML))
        for index in (0, 1):
            replica = (*system, str(index))
            output = tmp_path / "-".join(replica)
            topology = mda.Universe.empty(10, n_residues=5, atom_resindex=np.repeat(np.arange(5), 2),
                                          trajectory=True)
            topology.add_TopologyAttr("names", (["P", "C"] if index == 0 else ["C", "P"]) * 5)
            topology.add_TopologyAttr("resnames", ["LIP"] * 5)
            topology.add_TopologyAttr("bonds", [(i, i + 1) for i in range(0, 10, 2)])
            anchors = np.arange(index, 10, 2)
            plan = plan_replica((request,), topology, output, replica=replica, trajectory_id="fixture",
                                species_anchors={"LIP": anchors})
            xyz = np.zeros((32, 10, 3), dtype=np.float32)
            xyz[:, :, 2] = np.repeat([8, 8, 12, 12, 12], 2)
            dimensions = np.tile([10 + 2 * side + index, 10, 20, 90, 90, 90], (32, 1))

            def open_trajectory():
                return topology.copy().load_new(xyz, format=MemoryReader, dimensions=dimensions, dt=1.)

            run_replica(plan, build_observers(plan), open_trajectory, output, chunk_frames=16, encoding="npy")
            saved[replica] = ReplicaSource(evidence_root(output, request.key), plan.bindings[request.key],
                                           SystemDefinition((("LIP", 5),), "fixture chemistry", system[1]))

    statistics_root = tmp_path / "statistics"
    records = list(dispatch.infer_measurement(request, saved, contrast=systems))
    lower = [record for record in records if record.group == ("lower",) and record.record_kind == "contrast"]
    assert [record.value for record in lower] == [10]
    write_statistics(statistics_root, records)

    systems_cfg, compositions, _, _ = scalar_publication_plan(cfg)
    _, _, inventory = read_statistics_inventory(statistics_root, budget_bytes=1 << 20)
    combined_plan, = plan_figures(inventory, systems_cfg, compositions, "combined")
    parts = tuple(plan_figures(inventory, systems_cfg, compositions, "separate"))
    budget = max(item["bytes"] for item in inventory.values()) * 8
    with pytest.raises(ValueError, match="plan exceeds"):
        list(iter_statistical_records(statistics_root, inventory, combined_plan, budget_bytes=budget))
    part_rows = list(iter_statistical_records(statistics_root, inventory, parts[0], budget_bytes=budget))
    assert {row.group for row in part_rows} == {("lower",)}
    for index, row in enumerate(part_rows):
        if row.record_kind == "system":
            break
    unsupported = replace(row, uncertainty_status="unsupported")
    del part_rows[index]
    for changed, message in [
        (unsupported, "disagrees with uncertainty status"),
        (replace(row, bootstrap_draws=0), "Invalid supported uncertainty"),
        (replace(row, resampling_algorithm=None), "Invalid supported uncertainty"),
        (replace(row, confidence_interval=None), "disagrees with uncertainty status"),
    ]:
        with pytest.raises(ValueError, match=message):
            prepare_figure(parts[0], [*part_rows, changed])

    # A display selector is ambiguous when scientific keys differ. An
    # explicit exact key still selects its own metric from the metadata.
    first, *rest = inventory
    alternate = (replace(first[0], scientific_id="a" * 64), *first[1:])
    with pytest.raises(ValueError, match="ambiguous"):
        list(plan_figures({**inventory, alternate: inventory[first]}, systems_cfg, compositions, "combined"))
    exact_plan = next(plan_figures({**inventory, alternate: inventory[first]}, systems_cfg,
                                  {"explicit": (first,)}, "combined"))
    assert exact_plan.record_keys == (first,)

    def forbidden(*args, **kwargs):
        pytest.fail("Publication may only read saved statistical records")

    monkeypatch.setattr(mda, "Universe", forbidden)
    monkeypatch.setattr(dispatch, "infer_measurement", forbidden)
    combined, separate = tmp_path / "combined", tmp_path / "separate"
    production.publish_project(cfg, statistics_root, combined)
    separate_cfg = deepcopy(cfg)
    separate_cfg["scalar_publication"]["mode"] = "separate"
    production.publish_project(separate_cfg, statistics_root, separate)
    assert len(tuple(combined.glob("*.svg"))) == 1
    assert len(tuple(separate.glob("*.svg"))) == 2
    exact = (statistics_root / "records.jsonl").read_bytes()
    assert (combined / "records.jsonl").read_bytes() == (separate / "records.jsonl").read_bytes() == exact
    receipt = json.loads((combined / "manifest.json").read_text())
    # A version 3 generation records its own recipe; no attestation is made or recorded.
    assert receipt["statistics_resampling_attestation"] is None
    for artifact, digest in receipt["artifacts"].items():
        assert file_digest(combined / artifact) == digest

    def fail(*args, **kwargs):
        raise RuntimeError("injected rendering failure")

    monkeypatch.setattr(production, "render_figure", fail)
    with pytest.raises(RuntimeError, match="injected rendering failure"):
        production.publish_project(cfg, statistics_root, tmp_path / "failed")
    assert not (tmp_path / "failed").exists() and not list(tmp_path.glob(".publication-*"))
    for artifact, digest in receipt["artifacts"].items():
        assert file_digest(combined / artifact) == digest
    altered = statistics_root / "records.jsonl"
    altered.write_bytes(exact.replace(b'"seed": 0', b'"seed": 1', 1))
    with pytest.raises(ValueError, match="digest differs"):
        production.publish_project(cfg, statistics_root, tmp_path / "altered")
    assert not (tmp_path / "altered").exists()
    altered.write_bytes(exact)


@pytest.mark.parametrize("bounds,ordered,expected", [
    ((0, 3), ("#006971", "#AA4B26"), ("#9EAFB6", "#9EAFB6")),
    ((-3, 0), ("#AA4B26", "#006971"), ("#9EAFB6", "#9EAFB6")),
    ((1, 3), ("#006971", "#AA4B26"), ("#006971", "#006971")),
    ((-3, -1), ("#AA4B26", "#006971"), ("#006971", "#006971")),
    (None, ("#006971", "#AA4B26"), ("#9EAFB6", "white")),
])
def test_interval_grammar(bounds, ordered, expected):
    assert interval_color(bounds, *ordered) == expected
