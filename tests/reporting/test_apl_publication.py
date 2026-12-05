"""Synthetic YAML to saved APL evidence, inference, exact exports and figures."""

from copy import deepcopy
import json

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest
import yaml

from mdscope.config.runs import measurement_requests
from mdscope.core.provenance import file_digest
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from mdscope.pipeline.streaming import run_replica
from mdscope.reporting import production
from mdscope.reporting.render import interval_color
from mdscope.statistics import dispatch
from mdscope.statistics.dispatch import ReplicaEvidence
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
            saved[replica] = ReplicaEvidence(evidence_root(output, request.key), plan.bindings[request.key],
                                             (("LIP", 5),), (("LIP", 5),), "fixture chemistry", system[1])

    statistics_root = tmp_path / "statistics"
    records = list(dispatch.infer_measurement(request, saved, contrast=systems))
    lower = [record for record in records if record.group == ("lower",) and record.record_kind == "contrast"]
    assert [record.value for record in lower] == [10]
    write_statistics(statistics_root, records)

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
