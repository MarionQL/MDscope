"""Second canonical slice from source/fitted residue evidence to review PDFs."""

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.analyses.structure.burial import publish_burial
from mdscope.config.runs import bind_measurement_selections, measurement_requests
from mdscope.contracts.outputs import EvidenceBinding
from mdscope.core.provenance import file_digest
from mdscope.pipeline.observers import FitReference, build_observers, evidence_root, plan_replica
from mdscope.pipeline.streaming import run_replica
from mdscope.reporting.production import publish_project
from mdscope.reporting.profiles import contiguous_segments
from mdscope.statistics.manifest import write_statistics
from mdscope.statistics.rmsf import RMSFSource, infer_rmsf
from mdscope.statistics.surface import SurfaceSource, infer_surface


def test_profile_segments_preserve_values_and_sequence_gaps():
    positions = [1, 2, 3, 4, 5, 6, 8, 9]
    observed = [True, True, True, True, False, True, True, True]
    assert [part.tolist() for part in contiguous_segments(positions, observed)] == [[0, 1, 2, 3], [5], [6, 7]]


def test_structural_publication_workflow(tmp_path, monkeypatch):
    runs = {"isolated": {"target_selection": "name CA", "occluder_selection": "name CA"},
            "environment": {"target_selection": "name CA", "occluder_selection": "name CA OX",
                            "reference_run": "isolated"}}
    analyses = {"analyses": {
        "sasa": {"enabled": True, "n_points": 3000, "runs": runs},
        "rmsf": {"runs": {"sites": {"selection": "name CA"}}},
    }}
    requests = measurement_requests(analyses)
    frame_requests = tuple(r for r in requests if not r.dependencies)
    burial = next(r for r in requests if r.key.estimator_id == "sasa_burial")
    parents = tuple(next(r for r in requests if r.key == key) for key in burial.dependencies)
    rmsf = next(r for r in requests if r.key.estimator_id == "rmsf")
    systems = (("project-1", "plain"), ("project-2", "enriched"))
    tables = {}
    for side, system in enumerate(systems):
        replica = (*system, "r")
        root = tmp_path / system[0]
        # Six selected backbone sites on A and two on B. Residue A5 has
        # an additional required atom outside the SASA target selection.
        resindex = np.r_[[0] * 3, np.arange(1, 9), 5, 9]
        topology = mda.Universe.empty(len(resindex), n_residues=10, atom_resindex=resindex, trajectory=True)
        topology.add_TopologyAttr("names", ["N", "C", "N"] + ["CA"] * 8 + ["O5", "OX"])
        topology.add_TopologyAttr("chainIDs", ["FIT"] * 3 + ["A"] * 6 + ["B"] * 2 + ["A", "ENV"])
        topology.add_TopologyAttr("resnames", ["ALA"] * 10)
        xyz = np.zeros((4, len(resindex), 3))
        fit = FitReference(np.arange(3), np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.]]))
        xyz[:, :3] = fit.positions
        xyz[:, 3:11, 0] = 10 + np.arange(8) * 10
        xyz[:, 3:11, 1] = (np.arange(4) % 2)[:, None] * (2 + side)
        xyz[:, 11, 0] = 55
        xyz[:, 12] = xyz[:, 3]
        xyz[:, 12, 0] += 4 - side
        plan = plan_replica(frame_requests, topology, root, replica=replica, trajectory_id="fixture", fit=fit)

        def reader():
            return topology.copy().load_new(xyz, format=MemoryReader, dt=1.)

        run_replica(plan, build_observers(plan), reader, root, chunk_frames=2, encoding="npy")
        table, bound = bind_measurement_selections(topology, requests)
        derived = root / "matched"
        publish_burial(derived, burial, parents, tuple(evidence_root(root, p.key) for p in parents),
                       table, bound, encoding="npy")
        tables[replica] = (root, plan, EvidenceBinding.from_resolved(burial, table, bound), derived)

    def records():
        for request in (rmsf, parents[1], burial):
            for index in range(1, 9):
                chain = "A" if index <= 6 else "B"
                position = index if chain == "A" else index - 6
                group = (chain, str(position))
                local = (chain, str(index))
                if request == rmsf:
                    sources = {r: RMSFSource(evidence_root(root, request.key), plan.bindings[request.key], local,
                                             r[1], "three-site shared fit")
                               for r, (root, plan, _, _) in tables.items()}
                    yield from infer_rmsf(request, sources, group, contrast=systems, sequence_position=position)
                else:
                    sources = {
                        r: SurfaceSource(derived if request == burial else evidence_root(root, request.key),
                                         binding if request == burial else plan.bindings[request.key],
                                         local, r[1], "matched alanine site")
                        for r, (root, plan, binding, derived) in tables.items()}
                    yield from infer_surface(request, sources, group, contrast=systems, sequence_position=position)

    numerical = tmp_path / "statistics"
    rows = tuple(records())
    missing = [r for r in rows if r.measurement.estimator_id != "rmsf" and r.group == ("A", "5")]
    assert missing and all(r.value is None for r in missing)
    write_statistics(numerical, rows)
    cfg = {"structural_publication": {
        "systems": [{"project": p, "system": s, "color": c}
                    for (p, s), c in zip(systems, ("#AA4B26", "#006971"))],
        "annotations": {"sequence": [{"kind": "region", "chain": "A", "start": 1, "end": 6,
                                      "label": "Supported sequence"}]},
    }}

    def forbidden(*args, **kwargs):
        pytest.fail("The renderer must not open trajectories")

    monkeypatch.setattr(mda, "Universe", forbidden)
    output = tmp_path / "publication"
    publish_project(cfg, numerical, output)
    assert file_digest(output / "records.jsonl") == file_digest(numerical / "records.jsonl")
    assert len(list(output.glob("*.pdf"))) == 3
    svg_paths = list(output.glob("*.svg"))
    assert len(svg_paths) == 3
    for path in svg_paths:
        svg = path.read_text()
        assert "Chain A" in svg and "Chain B" in svg and "Supported sequence" in svg

