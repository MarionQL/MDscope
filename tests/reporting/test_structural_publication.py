"""Second canonical slice from source/fitted residue evidence to review PDFs."""

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.analyses.structure.burial import publish_burial
from mdscope.config.runs import bind_measurement_selections, measurement_requests
from mdscope.contracts.outputs import EvidenceBinding, ObservationState
from mdscope.contracts.statistics import ReplicaSource, SystemDefinition
from mdscope.core.provenance import file_digest
from mdscope.pipeline.observers import FitReference, build_observers, evidence_root, plan_replica
from mdscope.pipeline.streaming import run_replica
from mdscope.reporting.production import publish_project
from mdscope.reporting.prepare import contiguous_segments
from mdscope.statistics.manifest import write_statistics
from mdscope.statistics.rmsf import infer_rmsf
from mdscope.statistics.surface import infer_surface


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
        topology.add_TopologyAttr("names", ["N", "C", "O"] + ["CA"] * 8 + ["O5", "OX"])
        topology.add_TopologyAttr("chainIDs", ["FIT"] * 3 + ["A"] * 6 + ["B"] * 2 + ["A", "ENV"])
        topology.add_TopologyAttr("resnames", ["ALA"] * 10)
        # Chain B restarts its biological numbering; positions come from resids.
        topology.add_TopologyAttr("resids", [1, *range(1, 7), 1, 2, 1])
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
                group = (chain, f"{chain}:ALA:{index if chain == 'A' else index - 6}")
                sources = {
                    r: ReplicaSource(derived if request == burial else evidence_root(root, request.key),
                                     binding if request == burial else plan.bindings[request.key],
                                     SystemDefinition((("protein", 1),), "fixture chemistry", r[1]))
                    for r, (root, plan, binding, derived) in tables.items()}
                if request == rmsf:
                    yield from infer_rmsf(request, sources, group, contrast=systems,
                                          fit_definition="three-site shared fit")
                else:
                    yield from infer_surface(request, sources, group, contrast=systems)

    numerical = tmp_path / "statistics"
    rows = tuple(records())
    missing = [r for r in rows if r.measurement.estimator_id != "rmsf" and r.group == ("A", "A:ALA:5")]
    assert missing and all(r.value is None for r in missing)
    write_statistics(numerical, rows)
    cfg = {"structural_publication": {
        "formats": ["pdf", "svg", "png"],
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
    assert len(list(output.glob("*.png"))) == 3
    svg_paths = list(output.glob("*.svg"))
    assert len(svg_paths) == 3
    for path in svg_paths:
        svg = path.read_text()
        assert "Chain A" in svg and "Chain B" in svg and "Supported sequence" in svg

    from tests.reporting.test_saved_profiles import figure

    saved = tmp_path / "publication-saved"
    publish_project({"saved_publication": {**cfg["structural_publication"], "formats": ["svg", "png"],
                                          "study_label": "Synthetic scientific demonstration",
                                          "figures": [figure(parents[1].key, "profile"), figure(rmsf.key, "profile")]}},
                    numerical, saved, measurement_context=requests)
    assert file_digest(saved / "records.jsonl") == file_digest(numerical / "records.jsonl")
    assert all("Supported sequence" in svg.read_text() for svg in saved.glob("*.svg"))
    legends = " ".join(svg.read_text() for svg in saved.glob("*.svg"))
    assert "Solvent-accessible surface area (SASA)" in legends and "Root-mean-square fluctuation (RMSF)" in legends




def _lipid_system(root, request, replica, *, sterol, names=("C1", "C2")):
    """Two bonded two-site lipids, and optionally one sterol, far apart in vacuum."""
    count = 5 if sterol else 4
    topology = mda.Universe.empty(count, n_residues=count // 2 + sterol, trajectory=True,
                                  atom_resindex=[0, 0, 1, 1] + [2] * sterol)
    topology.add_TopologyAttr("names", list(names) * 2 + ["O1"] * sterol)
    topology.add_TopologyAttr("elements", [name[0] for name in names] * 2 + ["O"] * sterol)
    topology.add_TopologyAttr("bonds", [(0, 1), (2, 3)])
    anchors = {"lipid": np.array([0, 2]), "sterol": np.array([4] if sterol else [], dtype=np.int64)}
    plan = plan_replica((request,), topology, root, replica=replica, trajectory_id="lipids",
                        species_anchors=anchors)
    xyz = np.zeros((6, count, 3))
    xyz[:, :, 0] = np.arange(count) * 20
    run_replica(plan, build_observers(plan),
                lambda: topology.copy().load_new(xyz, format=MemoryReader, dt=1.), root,
                chunk_frames=3, encoding="npy")
    composition = (("lipid", 2), ("sterol", 1)) if sterol else (("lipid", 2),)
    return ReplicaSource(evidence_root(root, request.key), plan.bindings[request.key],
                         SystemDefinition(composition, "whole bonded lipid", replica[1]))


def test_absent_lipid_type_category_publication(tmp_path, monkeypatch):
    request, = measurement_requests({"analyses": {"sasa": {"enabled": True, "target_selection": "all",
                                                           "grouping": "molecular_type", "n_points": 3000}}})
    systems = (("project-1", "mixed"), ("project-2", "sterol-free"))
    replicas = {(*systems[0], "r"): True, (*systems[1], "r"): False}
    base = {replica: _lipid_system(tmp_path / replica[1], request, replica, sterol=sterol)
            for replica, sterol in replicas.items()}
    rows = []
    for category in ("lipid", "sterol"):
        rows.extend(infer_surface(request, base, (category,), contrast=systems))
    status = {(row.group[0], row.record_kind, row.system): row.observation_status for row in rows}
    absent = ObservationState.ABSENT_POPULATION
    assert status["sterol", "system", systems[1]] == absent
    assert status["sterol", "replica", systems[1]] == absent
    assert status["sterol", "contrast", systems[1]] == absent
    assert status["sterol", "system", systems[0]] == ObservationState.OBSERVED
    lipid = next(row for row in rows if row.group == ("lipid",) and row.record_kind == "contrast")
    assert lipid.value == pytest.approx(0, abs=1e-9)
    numerical = tmp_path / "statistics"
    write_statistics(numerical, tuple(rows))
    cfg = {"structural_publication": {"systems": [{"project": p, "system": s, "color": c}
                                                  for (p, s), c in zip(systems, ("#AA4B26", "#006971"))]}}
    monkeypatch.setattr(mda, "Universe", lambda *a, **k: pytest.fail("The renderer must not open trajectories"))
    output = tmp_path / "publication"
    publish_project(cfg, numerical, output)
    assert file_digest(output / "records.jsonl") == file_digest(numerical / "records.jsonl")
    svg, = (path.read_text() for path in output.glob("*.svg"))
    assert "sterol" in svg and "absent population" in svg


def test_surface_inference_requires_exact_site_chemistry(tmp_path):
    request, = measurement_requests({"analyses": {"sasa": {"enabled": True, "target_selection": "all",
                                                           "grouping": "molecular_type", "n_points": 300}}})
    left = _lipid_system(tmp_path / "a", request, ("p", "a", "r"), sterol=False)
    right = _lipid_system(tmp_path / "b", request, ("p", "b", "r"), sterol=False, names=("C1", "C3"))
    sources = {("p", "a", "r"): left, ("p", "b", "r"): right}
    with pytest.raises(ValueError, match="exact compatible residue or site chemistry"):
        list(infer_surface(request, sources, ("lipid",), contrast=(("p", "a"), ("p", "b"))))
    # Replicas of one system must bind the same surface population.
    twin = _lipid_system(tmp_path / "c", request, ("p", "a", "s"), sterol=False, names=("C1", "C3"))
    with pytest.raises(ValueError, match="Bound molecular populations differ between replicas"):
        list(infer_surface(request, {("p", "a", "r"): left, ("p", "a", "s"): twin}, ("lipid",)))
