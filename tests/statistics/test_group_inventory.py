"""Complete canonical group inventories for residue- and population-resolved inference."""

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import ObservationState
from mdscope.contracts.statistics import InferencePolicy, ReplicaSource
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from mdscope.pipeline.streaming import run_replica
from tests.system_definitions import census_definition
from mdscope.statistics.dispatch import group_inventory, infer_configured

REQUEST, = measurement_requests({"analyses": {"structure": {"sasa": {"default": {"target_selection": "all",
                                                       "grouping": "molecular_type", "n_points": 300}}}}})
POLICY = InferencePolicy(seed=3, draws=50, block_frames=2)
SYSTEMS = ("mixed", "free")


def _replica(root, replica, *, sterol, declared=("lipid", "sterol"), lipid="lipid", buried=False):
    """Two bonded two-site lipids and optionally one sterol oxygen.

    ``declared`` lists the species the topology binding declares; a declared
    species with no molecules is an absent population. A ``buried`` sterol
    sits 0.1 Å from a lipid carbon centre, inside its expanded sphere, so its
    measured SASA is zero.
    """
    count = 5 if sterol else 4
    topology = mda.Universe.empty(count, n_residues=2 + sterol, trajectory=True,
                                  atom_resindex=[0, 0, 1, 1] + [2] * sterol)
    topology.add_TopologyAttr("names", ["C1", "C2"] * 2 + ["O1"] * sterol)
    topology.add_TopologyAttr("elements", ["C"] * 4 + ["O"] * sterol)
    topology.add_TopologyAttr("bonds", [(0, 1), (2, 3)])
    anchors = {lipid: np.array([0, 2])}
    if "sterol" in declared:
        anchors["sterol"] = np.array([4] if sterol else [], dtype=np.int64)
    plan = plan_replica((REQUEST,), topology, root, replica=replica, trajectory_id="lipids",
                        species_anchors=anchors)
    xyz = np.zeros((8, count, 3))
    xyz[:, :4, 0] = np.arange(4) * 20
    if sterol:
        xyz[:, 4, 0] = 0.1 if buried else 80
    run_replica(plan, build_observers(plan),
                lambda: topology.copy().load_new(xyz, format=MemoryReader, dt=1.), root,
                chunk_frames=4, encoding="npy")
    composition = ((lipid, 2), ("sterol", 1)) if sterol else ((lipid, 2),)
    return ReplicaSource(evidence_root(root, REQUEST.key), plan.bindings[REQUEST.key],
                         census_definition(composition))


def _records(sources):
    return list(infer_configured(REQUEST, {REQUEST.key: sources}, POLICY, contrasts=(SYSTEMS,)))


def test_valid_absence_and_measured_zero_remain_in_the_inventory(tmp_path):
    sources = {}
    for number in ("1", "2"):
        mixed, free = (SYSTEMS[0], number), (SYSTEMS[1], number)
        sources[mixed] = _replica(tmp_path / "-".join(mixed), mixed, sterol=True, buried=True)
        sources[free] = _replica(tmp_path / "-".join(free), free, sterol=False)
    groups, _ = group_inventory(REQUEST, sources, budget_bytes=1 << 24)
    assert {group: set(systems) for group, systems in groups.items()} == {
        ("lipid",): set(SYSTEMS), ("sterol",): set(SYSTEMS)}
    rows = _records(sources)
    status = {(row.group, row.record_kind, row.system): row for row in rows}
    absent = status[("sterol",), "system", SYSTEMS[1]]
    zero = status[("sterol",), "system", SYSTEMS[0]]
    # The sterol-free system keeps its declared sterol as an absent population...
    assert absent.observation_status == ObservationState.ABSENT_POPULATION and absent.value is None
    # ...while the buried sterol is a measured zero, not a missing value.
    assert zero.observation_status == ObservationState.OBSERVED and zero.value == pytest.approx(0, abs=1e-9)
    assert {row.group for row in rows} == {("lipid",), ("sterol",)}


def test_a_group_another_system_does_not_publish_keeps_its_estimates_and_reports_the_contrast(tmp_path):
    left, right = (SYSTEMS[0], "1"), (SYSTEMS[1], "1")
    sources = {left: _replica(tmp_path / "a", left, sterol=True),
               # This replica declares no sterol population at all: it is not an absence.
               right: _replica(tmp_path / "b", right, sterol=False, declared=("lipid",))}
    reported = []
    rows = list(infer_configured(REQUEST, {REQUEST.key: sources}, POLICY, contrasts=(SYSTEMS,),
                                 incompatible=lambda pair, reason: reported.append((pair, reason))))
    # The sterol has an estimate only where it is published, never a fabricated absence elsewhere.
    assert {(row.group, row.record_kind, row.system) for row in rows if row.record_kind != "replica"} == {
        (("lipid",), "system", SYSTEMS[0]), (("lipid",), "system", SYSTEMS[1]), (("lipid",), "contrast", SYSTEMS[1]),
        (("sterol",), "system", SYSTEMS[0])}
    assert reported == [(SYSTEMS, "A compared system does not publish the canonical group")]
    # Estimates are those of the same study inferred without contrasts.
    assert [row for row in rows if row.record_kind != "contrast"] == list(
        infer_configured(REQUEST, {REQUEST.key: sources}, POLICY))
    with pytest.raises(ValueError, match="does not publish the canonical group"):
        _records(sources)


def test_differing_inventories_within_a_system_are_refused(tmp_path):
    first, second = (SYSTEMS[0], "1"), (SYSTEMS[0], "2")
    sources = {first: _replica(tmp_path / "a", first, sterol=False),
               second: _replica(tmp_path / "b", second, sterol=False, lipid="popc")}
    with pytest.raises(ValueError, match=r"does not publish canonical groups .* every replica of mixed"):
        group_inventory(REQUEST, sources, budget_bytes=1 << 24)
    # Across systems the same inventories are each system's own.
    other = (SYSTEMS[1], "1")
    groups, _ = group_inventory(REQUEST, {first: sources[first], other: _replica(tmp_path / "c", other, sterol=False,
                                                                                lipid="popc")},
                                budget_bytes=1 << 24)
    assert groups == {("lipid",): (SYSTEMS[0],), ("popc",): (SYSTEMS[1],), ("sterol",): SYSTEMS[::-1]}


def test_group_inventory_is_admitted_before_loading(tmp_path, monkeypatch):
    from mdscope.core import evidence_io
    from mdscope.statistics import surface

    left, right = (SYSTEMS[0], "1"), (SYSTEMS[1], "1")
    sources = {left: _replica(tmp_path / "a", left, sterol=True),
               right: _replica(tmp_path / "b", right, sterol=False)}
    manifest = sources[left].root / "manifest.json"
    manifest.write_bytes(manifest.read_bytes() + b" " * (128 << 10))
    retained = sum(evidence_io.manifest_retained_bytes(source.root) for source in sources.values())
    reload = max(evidence_io.manifest_decode_bytes(source.root, REQUEST.key) for source in sources.values())
    minimum = retained + reload
    load, reads = evidence_io._load_manifest, []

    def record(path):
        reads.append(path)
        return load(path)

    monkeypatch.setattr(evidence_io, "_load_manifest", record)
    with pytest.raises(ValueError, match=f"before manifests are read: needs {minimum} bytes"):
        group_inventory(REQUEST, sources, budget_bytes=minimum - 1)
    assert not reads
    assert group_inventory(REQUEST, sources, budget_bytes=minimum) == (
        {("lipid",): SYSTEMS[::-1], ("sterol",): SYSTEMS[::-1]}, reload)
    assert reads == [sources[replica].root for replica in sorted(sources)]

    def infer(request, own, group, *, budget_bytes, **kwargs):
        assert budget_bytes == reload
        yield group

    monkeypatch.setattr(surface, "infer_surface", infer)
    assert list(infer_configured(REQUEST, {REQUEST.key: sources},
                                budget_bytes=minimum)) == [("lipid",), ("sterol",)]
