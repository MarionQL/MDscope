"""Planning warns of pair runs by the groups their evidence will hold, before anything is measured."""
import json
import logging

import numpy as np
import pytest

from mdscope import cli
from mdscope.config.runs import measurement_requests, bind_measurement_selections
from mdscope.contracts.outputs import FrameGrid
from mdscope.core.evidence_io import write_evidence
from mdscope.pipeline import scale
from mdscope.pipeline.observers import build_observers, plan_replica
from tests.integration.test_complete_catalog import topology

PROTEIN, WATER = "chainID A", "resname SOL"
CONTACT = {"left": PROTEIN, "right": WATER, "cutoff_A": 4.}
HBOND = {"left": "chainID A and name N", "right": WATER, "hydrogens": "chainID A and name H",
         "acceptors": f"{WATER} and name O"}


def anchors(universe):
    """Named populations bind every molecule's bonded ownership, which molecular-type axes need."""
    return {name: universe.select_atoms(f"resname {name} and name {atom}").indices
            for name, atom in (("DPPC", "P"), ("POPC", "P"), ("SOL", "O"))}


# The run and its possible pairs: four chain A residues and fourteen waters.
RUNS = {
    "residue_pairs": ("contacts", "contact_occupancy", CONTACT, 4 * 14),
    "types": ("contacts", "contact_count", {**CONTACT, "axis_kinds": ["residue", "molecular_type"]}, 4),
    "participation": ("hydrogen_bonds", "hydrogen_bond_count", {
        **HBOND, "left": WATER, "hydrogens": f"{WATER} and name H1 H2", "axis_kinds": ["residue", "union"]}, 14),
    "unordered": ("contacts", "contact_occupancy", {**CONTACT, "right": PROTEIN}, 4 * 5 // 2),
    "hydrogen_bonds": ("hydrogen_bonds", "hydrogen_bond_count", HBOND, 4 * 14),
    "bridges": ("contacts", "shared_entity_bridge_occupancy", CONTACT, 4 * 3 // 2),
    "coordination": ("contacts", "coordination_count", CONTACT, None),
}


@pytest.mark.parametrize("name", RUNS)
def test_planned_group_counts_are_those_the_producer_stores(tmp_path, name):
    family, estimator, options, expected = RUNS[name]
    request, = measurement_requests({"analyses": {family: {estimator: {"run": options}}}})
    universe = topology()
    table, bound = bind_measurement_selections(universe, (request,), species_anchors=anchors(universe))
    assert scale.pair_groups(request, table, bound[request.key]) == expected
    if expected is not None:
        plan = plan_replica((request,), universe, tmp_path, replica=("s", "r"), trajectory_id="t" * 64,
                            species_anchors=anchors(universe))
        observer, = build_observers(plan)
        (_, reduction, _, _), = observer.reductions
        assert len(reduction.groups) == expected


def test_only_runs_above_the_threshold_warn(monkeypatch, caplog):
    request, = measurement_requests({"analyses": {"contacts": {"contact_occupancy": {"run": CONTACT}}}})
    table, bound = bind_measurement_selections(topology(), (request,))

    def warn():
        return scale.warn_large_pair_evidence(logging.getLogger("mdscope.test"), (request,), table, bound,
                                              chunk_frames=100, stage="plan", system="s")

    monkeypatch.setattr(scale, "PAIR_GROUP_WARNING", 56)
    assert warn() == [] and not caplog.records
    monkeypatch.setattr(scale, "PAIR_GROUP_WARNING", 55)
    record, = warn()
    assert record["code"] == "large_pair_evidence"
    assert record["context"] == {"stage": "plan", "system": "s", "measurement": "contact_occupancy/run",
                                 "groups": 56, "streams": 112}
    assert "contacts.contact_occupancy.run keeps evidence for 56 possible groups (112 streams)" in caplog.text
    assert "axis_kinds [residue, molecular_type]" in caplog.text


def _bound(name_or_options, estimator="contact_occupancy", family="contacts", named=False):
    request, = measurement_requests({"analyses": {family: {estimator: {"run": name_or_options}}}})
    universe = topology()
    table, bound = bind_measurement_selections(universe, (request,),
                                               species_anchors=anchors(universe) if named else None)
    return request, table, bound


LIPIDS = "resname DPPC POPC"


@pytest.mark.parametrize("family, estimator, options, kinds", [
    ("contacts", "contact_occupancy", CONTACT, ["residue", "molecular_type"]),
    ("contacts", "contact_occupancy", {**CONTACT, "left": WATER, "right": PROTEIN}, ["molecular_type", "residue"]),
    ("contacts", "contact_occupancy", {**CONTACT, "left": LIPIDS, "right": LIPIDS}, ["molecular_type"] * 2),
    ("hydrogen_bonds", "hydrogen_bond_count", HBOND, ["residue", "molecular_type"]),
    ("hydrogen_bonds", "hydrogen_bond_count", {
        **HBOND, "left": WATER, "hydrogens": f"{WATER} and name H1 H2", "axis_kinds": ["residue", "union"]},
     ["molecular_type", "union"]),
], ids=["right", "left", "identical", "hydrogen_bonds", "participation"])
def test_the_advised_axes_are_accepted_by_the_producer_and_reduce_the_groups(
        tmp_path, monkeypatch, family, estimator, options, kinds):
    monkeypatch.setattr(scale, "PAIR_GROUP_WARNING", 13)
    request, table, bound = _bound(options, estimator, family, named=True)
    assert scale.pair_groups(request, table, bound[request.key]) > 13
    advice = scale._advice(request, table, bound[request.key])
    assert f"axis_kinds [{', '.join(kinds)}]" in advice and "populations" not in advice
    advised, = measurement_requests({"analyses": {family: {estimator: {"run": {**options, "axis_kinds": kinds}}}}})
    universe = topology()
    plan = plan_replica((advised,), universe, tmp_path, replica=("s", "r"), trajectory_id="t" * 64,
                        species_anchors=anchors(universe))
    observer, = build_observers(plan)
    (_, reduction, _, _), = observer.reductions
    assert len(reduction.groups) <= 13


def test_advice_keeps_solvent_out_of_the_studys_populations_and_residue_only_runs_on_residues(monkeypatch):
    monkeypatch.setattr(scale, "PAIR_GROUP_WARNING", 5)
    request, table, bound = _bound(CONTACT)
    advice = scale._advice(request, table, bound[request.key])
    assert "separate configuration and output" in advice and "residence time needs residue axes" in advice
    for estimator, options in (("contact_occupancy", {**CONTACT, "right": PROTEIN, "exclude_neighbors": 1}),
                               ("shared_entity_bridge_occupancy", CONTACT)):
        request, table, bound = _bound(options, estimator, named=True)
        assert scale._advice(request, table, bound[request.key]) == "Narrow its selections."


@pytest.mark.parametrize("frames", [20, 100, 1000])
@pytest.mark.parametrize("family, estimator, options", [
    ("contacts", "contact_occupancy", CONTACT), ("hydrogen_bonds", "hydrogen_bond_count", HBOND),
    ("contacts", "atom_pair_contact_count", CONTACT)])
def test_the_announced_size_is_that_of_the_saved_generation(tmp_path, frames, family, estimator, options):
    request, table, bound = _bound(options, estimator, family)
    universe = topology()
    plan = plan_replica((request,), universe, tmp_path, replica=("s", "r"), trajectory_id="t" * 64)
    observer, = build_observers(plan)
    (_, reduction, grouped, _), = observer.reductions
    ordinals = np.arange(frames)
    grid = FrameGrid(("s", "r"), ordinals, ordinals, 10. * ordinals, np.ones(frames, bool), plan.source_id, "source",
                     "trajectory")
    empty = np.zeros(len(reduction.groups), np.int64)
    write_evidence(tmp_path / "e", reduction.batches(grouped, [(empty, empty)] * frames, grid), request,
                   encoding="npy")
    saved = sum(path.stat().st_size for path in (tmp_path / "e").iterdir())
    assert len(reduction.groups) * scale.pair_bytes(estimator, frames) == pytest.approx(saved, rel=.15)


def test_every_replica_is_sized_and_only_an_equal_size_is_silent(monkeypatch, caplog):
    monkeypatch.setattr(scale, "PAIR_GROUP_WARNING", 50)
    request, = measurement_requests({"analyses": {"contacts": {"contact_occupancy": {"run": CONTACT}}}})
    smaller = topology().select_atoms(f"not ({WATER} and resid 1:2)")
    import MDAnalysis as mda

    sized, warned = set(), []
    for replica, universe in (("r1", mda.Merge(smaller)), ("r2", topology()), ("r3", topology())):
        table, bound = bind_measurement_selections(universe, (request,))
        records = scale.warn_large_pair_evidence(
            logging.getLogger("mdscope.test"), (request,), table, bound, chunk_frames=100, stage="execute",
            system="s", replica=replica, sized=sized)
        warned += [(record["context"]["replica"], record["context"]["groups"]) for record in records]
    assert warned == [("r2", 56), ("r3", 56)]  # recorded for each replica
    assert [record.diagnostic["context"]["replica"] for record in caplog.records] == ["r2"]  # logged once


def test_plan_and_execute_warn_once_per_system_without_changing_results(tmp_path, monkeypatch, capsys):
    from tests.pipeline.test_study_workflows import digests, edit, write_study

    config = write_study(tmp_path)
    edit(config, lambda cfg: cfg["analyses"].update(contacts={"contact_occupancy": {"pairs": {
        "left": "name P and resid 1:3", "right": "name P and resid 1:3", "cutoff_A": 4.}}}))
    monkeypatch.setattr(scale, "PAIR_GROUP_WARNING", 0)
    systems = 2
    assert cli.main(["plan", str(config), "--bind", "--json"]) == 0
    captured = capsys.readouterr()
    assert captured.err.count("large_pair_evidence (stage=plan") == systems and "large_pair" not in captured.out
    assert cli.main(["execute", str(config)]) == 0
    assert capsys.readouterr().err.count("large_pair_evidence (stage=execute") == systems
    saved = [json.loads(path.read_text())["warnings"] for path in sorted(tmp_path.rglob("warnings.json"))]
    replicas = {(item["context"]["system"], item["context"]["replica"]) for items in saved for item in items}
    assert len(saved) == len(replicas) > systems
    assert all([item["code"] for item in items] == ["large_pair_evidence"] for items in saved)
    before = digests(tmp_path)
    # Nothing is pending, so nothing is announced.
    assert cli.main(["execute", str(config)]) == 0
    assert "large_pair_evidence" not in capsys.readouterr().err and digests(tmp_path) == before
