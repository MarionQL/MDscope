"""Planning warns of pair runs by the groups their evidence will hold, before anything is measured."""
import logging

import pytest

from mdscope import cli
from mdscope.config.runs import measurement_requests, bind_measurement_selections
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
    assert record["context"] == {"stage": "plan", "system": "s", "groups": 56, "streams": 112}
    assert "contacts.contact_occupancy.run keeps evidence for 56 possible pairs (112 streams)" in caplog.text
    assert "axis_kinds [residue, molecular_type]" in caplog.text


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
    before = digests(tmp_path)
    # Nothing is pending, so nothing is announced.
    assert cli.main(["execute", str(config)]) == 0
    assert "large_pair_evidence" not in capsys.readouterr().err and digests(tmp_path) == before
