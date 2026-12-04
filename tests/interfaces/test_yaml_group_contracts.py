"""Verbatim selection text, group order and backend plan agreement."""
from copy import deepcopy
import yaml
from tests.config_support import rmsd_document, document_plan, load_document


def test_groups_preserve_expressions_order_roundtrip_and_supported_keys(tmp_path):
    doc = rmsd_document()
    groups = {"patch": {"label": "Patch", "selection": "  resid 10:60 and backbone  ",
                         "alignment_selection": "segid PROA and name CA"},
              "lipids": {"selection": "resname POPC and name P"}}
    doc["selections"]["groups"] = deepcopy(groups)
    doc["analyses"]["rmsd"]["groups"] = ["patch", "lipids"]
    doc["analyses"]["alignment"]["enabled"] = True
    text, plan = document_plan(doc, tmp_path)
    imported = load_document(text)
    assert imported["selections"]["groups"] == groups
    assert list(imported["selections"]["groups"]) == list(groups)
    assert plan["observable_contracts"][1]["alignment_selection"] == groups["patch"]["alignment_selection"]
    assert plan["observable_contracts"][1]["group_selection"] == groups["patch"]["selection"]
    assert not yaml.safe_load(text)["plots"]["include"]


def test_bonded_identity_and_covalent_sugar_reference():
    import MDAnalysis as mda
    import numpy as np
    import pytest

    from mdscope.core.chemical_sites import anionic_oxygen_sites
    from mdscope.core.glycans import glycan_sugars
    from mdscope.core.molecules import build_identity_table

    # Two proteins share display residue 7. The A protein has a linear
    # glycan with reversed numbering. One lipid spans two residues.
    universe = mda.Universe.empty(12, n_residues=6,
        atom_resindex=[0, 1, 2, 2, 2, 3, 3, 4, 4, 5, 5, 2])
    universe.add_TopologyAttr("resids", [7, 7, 31, 12, 41, 42])
    universe.add_TopologyAttr("resnames", ["SER", "SER", "GLC", "IDS", "HEAD", "TAIL"])
    universe.add_TopologyAttr("names", ["OG", "OG", "C1", "O1", "O2", "C1", "O6", "P", "O", "C1", "C2", "C2"])
    universe.add_TopologyAttr("chainIDs", ["A", "B"] + ["G"] * 5 + ["L"] * 4 + ["G"])
    universe.add_TopologyAttr("masses", [16, 16, 12, 16, 16, 12, 16, 31, 16, 12, 12, 12])
    universe.add_TopologyAttr("charges", [0, 0, .5, -.7, -.7, 0, -.2, 0, 0, 0, 0, 0])
    universe.add_TopologyAttr("bonds", [(0, 11), (11, 2), (2, 3), (2, 4), (11, 5), (5, 6),
                                        (7, 8), (8, 9), (9, 10)])
    sugar, oxygens, owners, attachments = glycan_sugars(universe, {
        "glycan_selection": "chainID G", "attachment_selection": "chainID A and name OG",
    })
    assert sugar.topology_residue_index.tolist() == [2, 3]
    assert sugar.sugar_position.tolist() == [1, 2]
    assert oxygens.indices.tolist() == [3, 4, 6]
    assert owners.tolist() == [0, 0, 1]
    assert next(iter(attachments.values())).indices.tolist() == [0]
    anionic = anionic_oxygen_sites(universe, {"glycan": oxygens})
    assert anionic.atom_index.tolist() == [3, 4]
    assert anionic.kind.unique().tolist() == ["carboxylate"]
    anchors = {"lipid": np.array([7]), "optional": np.array([], dtype=np.int64)}
    roles = {"glycan_oxygen": oxygens.indices, "lipid_contact": np.array([8, 9]),
             "lipid_sasa": np.array([8]), "optional_species": anchors["optional"]}
    identity = build_identity_table(universe, roles, species_anchors=anchors)
    assert identity.residue_index[:2].tolist() == [0, 1]
    assert identity.chain_id[:2].tolist() == ["A", "B"]
    assert identity.molecule_id[7:11].tolist() == [7, 7, 7, 7]
    assert identity.molecule_type[7:11].tolist() == ["lipid"] * 4
    assert identity.site_roles[8] == ("lipid_contact", "lipid_sasa")
    assert identity.absent_species == ("optional",)
    assert tuple(i for i, roles in enumerate(identity.site_roles) if "glycan_oxygen" in roles) == (3, 4, 6)
    assert not identity.molecule_id.flags.writeable
    with pytest.raises(ValueError, match="one species"):
        build_identity_table(universe, roles, species_anchors={**anchors, "other": np.array([9])})
    with pytest.raises(ValueError, match="outside"):
        glycan_sugars(universe, {"glycan_selection": "resname GLC", "attachment_selection": "index 0"})


def test_exact_selection_membership_and_optional_absence():
    from dataclasses import replace

    import MDAnalysis as mda
    import numpy as np
    import pytest

    from mdscope.config.runs import SelectionInput, bind_measurement_selections, measurement_requests

    universe = mda.Universe.empty(4, n_residues=2, atom_resindex=[0, 0, 1, 1])
    universe.add_TopologyAttr("names", ["P", "O1", "P", "O2"])
    universe.add_TopologyAttr("bonds", [(0, 1), (2, 3)])
    request, = measurement_requests({"analyses": {"membrane": {
        "enabled": True, "axis": "z", "headgroup_selection": "name P",
    }}})
    absent = SelectionInput("optional_species", "name NO_MATCH", "source", required=False)
    request = replace(request, selections=(*request.selections, absent))
    request = replace(request, key=replace(request.key, scientific_id=request.scientific_fingerprint()))
    table, selections = bind_measurement_selections(
        universe, (request,), species_anchors={"selected": np.array([0, 2])},
    )
    headgroups, optional = selections[request.key].selections
    assert headgroups.atom_indices.tolist() == [0, 2]
    assert headgroups.topology_id == table.topology_id
    assert not optional.atom_indices.size
    assert table.molecule_id.tolist() == [0, 0, 2, 2]
    required = replace(request, selections=(replace(absent, id="headgroups", required=True),))
    required = replace(required, key=replace(required.key, scientific_id=required.scientific_fingerprint()))
    with pytest.raises(ValueError, match="matched zero atoms"):
        bind_measurement_selections(universe, (required,), species_anchors={})

    bound = selections[request.key]
    exact = {"selected": np.array([0, 2])}
    again, same = bind_measurement_selections(universe, (request,), species_anchors=exact)
    assert table.bonded_population_bound
    assert again.grouping_id == table.grouping_id
    assert same[request.key].fingerprint == bound.fingerprint
    for anchors in (
        {"different_species": exact["selected"]},
        {"selected": np.array([0])},
        {**exact, "absent": np.empty(0, dtype=np.int64)},
        {},
        None,
    ):
        changed, receipts = bind_measurement_selections(universe, (request,), species_anchors=anchors)
        assert changed.topology_id == table.topology_id
        assert changed.grouping_id != table.grouping_id
        assert receipts[request.key].fingerprint != bound.fingerprint
        assert receipts[request.key].selections[0].fingerprint == headgroups.fingerprint
        assert changed.bonded_population_bound == (anchors is not None)

