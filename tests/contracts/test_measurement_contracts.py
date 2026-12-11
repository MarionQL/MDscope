"""Canonical estimator definitions, measurement requests and topology binding (#349)."""
import pytest


def test_frame_evidence_roles_keep_their_own_units_types_and_domains():
    from dataclasses import replace

    import numpy as np

    from mdscope.contracts.measurements import MeasurementKey, estimator_definition, estimator_definitions
    from mdscope.contracts.outputs import (
        EvidenceBatch, EvidenceBinding, FrameGrid, validate_evidence_batch,
    )

    # Every required role either has one declared frame contract or is rejected explicitly.
    declared = {}
    for definition in estimator_definitions():
        for role in definition.required_evidence_roles:
            try:
                declared[role] = definition.evidence_role(role)
            except ValueError as exc:
                assert "no declared frame contract" in str(exc)
    assert {"pair_presence", "pair_eligibility", "projected_area", "eligible_lipid_count"} <= set(declared)
    # A frame indicator or count is not the estimator's published fraction or ratio.
    assert estimator_definition("contact_occupancy").units == "Fraction"
    assert declared["pair_presence"].unit == "indicator" and declared["pair_presence"].kinds == "biu"
    assert estimator_definition("area_per_lipid").units == "Å²"
    assert declared["eligible_lipid_count"].unit == "lipids" and declared["eligible_lipid_count"].kinds == "iu"
    with pytest.raises(ValueError, match="not required by area_per_lipid"):
        estimator_definition("area_per_lipid").evidence_role("pair_presence")

    def batch(estimator, role, unit, values, axes=("leaflet",)):
        key = MeasurementKey(estimator, "fixture", "f" * 64)
        grid = FrameGrid(("s", "r"), np.arange(2), np.arange(2), np.array([0., 1.]),
                         np.ones(2, dtype=bool), "d" * 64, "source", "periodic")
        state = np.zeros((2, 1), dtype=np.uint8)
        binding = EvidenceBinding(key, "a" * 64, "b" * 64, "c" * 64, True, axes)
        return EvidenceBatch(binding, grid, role, unit, (("upper",) * len(axes),), values, state, state == 0)

    apl = estimator_definition("area_per_lipid")
    area = batch("area_per_lipid", "projected_area", "Å²", np.array([[60.], [61.]]))
    count = batch("area_per_lipid", "eligible_lipid_count", "lipids", np.array([[1], [1]]))
    validate_evidence_batch(area, apl)
    validate_evidence_batch(count, apl)
    occupancy = estimator_definition("contact_occupancy")
    presence = batch("contact_occupancy", "pair_presence", "indicator",
                     np.array([[0], [1]], dtype=np.uint8), ("reference", "partner"))
    presence = replace(presence, groups=(("chain-A:7", "lipid"),))
    validate_evidence_batch(presence, occupancy)
    for bad, definition, reason in (
        (replace(count, unit="Å²"), apl, "'eligible_lipid_count' requires"),
        (replace(count, values=np.array([[1.], [1.]])), apl, "'eligible_lipid_count' requires"),
        (replace(count, values=np.array([[1], [0]])), apl, "positive observed"),
        (replace(area, unit="nm²"), apl, "'projected_area' requires"),
        (replace(presence, unit="Fraction"), occupancy, "'pair_presence' requires"),
        (replace(presence, values=np.array([[0.], [1.]])), occupancy, "'pair_presence' requires"),
        (replace(presence, values=np.array([[0], [2]], dtype=np.uint8)), occupancy, "binary observed"),
    ):
        with pytest.raises(ValueError, match=reason):
            validate_evidence_batch(bad, definition)
    endpoint = batch("endpoint_distance", "vector_reduce", "Å", np.array([[1.], [2.]]), ("endpoint_pair",))
    validate_evidence_batch(endpoint, estimator_definition("endpoint_distance"))
    with pytest.raises(ValueError, match="'vector_reduce' requires"):
        validate_evidence_batch(replace(endpoint, unit="°"), estimator_definition("endpoint_distance"))


def test_canonical_estimator_definitions_and_requests():
    from dataclasses import replace

    import pytest

    from mdscope.config.runs import measurement_requests
    from mdscope.config.validation import validate_measurement_requests
    from mdscope.contracts.measurements import estimator_definition, estimator_definitions

    cfg = {"plots": {"enabled": True}, "analyses": {
        "membrane": {"enabled": True, "defaults": {"axis": "z"}, "area_per_lipid": {"default": {"anchors": "name P"}}},
        "structure": {"sasa": {"environment": {"enabled": True, "target_selection": "protein"},
                               "disabled": {"enabled": False, "target_selection": "not a runnable selection"}}}}}
    requests = measurement_requests(cfg)
    apl = next(request for request in requests if request.key.estimator_id == "area_per_lipid")
    assert apl.key.run_id == "default"
    assert apl.grouping == ("leaflet",)
    assert apl.selections[0].expression == "name P"
    assert [r.key.run_id for r in requests if r.key.estimator_id == "sasa"] == ["environment"]
    assert len(estimator_definitions()) == 49
    assert estimator_definition("area_per_lipid").units == "Å²"
    with pytest.raises(ValueError, match="Unknown estimator"):
        estimator_definition("APL")
    with pytest.raises(ValueError, match="Duplicate"):
        validate_measurement_requests((apl, apl))
    with pytest.raises(ValueError, match="coordinate role"):
        validate_measurement_requests((replace(apl, coordinate_role="fitted"),))
    with pytest.raises(ValueError, match="selection"):
        validate_measurement_requests((replace(apl, selections=()),))
    cfg["plots"]["enabled"] = not cfg["plots"]["enabled"]
    assert requests == measurement_requests(cfg)
    cfg["analyses"]["structure"]["sasa"]["environment"]["label"] = "renamed for display"
    with pytest.raises(ValueError, match="does not use 'label'"):
        measurement_requests(cfg)
    del cfg["analyses"]["structure"]["sasa"]["environment"]["label"]
    cfg["analyses"]["membrane"]["defaults"]["axis"] = "Z"
    with pytest.raises(ValueError, match=r"analyses.membrane.defaults.axis \(taken by "
                                         r"analyses.membrane.area_per_lipid.default\) must be one of x, y, z; got 'Z'"):
        measurement_requests(cfg)
    cfg["analyses"]["membrane"]["defaults"]["axis"] = "x"
    changed = next(r for r in measurement_requests(cfg) if r.key.estimator_id == "area_per_lipid")
    assert changed.key.scientific_id != apl.key.scientific_id


def test_run_names_are_delimiter_safe_text_and_unique_across_families():
    import pytest

    from mdscope.config.runs import measurement_requests

    for name in (1, "a.b", "a/b", "", "enabled"):
        with pytest.raises(ValueError, match="run name|family key"):
            measurement_requests({"analyses": {"structure": {"sasa": {name: {"target_selection": "protein"}}}}})
    shared = {"left": "chainID A", "right": "resname SOL", "cutoff_A": 3.5}
    with pytest.raises(ValueError, match="share the canonical measurement connected_partner_fraction/water"):
        measurement_requests({"analyses": {
            "contacts": {"connected_partner_fraction": {"water": shared}},
            "hydrogen_bonds": {"connected_partner_fraction": {"water": {
                **shared, "hydrogens": "name HW", "acceptors": "name OW"}}}}})


def test_canonical_request_fingerprints_include_exact_dependencies():
    from dataclasses import replace

    import pytest

    from mdscope.config.runs import measurement_requests
    from mdscope.config.validation import validate_measurement_requests

    isolated = {"target_selection": "name CA", "probe_radius_A": 1.4}
    environment = {"target_selection": "name CA", "occluder_selection": "protein"}
    cfg = {"analyses": {"structure": {
        "sasa": {"isolated": isolated, "environment": environment},
        "sasa_burial": {"buried": {"isolated": "structure.sasa.isolated", "environment": "structure.sasa.environment"}}}}}
    first, second, burial = original = measurement_requests(cfg)
    assert burial.dependencies == (first.key, second.key)
    assert original == measurement_requests(cfg)

    stale = replace(first, selections=(replace(first.selections[0], expression="name N"), first.selections[1]))
    with pytest.raises(ValueError, match="scientific fingerprint"):
        validate_measurement_requests((stale, second, burial))
    with pytest.raises(ValueError, match="invalid measurement dependency"):
        validate_measurement_requests((first, second, replace(
            burial, dependencies=(replace(first.key, scientific_id="0" * 64), second.key),
        )))
    with pytest.raises(ValueError, match="scientific fingerprint"):
        validate_measurement_requests((replace(first, key=replace(first.key, scientific_id="0" * 64)),))

    # Only the declared algorithm names are accepted; an alias is refused by the authority.
    environment.update(algorithm="SR")
    with pytest.raises(ValueError, match="algorithm must be one of shrake_rupley, lee_richards; got 'SR'"):
        measurement_requests(cfg)
    environment.update(algorithm="shrake_rupley")
    cfg["plots"] = {"enabled": True}
    assert original == measurement_requests(cfg)
    isolated["probe_radius_A"] = 1.5
    updated = measurement_requests(cfg)
    assert updated[0].key != first.key
    assert updated[1].key == second.key
    assert updated[2].key != burial.key
    assert updated[2].dependencies == (updated[0].key, second.key)


def test_yaml_loader_rejects_literal_duplicate_runs_and_preserves_merges(tmp_path):
    from mdscope.config import load_config
    from mdscope.config.runs import measurement_requests

    head = """
systems:
  sample:
    topology: topology.pdb
    replicas: {r1: {trajectory: replica.dcd}}
"""
    path = tmp_path / "named.yaml"
    path.write_text(head + """
analyses:
  structure:
    sasa:
      surface: {target_selection: protein}
      surface: {enabled: false}
""")
    with pytest.raises(ValueError, match="duplicate key 'surface'"):
        load_config(path, check_paths=False)
    path.write_text(head + """
analyses:
  structure:
    sasa:
      surface: &surface {target_selection: protein, probe_radius_A: 1.5}
      alternate: {<<: *surface, probe_radius_A: 1.7}
      disabled: {<<: *surface, enabled: false}
""")
    requests = measurement_requests(load_config(path, check_paths=False))
    assert [item.key.run_id for item in requests] == ["surface", "alternate"]
    assert requests[0].key.scientific_id != requests[1].key.scientific_id
    assert not (tmp_path / "mdscope_results").exists()


def test_bonded_identity_and_covalent_sugar_reference():
    import MDAnalysis as mda
    import numpy as np
    import pytest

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
    request, = measurement_requests({"analyses": {"membrane": {"area_per_lipid": {"default": {"anchors": "name P", "axis": "z"}}}}})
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
