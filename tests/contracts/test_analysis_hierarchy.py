"""The ``analyses`` hierarchy: named selections, family defaults, regular bins and measurement paths.

Every behavior here is reached through the one normalization path
(``config.normalize.analysis_runs``) that request expansion, loading and the
CLI share, so each refusal is the refusal a user sees.
"""
from pathlib import Path

import pytest
import yaml

from mdscope.config import load_config, resolve_config
from mdscope.config.normalize import analysis_runs, parse_path
from mdscope.config.options import ANALYSES, families_of
from mdscope.config.runs import measurement_path, measurement_requests
from mdscope.contracts.measurements import estimator_definitions
from tests.study_fixture import CONFIG

ROOT = Path(__file__).resolve().parents[2]


def identities(cfg):
    """Measurement path → scientific identity of every enabled run."""
    return {measurement_path(request): request.key.scientific_id for request in measurement_requests(cfg)}


def gyration(selection, **document):
    return {**document, "analyses": {"structure": {"radius_of_gyration": {"chain": {"selection": selection}}}}}


# Named selections ---------------------------------------------------------------------------------------------------

def test_named_selections_expand_to_their_exact_expression_and_never_enter_identity():
    literal = identities(gyration("chainID A and name CA"))
    assert identities(gyration("@ca", selections={"ca": "chainID A and name CA"})) == literal
    # A chain of references and a renamed alias leave the identity unchanged.
    chained = {"protein_ca": "chainID A and name CA", "ca": "@protein_ca", "backbone": "@ca"}
    assert identities(gyration("@backbone", selections=chained)) == literal
    assert identities(gyration("@renamed", selections={"renamed": "chainID A and name CA"})) == literal
    # A different expression is a different measurement.
    assert identities(gyration("chainID A and name CB")) != literal


def test_named_selections_expand_inside_lists_of_selections_and_population_anchors():
    sites = {"analyses": {"geometry": {"endpoint_distance": {"span": {"sites": ["@first", "@last"]}}}},
             "selections": {"first": "resid 1 and name CA", "last": "@end", "end": "resid 9 and name CA"}}
    run, = analysis_runs(sites)
    assert run.options["sites"] == ["resid 1 and name CA", "resid 9 and name CA"]
    assert identities(sites) == identities(
        {"analyses": {"geometry": {"endpoint_distance": {"span": {"sites": ["resid 1 and name CA",
                                                                             "resid 9 and name CA"]}}}}})


@pytest.mark.parametrize("selections,selection,message", [
    ({"a": "@b", "b": "@a"}, "@a", r"cycle: @a → @b → @a"),
    ({"a": "@a"}, "@a", r"cycle: @a → @a"),
    ({"protein": "chainID A"}, "@protien", r'references "@protien", which selections does not define '
                                            r'\(did you mean "@protein"\?\)'),
    ({"a": "@missing"}, "chainID A", r'selections\.a references "@missing"'),
    ({"a b": "chainID A"}, "chainID A", r"selections name 'a b' must be quoted text"),
    ({"a": ""}, "chainID A", r"selections\.a"),
    ({}, "@a.b", r"name 'a\.b' must be quoted text"),
])
def test_unknown_cyclic_and_malformed_selection_references_are_refused(selections, selection, message):
    with pytest.raises(ValueError, match=message):
        measurement_requests(gyration(selection, selections=selections))


# Family defaults ----------------------------------------------------------------------------------------------------

def sasa(runs, defaults=None, **family):
    return {"analyses": {"structure": {**family, **({"defaults": defaults} if defaults else {}), "sasa": runs}}}


def test_family_defaults_apply_with_run_over_family_over_estimator_precedence():
    target = {"target_selection": "chainID A"}
    inherited = identities(sasa({"a": {}}, {**target, "n_points": 50}))
    assert inherited == identities(sasa({"a": {**target, "n_points": 50}}))
    # A run's own value wins over the family default.
    overridden = identities(sasa({"a": {"n_points": 80}, "b": {}}, {**target, "n_points": 50}))
    assert overridden["structure.sasa.a"] == identities(sasa({"a": {**target, "n_points": 80}}))["structure.sasa.a"]
    # The fingerprint excludes the run name, so b (inheriting 50) is the same measurement as inherited a.
    assert overridden["structure.sasa.b"] == inherited["structure.sasa.a"]
    # Without either, the estimator's declared default applies; stating it changes nothing.
    declared = ANALYSES["structure"].estimators["sasa"]["n_points"].default
    assert identities(sasa({"a": target})) == identities(sasa({"a": {**target, "n_points": declared}}))
    assert identities(sasa({"a": target})) != inherited


def test_a_default_reaches_every_estimator_declaring_its_key_and_only_those():
    cfg = {"selections": {"heads": "name P"},
           "analyses": {"membrane": {"defaults": {"anchors": "@heads"},
                                     "area_per_lipid": {"leaflets": {}}, "thickness": {"thick": {}},
                                     "lipid_order": {"order": {"carbons": "name C2", "leaflets": "dynamic"}}}}}
    runs = {run.path: run.options for run in analysis_runs(cfg)}
    assert runs["membrane.area_per_lipid.leaflets"]["anchors"] == runs["membrane.thickness.thick"]["anchors"] == "name P"
    assert "anchors" not in runs["membrane.lipid_order.order"]


@pytest.mark.parametrize("defaults,runs,message", [
    ({"n_points": 0}, {"a": {"target_selection": "chainID A"}},
     r"analyses\.structure\.defaults\.n_points \(taken by analyses\.structure\.sasa\.a\)"),
    ({"target_selection": "chainID A", "probe_radius": 1.}, {"a": {}},
     r"analyses\.structure\.defaults.*probe_radius"),
    ({"target_selection": "chainID A", "n_points": 50}, {"a": {"n_points": 60}},
     r"defaults sets n_points, which no configured run of analyses\.structure takes"),
    ({"target_selection": "chainID A", "weights": "mass"}, {"a": {}},
     r"defaults sets weights, which no configured run"),
])
def test_unknown_unused_and_incompatible_defaults_are_refused(defaults, runs, message):
    with pytest.raises(ValueError, match=message):
        measurement_requests(sasa(runs, defaults))


def test_disabled_runs_and_families_are_checked_but_not_requested():
    target = {"target_selection": "chainID A"}
    assert set(identities(sasa({"a": target, "b": {**target, "enabled": False}}))) == {"structure.sasa.a"}
    assert identities(sasa({"a": target}, enabled=False)) == {}
    with pytest.raises(ValueError, match="n_points"):
        measurement_requests(sasa({"a": {**target, "n_points": -1, "enabled": False}}))


@pytest.mark.parametrize("runs,message", [
    ({"enabled": {}}, r"'enabled' is a family key, not a run name"),
    ({"defaults": {}}, r"'defaults' is a family key, not a run name"),
    ({1: {}}, r"name 1 must be quoted text"),
    ({"a": True}, r"must be a mapping of options"),
    ({}, r"must map at least one run name"),
])
def test_run_names_are_delimiter_safe_text_and_runs_are_mappings(runs, message):
    with pytest.raises(ValueError, match=message):
        measurement_requests(sasa(runs))


# Regular bins -------------------------------------------------------------------------------------------------------

RDF = {"target": "name T", "partner": "name W*", "reference": "bulk", "partner_name": "water"}


def rdf(**options):
    return {"analyses": {"distributions": {"rdf": {"g": {**RDF, **options}}}}}


def density_2d(**options):
    return {"analyses": {"distributions": {"density_2d": {"map": {"population": "name W*", **options}}}}}


def test_regular_bins_are_the_same_measurement_as_their_explicit_edges():
    explicit = [round(index * .1, 1) for index in range(151)]
    assert identities(rdf(bins={"start": 0, "stop": 15, "width": .1})) == identities(rdf(edges_A=[explicit]))
    grid = {"x": {"start": -10, "stop": 10, "width": 2.5}, "y": {"start": 0, "stop": 3, "width": 1}}
    edges = [[-10 + 2.5 * index for index in range(9)], [0, 1, 2, 3]]
    assert identities(density_2d(bins=grid)) == identities(density_2d(edges_A=edges))
    # The density axis names the 1D grid.
    def one(**grid):
        return {"analyses": {"distributions": {"density_1d": {"z": {"population": "name W*", "axis": "z",
                                                                    **grid}}}}}

    assert identities(one(bins={"z": {"start": 0, "stop": 4, "width": 2}})) == identities(one(edges_A=[[0, 2, 4]]))
    with pytest.raises(ValueError, match="bins sets x, but the grid's axes are z"):
        measurement_requests(one(bins={"x": {"start": 0, "stop": 4, "width": 2}}))


@pytest.mark.parametrize("options,message", [
    ({"bins": {"start": 0, "stop": 1, "width": .3}}, r"not a whole number of 0\.3 Å widths"),
    ({"bins": {"start": 1, "stop": 0, "width": .1}}, r"start < stop"),
    ({"bins": {"start": 0, "stop": 1, "width": 0}}, r"bins\.width must be a finite number > 0"),
    # An omitted width is the declared 0.1 Å, never one fitted to the stop.
    ({"bins": {"start": 0, "stop": 1.05}}, r"not a whole number of 0\.1 Å widths"),
    ({"bins": {"start": 0, "stop": 1, "width": .5, "count": 2}}, r"count"),
    ({"bins": {"start": 0, "stop": 1, "width": .5}, "edges_A": [[0, 1]]}, r"bins .* or edges_A .*not both"),
    ({"bins": {"start": -1, "stop": 1, "width": .5}}, r"bins\.start must be a finite number ≥ 0"),
    # Sized before any edge is generated: a billion bins is refused at once.
    ({"bins": {"start": 0, "stop": 1e6, "width": 1e-3}}, r"exceeds the fixed 1 MiB limit of one evidence row"),
])
def test_invalid_and_oversized_regular_grids_are_refused(options, message):
    with pytest.raises(ValueError, match=message):
        measurement_requests(rdf(**options))


def test_density_bins_name_the_grid_axes():
    axis = {"start": 0, "stop": 2, "width": 1}
    # Axes are named, so their order in the mapping is irrelevant.
    assert identities(density_2d(bins={"y": axis, "x": axis})) == identities(density_2d(bins={"x": axis, "y": axis}))
    with pytest.raises(ValueError, match="bins sets z, but the grid's axes are x, y"):
        measurement_requests(density_2d(bins={"x": axis, "y": axis, "z": axis}))


# Parent references by measurement path ------------------------------------------------------------------------------

def structure(burial, **sasa_runs):
    target = {"target_selection": "chainID A"}
    return {"analyses": {"structure": {
        "sasa": {"isolated": target, "environment": {**target, "occluder_selection": "resname POPC"},
                 **sasa_runs},
        "rmsf": {"backbone": {"selection": "name CA", "fit": "frame"}},
        "sasa_burial": {"buried": burial}}}, "fits": {"frame": {"selection": "name CA"}}}


PAIR = {"isolated": "structure.sasa.isolated", "environment": "structure.sasa.environment"}


def test_burial_names_its_parents_by_path_and_needs_no_matching_run_name():
    paths = identities(structure(PAIR))
    assert {"structure.sasa.isolated", "structure.sasa.environment", "structure.sasa_burial.buried"} <= set(paths)


@pytest.mark.parametrize("burial,extra,message", [
    ({**PAIR, "isolated": "structure.sasa.isolatd"}, {}, r'structure\.sasa\.isolatd is not configured.*'
                                                         r'did you mean.*structure\.sasa\.isolated'),
    ({**PAIR, "isolated": "structure.rmsf.backbone"}, {}, r"cannot use rmsf"),
    ({**PAIR, "isolated": "structure.sasa"}, {}, r"measurement path family\.estimator\.run"),
    ({**PAIR, "isolated": "structure.sasa.off"}, {"off": {"target_selection": "chainID A", "enabled": False}},
     r"structure\.sasa\.off is disabled"),
])
def test_burial_parent_references_are_refused_with_their_reason(burial, extra, message):
    with pytest.raises(ValueError, match=message):
        measurement_requests(structure(burial, **extra))


def test_area_per_lipid_is_an_explicit_estimator_with_required_anchors():
    with pytest.raises(ValueError, match="anchors"):
        measurement_requests({"analyses": {"membrane": {"area_per_lipid": {"leaflets": {}}}}})
    explicit = identities({"analyses": {"membrane": {"area_per_lipid": {"leaflets": {"anchors": "name P"}}}}})
    assert set(explicit) == {"membrane.area_per_lipid.leaflets"}


PAIRS = "contacts.contact_occupancy.pairs"
CONTACTS = {"contact_occupancy": {"pairs": {"left": "name CA", "right": "name CA", "cutoff_A": 4.}}}


def derived(**runs):
    return {"analyses": {"contacts": CONTACTS, "derived": runs}}


@pytest.mark.parametrize("runs,message", [
    ({"restricted_mean_episode_duration": {"a": {"events": PAIRS, "horizon_ps": 3}},
      "event_survival_function": {"b": {"events": "derived.restricted_mean_episode_duration.a", "horizon_ps": 3,
                                        "duration_step_ps": 1}}},
     r"derived"),
    ({"restricted_mean_episode_duration": {"a": {"events": "contacts.contact_occupancy.pair", "horizon_ps": 3}}},
     r"is not configured.*did you mean.*contacts\.contact_occupancy\.pairs"),
    ({"restricted_mean_episode_duration": {"a": {"events": "contacts.contact_occupancy", "horizon_ps": 3}}},
     r"measurement path family\.estimator\.run"),
])
def test_derived_parents_are_configured_source_paths(runs, message):
    with pytest.raises(ValueError, match=message):
        measurement_requests(derived(**runs))


def test_a_disabled_derived_parent_is_named_as_disabled():
    cfg = derived(restricted_mean_episode_duration={"a": {"events": PAIRS, "horizon_ps": 3}})
    cfg["analyses"]["contacts"] = {"enabled": False, **CONTACTS}
    with pytest.raises(ValueError, match=r"contacts\.contact_occupancy\.pairs is disabled"):
        measurement_requests(cfg)


# Shared estimators and paths ----------------------------------------------------------------------------------------

COMMON = {"left": "chainID A", "right": "resname SOL", "cutoff_A": 3.5, "axis_kinds": ["residue", "molecular_type"]}
HBOND = {**COMMON, "hydrogens": "name H HW", "acceptors": "name O OW"}


def test_shared_estimators_take_their_path_from_the_family_chemistry():
    cfg = {"analyses": {"hydrogen_bonds": {"shared_entity_bridge_occupancy": {"water": HBOND},
                                           "connected_partner_fraction": {"partners": HBOND}},
                        "contacts": {"shared_entity_bridge_occupancy": {"geometric": COMMON}}}}
    paths = identities(cfg)
    assert set(paths) == {"hydrogen_bonds.shared_entity_bridge_occupancy.water",
                          "hydrogen_bonds.connected_partner_fraction.partners",
                          "contacts.shared_entity_bridge_occupancy.geometric"}
    # One estimator/run pair is one canonical measurement, configured once across families.
    clash = {"analyses": {"hydrogen_bonds": {"shared_entity_bridge_occupancy": {"bridge": HBOND}},
                          "contacts": {"shared_entity_bridge_occupancy": {"bridge": COMMON}}}}
    with pytest.raises(ValueError, match=r"share the canonical measurement shared_entity_bridge_occupancy/bridge"):
        measurement_requests(clash)


def test_every_catalog_estimator_is_configured_in_the_hierarchy_of_the_reference_example():
    loaded = load_config(ROOT / "examples" / "estimator_reference.yaml", check_paths=False)
    runs = analysis_runs(loaded)
    slots = {(run.family, run.estimator) for run in runs}
    assert slots == {(name, estimator) for name, entry in ANALYSES.items() for estimator in entry.estimators}
    assert {estimator for _, estimator in slots} == {definition.id for definition in estimator_definitions()}
    assert len({definition.id for definition in estimator_definitions()}) == 49
    requests = resolve_config(loaded)
    assert {request.key.estimator_id for request in requests} == {d.id for d in estimator_definitions()}
    configured = {run.path for run in runs if run.enabled}
    for request in requests:
        path = measurement_path(request)
        family, estimator, run = parse_path(path, "path")
        assert path in configured and family in families_of(estimator)
        assert (estimator, run) == (request.key.estimator_id, request.key.run_id)


# Identity continuity ------------------------------------------------------------------------------------------------

# Scientific identities of the study fixture's requests at the audited base of #406 (bd88849), where the
# same measurements were written as flat runs with estimator discriminators, membrane.headgroup_selection
# and burial coupled to its environment run by name. The hierarchy changes how they are written, never
# what they measure, so each identity is unchanged. The one deliberate exception is RMSF: its alignment
# was a single study-wide fit outside the request, and is now a named fit the run chooses, so the fit's
# selection is part of what the run measures and enters its identity (the fit's name does not).
# The face-spacing policy (contracts.measurements.FACE_SPACING) is a deliberate numerical change: runs whose
# observations use a periodic face's spacing carry it, so their identities differ from the base only by it.
# SASA is a second deliberate change: its periodic switch is gone and every frame is measured with minimum-image
# neighborhoods in its recorded cell (contracts.sasa.SASA_GEOMETRY), so SASA and its burial have new identities.
BASE_IDENTITIES = {
    "membrane.area_per_lipid.default": "7284bc1b11cc081fed47738685b9e5be7eff31e7443cacbc12bf2fbbb24fcdbd",
    "membrane.thickness.thick": "3ac6c95a6b12ccdf3ee9890190addbfa6f77ec689066e92ce2ff201edac20755",
    "membrane.lipid_order.order": "c40fc17300c975f4c86b8589879d3f23f61fbc1c985f6560ffcad8b836a28442",
    "geometry.endpoint_distance.span": "69ee3947f68c1d1edebc9edef4b436f1424d5ea81a23306ce8bb27b8649e8be6",
    "structure.rmsf.backbone": "894a131fd8176574937b3166561f4ea622535d105c4927071e8eff0e91330358",
    "structure.sasa.isolated": "e9c171e6ec067f9306d29bf5340b2ba8f7e7bbe14b8142568ec3039c532493bc",
    "structure.sasa.environment": "bf00aef10af8d0aacf9f1e0183d18071253a3f14f71c914efb6d2c186d2d91b2",
    "structure.sasa_burial.environment": "806a672857b1d28ca6019970f44bb2045b982346e91c624732e281c5c0b3c993",
    "distributions.density_1d.heads": "1ef30866522f0dc37612dec4820c49be88a227fc47f376bffef2daf8ad700098",
}


FACE_SPACING_IDENTITIES = {
    "membrane.thickness.thick": "ac2cf352c890ccf36b023bfd088d47be546124092f1d03b1790aec67b7affa32",
    "distributions.density_1d.heads": "1e66c8b92a41abe334e080428c6bcbb6503e83457f50e514c712df300d655ee2",
}


def without_face_spacing(request):
    """The identity a request had before the face-spacing policy: the same request without that criterion."""
    from dataclasses import replace

    return replace(request, criterion_values=tuple(
        item for item in request.criterion_values if item[0] != "face_spacing")).scientific_fingerprint()


def test_equivalent_configurations_keep_their_base_scientific_identities():
    from mdscope.contracts.measurements import FACE_SPACING

    document = yaml.safe_load(CONFIG.format(style="{}", composition="category_estimates"))
    requests = {measurement_path(request): request for request in resolve_config(document)}
    assert {path: request.key.scientific_id for path, request in requests.items()} == {
        **BASE_IDENTITIES, **FACE_SPACING_IDENTITIES}
    # Only the runs that use the face spacing carry the policy, and it is their identities' only change.
    assert {path for path, request in requests.items()
            if dict(request.criterion_values).get("face_spacing") == f'"{FACE_SPACING}"'} == set(FACE_SPACING_IDENTITIES)
    assert {path: without_face_spacing(request) for path, request in requests.items()} == BASE_IDENTITIES


def test_family_membership_is_derived_from_the_measurement_catalog():
    from mdscope.config import runs
    from mdscope.contracts import outputs
    from mdscope.contracts.measurements import family_estimators

    catalog = {}
    for definition in estimator_definitions():
        catalog.setdefault(definition.family, []).append(definition.id)
    assert {family: list(family_estimators(family)) for family in catalog} == catalog
    with pytest.raises(ValueError, match="Unknown estimator family"):
        family_estimators("contact")
    assert runs.CONTACT_ESTIMATORS == set(catalog["contacts"])
    assert runs.HBOND_ESTIMATORS == set(catalog["hydrogen_bonds"])
    # The pair reduction is exactly the estimators whose evidence carries pair eligibility.
    assert runs.PAIR_ESTIMATORS == {"contact_count", "atom_pair_contact_count", "contact_neighbors_per_entity",
                                    "contact_pair_enrichment", "contact_occupancy"}
    assert runs.HBOND_PAIR_ESTIMATORS == {"hydrogen_bond_occupancy", "hydrogen_bond_count",
                                          "hbonds_per_reference_entity", "hbonded_neighbors_per_entity"}
    assert runs.COORDINATION_ESTIMATORS == set(catalog["contacts"]) - runs.PAIR_ESTIMATORS - {
        "shared_entity_bridge_occupancy"}
    assert outputs._MEMBRANE_POPULATIONS == set(catalog["membrane"])
    assert {name: set(entry.estimators) for name, entry in ANALYSES.items() if name != "hydrogen_bonds"} == {
        name: set(members) for name, members in catalog.items() if name != "hydrogen_bonds"}


def test_the_face_spacing_policy_marks_exactly_the_runs_that_use_the_spacing():
    """Observations computed from a periodic face's spacing carry the policy; those using only its normal, cell
    or leaflet membership (order, local normal, APL, fixed cohorts) and Cartesian or RDF geometry do not."""
    from mdscope.contracts.measurements import FACE_SPACING

    grid = {"extent": 10, "width": 2}
    document = {"analyses": {
        "membrane": {
            "area_per_lipid": {"apl": {"anchors": "name P"}},
            "thickness": {"thick": {"anchors": "name P"}},
            "lipid_order": {"order": {"carbons": "name C1", "leaflets": "dynamic"}},
            "bilayer_normal": {"normal": {"anchors": "name P"}},
            "signed_surface_distance": {"distance": {"anchors": "name P", "target": "name CA",
                                                     "surface": "midplane", "sign": "axis"}}},
        "distributions": {
            "density_1d": {"box": {"population": "name P", "bins": {"extent": 10}},
                           "centered": {"population": "name P", "reference": "selection", "center": "name CA",
                                        "bins": {"extent": 10}},
                           "membrane": {"population": "name P", "reference": "membrane", "membrane": "name P",
                                        "bins": {"extent": 10}}},
            "density_2d": {"box": {"population": "name P", "bins": grid},
                           "leaflets": {"population": "name P", "grouping": "molecular_type", "leaflets": True,
                                        "bins": grid},
                           "membrane": {"population": "name P", "reference": "membrane", "membrane": "name P",
                                        "bins": grid}},
            "density_3d": {"box": {"population": "name OW", "bins": grid},
                           "membrane": {"population": "name OW", "reference": "membrane", "membrane": "name P",
                                        "bins": grid}},
            "rdf": {"bulk": {"target": "name P", "partner": "name OW", "reference": "bulk", "bins": {"stop": 10}},
                    "aqueous": {"target": "name P", "partner": "name OW", "reference": "aqueous",
                                "membrane": "name P", "half_width_A": 15, "bins": {"stop": 10}}}}}}
    marked = {measurement_path(request) for request in measurement_requests(document)
              if dict(request.criterion_values).get("face_spacing") == f'"{FACE_SPACING}"'}
    assert marked == {"membrane.thickness.thick", "membrane.signed_surface_distance.distance",
                      "distributions.density_1d.box", "distributions.density_1d.centered",
                      "distributions.density_1d.membrane", "distributions.density_2d.membrane",
                      "distributions.density_3d.membrane"}
