"""Baseline figure selection (#406 S6): every saved measurement gets a decision from its result shape."""

from dataclasses import replace
import copy

import pytest
import yaml

from mdscope.config import resolve_config
from mdscope.config.reporting import publication_config
from mdscope.contracts.measurements import MeasurementKey, estimator_definition
from mdscope.reporting.production import publish_project
from mdscope.statistics.manifest import write_statistics
from tests.reporting.test_saved_profiles import A, B, figure, manifest, record
from tests.study_fixture import CONFIG

GYRATION = MeasurementKey("radius_of_gyration", "chain", "gyration-id")
ORDER = MeasurementKey("lipid_order", "order", "order-id")
DENSITY = MeasurementKey("density_1d", "heads", "density-id")
VOLUME = MeasurementKey("density_3d", "grid", "volume-id")
HISTORY = MeasurementKey("single_origin_msd", "history", "history-id")
SYSTEMS = [{"system": A, "color": "#AA4B26"}, {"system": B, "color": "#006971"}]


def rows(systems=(A, B)):
    """Saved records of five result shapes: one value per group, discrete groups, an axis, a volume, a history."""
    out = [record(GYRATION, ("chain A",), (), 9. + len(system), system=system, units="Å") for system in systems]
    out += [record(ORDER, (lipid, leaflet), (), -.2, system=system, units="dimensionless")
            for lipid in ("DPPC", "POPC") for leaflet in ("lower", "upper") for system in systems]
    out += [record(DENSITY, ("heads",), (z,), abs(z), system=system, units="nm⁻³")
            for z in (-2., 0., 2.) for system in systems]
    out += [record(VOLUME, ("lipid",), (x, y, z), x + y + z, system=system, units="nm⁻³")
            for x in (1., 4.) for y in (3., 9.) for z in (2., 8.) for system in systems]
    out += [replace(record(HISTORY, ("upper",), (t,), t ** 2, system=system, units="Å²"), record_kind="replica",
                    replica=(system, "r1")) for t in (0., 1., 3.) for system in systems]
    return out


def publish(tmp_path, name, rows, **spec):
    stats = tmp_path / f"{name}-stats"
    write_statistics(stats, rows)
    output = tmp_path / name
    publish_project({"publication": {"systems": SYSTEMS, "formats": ["svg"], **spec}}, stats, output)
    assert (output / "records.jsonl").read_bytes() == (stats / "records.jsonl").read_bytes()
    return manifest(output)


def decisions(receipt):
    return {item["measurement"]["estimator_id"]: item for item in receipt["decisions"]}


def test_baseline_follows_the_saved_result_shape_and_explains_every_omission(tmp_path):
    receipt = publish(tmp_path, "baseline", rows())
    made = decisions(receipt)
    assert {name: (item["status"], item["composition"]) for name, item in made.items()} == {
        "radius_of_gyration": ("generated", "scalar_forest"),
        "lipid_order": ("generated", "category_estimates"),
        "density_1d": ("generated", "ordered_profile"),
        "density_3d": ("unsupported", None),
        "single_origin_msd": ("unsupported", None),
    }
    # A temporal history is supplementary; a 3D map needs slices. Each omission says what to do.
    assert "supplementary" in made["single_origin_msd"]["reason"] and "history: true" in made["single_origin_msd"]["reason"]
    assert "slice" in made["density_3d"]["reason"]
    drawn = {figure["plan"]["composition"] for figure in receipt["figures"] if figure["artifacts"]}
    assert drawn == {"scalar_forest", "category_estimates", "ordered_profile"}


def test_screened_pair_records_take_the_pair_atlas_baseline(tmp_path):
    """Contact and H-bond pair estimates carry screening, which the plain scalar forest cannot draw."""
    neighbors = MeasurementKey("hbonded_neighbors_per_entity", "lipids", "neighbors-id")
    saved = [record(neighbors, ("DPPC", "POPC"), (), 1.5 + index, system=system, units="Entities/entity",
                    screen=screen)
             for index, (system, screen) in enumerate(((A, "unavailable"), (B, "qualified")))]
    saved.append(record(neighbors, ("DPPC", "POPC"), (), 1., system=B, reference=A, units="Entities/entity",
                        screen="screened"))
    made = decisions(publish(tmp_path, "screened", saved))["hbonded_neighbors_per_entity"]
    assert (made["status"], made["composition"]) == ("generated", "pair_atlas") and made["artifacts"]


@pytest.mark.parametrize("estimator,composition", [
    ("coordination_occupancy", "category_estimates"),
    ("normalized_coordination_count", "category_estimates"),
    ("coordination_count", "pair_atlas"),
    ("connected_partner_fraction", "pair_atlas"),
    ("unique_hbonded_partner_count", "pair_atlas"),
])
def test_the_saved_screen_decides_the_baseline_of_coordination_estimates(tmp_path, estimator, composition):
    """Residue x molecular-type groups are screened although no evidence role says so; union groups are not."""
    grouped = MeasurementKey(estimator, "lipids_at_residues", "grouped-id")
    union = MeasurementKey(estimator, "lipids_at_protein", "union-id")
    units = estimator_definition(estimator).units
    saved = []
    for residue, screen in (("chain A:GLY 2", "qualified"), ("chain A:LYS 3", "screened")):
        saved += [record(grouped, (residue, "POPC"), (), value, system=system, reference=reference, units=units,
                         screen=screen)
                  for system, reference, value in ((A, None, .25), (B, None, .5), (B, A, .25))]
    saved += [record(union, ("union", "POPC"), (), .5, system=system, units=units) for system in (A, B)]
    made = {item["measurement"]["run_id"]: item for item in publish(tmp_path, "coordination", saved)["decisions"]}
    assert {run: (item["status"], item["composition"]) for run, item in made.items()} == {
        "lipids_at_residues": ("generated", composition), "lipids_at_protein": ("generated", "scalar_forest")}


@pytest.mark.parametrize("figures", [[], [{"measurement": vars(GYRATION)}]], ids=["baseline", "override"])
def test_a_row_too_long_for_the_screen_check_skips_only_its_measurement(tmp_path, figures):
    """The screen is read before planning; a row over its allowance never stops the other figures or the export."""
    span = MeasurementKey("endpoint_distance", "span", "span-id")
    saved = [record(key, ("chain A",), (), 9., system=system, units="Å") for key in (GYRATION, span) for system in (A, B)]
    saved[0] = replace(saved[0], coverage_receipts=("x" * (5 << 20),))
    stats = tmp_path / "stats"
    write_statistics(stats, saved)

    def published(name, **spec):
        output = tmp_path / name
        publish_project({"publication": {"systems": SYSTEMS, "formats": ["svg"], **spec}}, stats, output,
                        budget_bytes=36 << 20)
        assert (output / "records.jsonl").read_bytes() == (stats / "records.jsonl").read_bytes()
        return decisions(manifest(output))

    made = published("long", figures=figures)
    assert made["endpoint_distance"]["status"] == "generated"
    assert made["radius_of_gyration"]["status"] == "skipped"
    assert made["radius_of_gyration"]["reason"].startswith("Over the memory allowance: A saved statistical row")
    # A disabled measurement is never read for its screen.
    disabled = published("disabled", figures=[{"measurement": vars(GYRATION), "enabled": False}])
    assert disabled["radius_of_gyration"]["reason"] == "Disabled by publication.figures"


def test_overrides_request_supplementary_views_and_disable_baselines(tmp_path):
    slices = [{"axis": "z", "at": 2.}]
    receipt = publish(tmp_path, "overrides", rows(), figures=[
        figure(VOLUME, "profile", slices=slices), figure(HISTORY, "profile", history=True),
        {"measurement": figure(ORDER, "categorical")["measurement"], "enabled": False}])
    made = decisions(receipt)
    assert made["density_3d"]["status"] == made["single_origin_msd"]["status"] == "generated"
    assert made["density_3d"]["composition"] == "spatial_map"
    assert made["lipid_order"]["status"] == "skipped"
    # Overrides leave every other baseline figure in place.
    assert made["radius_of_gyration"]["composition"] == "scalar_forest"
    assert made["density_1d"]["composition"] == "ordered_profile"
    compositions = [figure["plan"]["composition"] for figure in receipt["figures"] if figure["artifacts"]]
    assert "category_estimates" not in compositions and "spatial_map" in compositions


def test_one_system_publishes_estimates_without_contrasts(tmp_path):
    single = tmp_path / "single-stats"
    write_statistics(single, rows((A,)))
    output = tmp_path / "single"
    publish_project({"publication": {"systems": SYSTEMS[:1], "formats": ["svg"]}}, single, output)
    receipt = manifest(output)
    assert {item["status"] for name, item in decisions(receipt).items()
            if name not in ("density_3d", "single_origin_msd")} == {"generated"}
    drawn = [figure for figure in receipt["figures"] if figure["artifacts"]]
    assert {figure["plan"]["composition"] for figure in drawn} == {"scalar_forest", "category_estimates",
                                                                   "ordered_profile"}
    assert all(key[0]["estimator_id"] and len(figure["plan"]["systems"]) == 1
               for figure in drawn if "systems" in figure["plan"] for key in figure["plan"]["record_keys"])


def test_baseline_false_draws_only_named_measurements(tmp_path):
    receipt = publish(tmp_path, "explicit", rows(), baseline=False, figures=[figure(DENSITY, "profile")])
    made = decisions(receipt)
    assert made["density_1d"]["status"] == "generated"
    assert {made[name]["status"] for name in made if name != "density_1d"} == {"skipped"}
    assert {figure["plan"]["composition"] for figure in receipt["figures"]} == {"ordered_profile"}



def test_a_selected_figure_that_draws_nothing_is_reported_unsupported_with_its_reason(tmp_path, capsys):
    from mdscope.reporting.selection import describe_dispositions

    # The volume has no plane at x = 2 Å: the requested slice is planned but ineligible.
    stats = tmp_path / "stats"
    write_statistics(stats, rows())
    returned = publish_project({"publication": {"systems": SYSTEMS, "formats": ["svg"], "figures": [
        figure(VOLUME, "profile", slices=[{"axis": "x", "at": 2.}])]}}, stats, tmp_path / "out")
    receipt = manifest(tmp_path / "out")
    assert list(returned) == receipt["decisions"]
    made = decisions(receipt)
    assert made["density_3d"]["status"] == "unsupported" and made["density_3d"]["reason"]
    assert "artifacts" not in made["density_3d"]
    assert made["density_3d"] in receipt["not_drawn"]
    # Every generated decision names the artifacts drawn for it, and they are in the receipt.
    generated = [item for item in receipt["decisions"] if item["status"] == "generated"]
    assert generated and all(item["artifacts"] and set(item["artifacts"]) <= set(receipt["artifacts"])
                             for item in generated)
    lines = describe_dispositions(receipt["decisions"])
    assert len(lines) == len(receipt["decisions"])
    assert any(line.startswith("unsupported") and "density_3d" in line for line in lines)

BASE = yaml.safe_load(CONFIG.format(style="{}", composition="category_estimates"))


def resolved(figures, **spec):
    cfg = copy.deepcopy(BASE)
    cfg["publication"] = {"formats": ["svg"], "figures": figures, **spec}
    return publication_config(cfg, resolve_config(cfg))["publication"]


def test_family_options_imply_their_family_and_lists_draw_distinct_figures():
    spec = resolved({"membrane.lipid_order.order": {"category_order": [["DPPC", "POPC"], ["upper", "lower"]]},
                     "structure.rmsf.backbone": [{"composition": "structural_profile"},
                                                 {"composition": "sequence_profile"}]})
    by_path = {}
    for item in spec["figures"]:
        by_path.setdefault(item["path"], []).append(item)
    assert by_path["membrane.lipid_order.order"][0]["family"] == "categorical"
    assert [item["composition"] for item in by_path["structure.rmsf.backbone"]] == [
        "structural_profile", "sequence_profile"]
    assert all(item["measurement"]["estimator_id"] == "rmsf" for item in by_path["structure.rmsf.backbone"])


@pytest.mark.parametrize("figures,message", [
    ({"structure.rmsf.backbone": [{"composition": "sequence_profile"}, {"composition": "sequence_profile"}]},
     "distinct|duplicate|unique"),
    ({"structure.rmsf.backbone": [{"enabled": False}, {"composition": "sequence_profile"}]}, "enabled"),
    ({"membrane.lipid_order.order": {"composition": "ordered_profile"}}, "cannot draw lipid_order"),
    ({"membrane.lipid_order.order": {"slices": [{"axis": "z", "at": 0}], "category_order": [["DPPC"]]}},
     "family"),
    ({"membrane.lipid_order.nope": {}}, "not a configured, enabled measurement"),
])
def test_override_refusals_name_the_path_and_the_fix(figures, message):
    import re

    with pytest.raises(ValueError) as error:
        resolved(figures)
    assert re.search(message, str(error.value)), error.value
    assert "publication.figures" in str(error.value)


def test_removed_publication_sections_name_their_replacement():
    for name in ("scalar_publication", "structural_publication", "saved_publication"):
        cfg = copy.deepcopy(BASE)
        cfg[name] = cfg.pop("publication")
        with pytest.raises(ValueError, match=rf"{name} was removed \(#406\): use one publication section"):
            resolve_config(cfg)


def with_contrasts(rows):
    """Each identity's system records followed by its direct B − A contrast, contiguous per identity."""
    by_identity = {}
    for row in rows:
        by_identity.setdefault((row.measurement, row.group, row.metric_coordinate), []).append(row)
    out = []
    for members in by_identity.values():
        out += members
        values = {row.system: row.value for row in members if row.record_kind == "system"}
        if set(values) == {A, B}:
            out.append(replace(members[0], record_kind="contrast", system=B, reference_system=A,
                               value=values[B] - values[A]))
    return out


def test_a_system_subset_of_a_complete_generation_draws_like_a_generation_of_that_subset(tmp_path):
    complete = tmp_path / "complete-stats"
    write_statistics(complete, with_contrasts(rows()))
    single = tmp_path / "single-stats"
    write_statistics(single, rows((A,)))
    spec = {"formats": ["svg"], "figures": [figure(VOLUME, "profile", slices=[{"axis": "z", "at": 2.}])]}

    def receipt(stats, name, systems):
        output = tmp_path / name
        publish_project({"publication": {"systems": systems, **spec}}, stats, output)
        assert (output / "records.jsonl").read_bytes() == (stats / "records.jsonl").read_bytes()
        return manifest(output)

    subset, alone = receipt(complete, "subset", SYSTEMS[:1]), receipt(single, "alone", SYSTEMS[:1])
    # Every composition draws the selected system alone: the same plans and decisions, and no contrast.
    assert subset["decisions"] == alone["decisions"]
    assert [figure["plan"] for figure in subset["figures"]] == [figure["plan"] for figure in alone["figures"]]
    assert [bool(figure["artifacts"]) for figure in subset["figures"]] == [
        bool(figure["artifacts"]) for figure in alone["figures"]]
    assert subset["contrasts"] == {} and alone["contrasts"] == {}
    # Both systems, in the published order, draw the contrast between them.
    both = receipt(complete, "both", SYSTEMS[::-1])
    assert [item["system"] for item in both["systems"]] == [B, A]
    assert {item["status"] for item in both["decisions"]} == {item["status"] for item in alone["decisions"]}
