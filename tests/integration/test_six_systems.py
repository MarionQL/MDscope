"""Six systems × three replicas (#406 acceptance 3): string identities group system means and direct contrasts.

One generation may also hold several named contrasts: each reads only its
two systems, so adding contrasts never changes another record.

Each system is the synthetic lattice bilayer of ``tests/study_fixture.py``
with its own half-thickness, so the physical oracle is known: the mean
leaflet separation of system ``k`` is ``2·(HALF + k·STEP)`` up to the
replicas' small height noise. Every system uses the same replica names.
"""
import json

import MDAnalysis as mda
import numpy as np
import pytest
import yaml

from mdscope import cli
from mdscope.core.provenance import file_digest
from tests.analyses.test_membrane_geometry import BOX, CENTER, HALF, NX, SPACING, TARGETS, UNIVERSE, coordinates

SYSTEMS = ("s0", "s1", "s2", "s3", "s4", "s5")
REPLICAS = ("r1", "r2", "r3")
STEP, FRAMES, NOISE = .5, 10, .2


def write_design(root):
    topology_written = {}
    for k, system in enumerate(SYSTEMS):
        extra = k * STEP
        universe = UNIVERSE.copy()
        universe.dimensions = BOX
        for index, replica in enumerate(REPLICAS):
            rng = np.random.default_rng(1000 * k + index)
            xyz = []
            for _ in range(FRAMES):
                xy = np.array([((i + .5) * SPACING, (j + .5) * SPACING) for i in range(NX) for j in range(NX)])
                lower = np.c_[xy, CENTER - HALF - extra + rng.normal(0, NOISE, len(xy))]
                upper = np.c_[xy, CENTER + HALF + extra + rng.normal(0, NOISE, len(xy))]
                leaflet = np.r_[np.zeros(len(xy), bool), np.ones(len(xy), bool)]
                xyz.append(coordinates(np.r_[lower, upper], leaflet, TARGETS))
            if system not in topology_written:
                universe.atoms.positions = xyz[0]
                universe.atoms.write(root / f"{system}.pdb", bonds="all")
                topology_written[system] = mda.Universe(root / f"{system}.pdb")
            topology = topology_written[system]
            with mda.Writer(str(root / f"{system}_{replica}.xtc"), topology.atoms.n_atoms) as writer:
                for frame, positions in enumerate(xyz):
                    topology.atoms.positions = positions
                    topology.dimensions = BOX
                    topology.trajectory.ts.time = 10. * frame
                    writer.write(topology.atoms)
    config = {
        "output": "results",
        "systems": {system: {"topology": f"{system}.pdb", "composition": {"DPPC": 36, "POPC": 36},
                             "replicas": {replica: {"trajectory": f"{system}_{replica}.xtc"} for replica in REPLICAS}}
                    for system in SYSTEMS},
        "populations": {"DPPC": "resname DPPC and name P", "POPC": "resname POPC and name P"},
        "selections": {"heads": "name P"},
        "analyses": {"membrane": {"defaults": {"anchors": "@heads"}, "thickness": {"bilayer": {}},
                                  "area_per_lipid": {"leaflets": {}}}},
        "statistics": {"contrasts": {"s5_minus_s0": ["s0", "s5"]}, "block_frames": 2, "min_effective": 4, "min_blocks": 3,
                       "draws": 400},
        "publication": {"formats": ["svg"]},
    }
    path = root / "study.yaml"
    path.write_text(yaml.safe_dump(config, sort_keys=False))
    return path


def records(root):
    return [json.loads(line) for line in (root / "records.jsonl").read_text().splitlines()]


@pytest.fixture(scope="module")
def design(tmp_path_factory):
    root = tmp_path_factory.mktemp("six-systems")
    config = write_design(root)
    assert cli.main(["execute", str(config)]) == 0
    assert cli.main(["statistics", str(config), "--output", str(root / "statistics")]) == 0
    return root, config


def test_system_means_and_direct_contrasts_group_by_string_system_identity(design):
    root, _ = design
    rows = records(root / "statistics")
    thickness = [row for row in rows if row["measurement"]["estimator_id"] == "thickness"]
    means = {row["system"]: row for row in thickness if row["record_kind"] == "system"}
    assert set(means) == set(SYSTEMS)
    for k, system in enumerate(SYSTEMS):
        row = means[system]
        # Each mean is formed from exactly its own system's three replicas, named [system, replica].
        assert sorted(map(tuple, row["contributing_replicas"])) == [(system, replica) for replica in REPLICAS]
        assert row["reference_system"] is None and row["replica"] is None
        # Physical oracle: twice the half-thickness of this system's lattice.
        assert row["value"] == pytest.approx(2 * (HALF + k * STEP), abs=.15)
    contrast, = (row for row in thickness if row["record_kind"] == "contrast")
    assert (contrast["system"], contrast["reference_system"]) == ("s5", "s0")
    assert contrast["value"] == pytest.approx(means["s5"]["value"] - means["s0"]["value"], abs=1e-9)
    assert contrast["value"] == pytest.approx(2 * 5 * STEP, abs=.2)
    # The contrast reads only its two systems: their six replicas, and an interval from their draws alone.
    assert sorted(map(tuple, contrast["contributing_replicas"])) == [
        (system, replica) for system in ("s0", "s5") for replica in REPLICAS]
    low, high = contrast["confidence_interval"]
    assert contrast["uncertainty_status"] == "supported" and low < contrast["value"] < high
    assert not any("project" in json.dumps(row) for row in rows)


def test_contrast_reversal_negates_exactly(design):
    root, config = design
    cfg = yaml.safe_load(config.read_text())
    cfg["statistics"]["contrasts"] = {"s0_minus_s5": ["s5", "s0"]}
    reversed_config = root / "reversed.yaml"
    reversed_config.write_text(yaml.safe_dump(cfg, sort_keys=False))
    assert cli.main(["statistics", str(reversed_config), "--output", str(root / "reversed-statistics")]) == 0
    forward = {(row["measurement"]["estimator_id"], tuple(row["group"])): row for row in records(root / "statistics")
               if row["record_kind"] == "contrast"}
    backward = {(row["measurement"]["estimator_id"], tuple(row["group"])): row
                for row in records(root / "reversed-statistics") if row["record_kind"] == "contrast"}
    assert forward.keys() == backward.keys() and forward
    for key, row in forward.items():
        other = backward[key]
        assert (other["system"], other["reference_system"]) == ("s0", "s5")
        assert other["value"] == -row["value"]
    systems = {row["system"]: row["value"] for row in records(root / "reversed-statistics")
               if row["record_kind"] == "system"}
    assert systems == {row["system"]: row["value"] for row in records(root / "statistics")
                       if row["record_kind"] == "system"}


def test_independent_per_system_scheduling_saves_identical_evidence_and_statistics(design, tmp_path):
    root, _ = design
    copy = tmp_path / "scheduled"
    copy.mkdir()
    config = write_design(copy)
    for system in reversed(SYSTEMS):   # one task per system, in another order
        assert cli.main(["execute", str(config), "--system", system]) == 0

    def evidence(base):
        return {path.relative_to(base).as_posix(): file_digest(path)
                for path in (base / "results/replicas").rglob("*") if path.is_file() and path.suffix != ".json"}

    assert evidence(copy) == evidence(root)
    assert cli.main(["statistics", str(config), "--output", str(copy / "statistics")]) == 0
    assert (copy / "statistics/records.jsonl").read_bytes() == (root / "statistics/records.jsonl").read_bytes()


def test_six_system_baseline_publication_keeps_every_system_and_the_exact_export(design):
    root, config = design
    output = root / "publication"
    assert cli.main(["publish", str(config), "--statistics", str(root / "statistics"), "--output", str(output)]) == 0
    manifest = json.loads((output / "manifest.json").read_text())
    assert (output / "records.jsonl").read_bytes() == (root / "statistics/records.jsonl").read_bytes()
    assert {item["path"]: (item["status"], item["composition"]) for item in manifest["decisions"]} == {
        "membrane.thickness.bilayer": ("generated", "scalar_forest"),
        "membrane.area_per_lipid.leaflets": ("generated", "scalar_forest")}
    svg = "".join((output / artifact).read_text() for figure in manifest["figures"] for artifact in figure["artifacts"])
    assert all(system in svg for system in SYSTEMS)


# Several named contrasts in one generation: a shared reference, a disjoint pair, an exact reversal, a
# pair whose reference sorts after its target, and a second name for one ordered pair.
NAMED = {"s5_minus_s0": ["s0", "s5"], "s1_minus_s0": ["s0", "s1"], "s3_minus_s2": ["s2", "s3"],
         "s0_minus_s5": ["s5", "s0"], "s1_minus_s4": ["s4", "s1"], "widest": ["s0", "s5"]}
PAIRS = list(dict.fromkeys(map(tuple, NAMED.values())))


@pytest.fixture(scope="module")
def named(design):
    root, config = design
    cfg = yaml.safe_load(config.read_text())
    cfg["statistics"]["contrasts"] = NAMED
    path = root / "named.yaml"
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))
    assert cli.main(["statistics", str(path), "--output", str(root / "named-statistics")]) == 0
    return root, path


def test_named_contrasts_each_read_only_their_two_systems(named):
    root, _ = named
    rows = records(root / "named-statistics")
    single = records(root / "statistics")
    ids = lambda row: (row["measurement"]["estimator_id"], tuple(row["group"]), tuple(row["metric_coordinate"]))  # noqa: E731
    # Replica and system records are those of the one-contrast generation, row for row.
    assert [row for row in rows if row["record_kind"] != "contrast"] == [
        row for row in single if row["record_kind"] != "contrast"]
    means = {(ids(row), row["system"]): row["value"] for row in rows if row["record_kind"] == "system"}
    contrasts = {(ids(row), row["reference_system"], row["system"]): row
                 for row in rows if row["record_kind"] == "contrast"}
    identities = {ids(row) for row in rows}
    # Every identity has exactly one record per named ordered pair, in authored order after its systems;
    # a pair with two names is inferred once.
    assert set(contrasts) == {(key, *pair) for key in identities for pair in PAIRS}
    assert len(contrasts) == sum(row["record_kind"] == "contrast" for row in rows)
    for key in identities:
        assert [(row["reference_system"], row["system"]) for row in rows
                if ids(row) == key and row["record_kind"] == "contrast"] == PAIRS
    for (key, reference, target), row in contrasts.items():
        assert row["value"] == pytest.approx(means[key, target] - means[key, reference], abs=1e-9)
        assert sorted(map(tuple, row["contributing_replicas"])) == sorted(
            (system, replica) for system in (reference, target) for replica in REPLICAS)
        if key[0] == "thickness":
            # Physical oracle: the thickness difference of the two lattices.
            k = SYSTEMS.index(target) - SYSTEMS.index(reference)
            assert row["value"] == pytest.approx(2 * k * STEP, abs=.2)
            assert row["uncertainty_status"] == "supported"
    # The shared contrast is the one-contrast generation's record exactly, its interval included.
    original = {ids(row): row for row in single if row["record_kind"] == "contrast"}
    for key, row in original.items():
        assert contrasts[key, "s0", "s5"] == row
        reverse = contrasts[key, "s5", "s0"]
        assert reverse["value"] == -row["value"]
        if row["confidence_interval"] is not None:
            assert reverse["confidence_interval"] == [-row["confidence_interval"][1], -row["confidence_interval"][0]]
    manifest = json.loads((root / "named-statistics/manifest.json").read_text())
    assert manifest["contrasts"] == {name: {"reference": a, "target": b} for name, (a, b) in NAMED.items()}


def test_named_contrasts_publish_one_ordered_row_per_pair(named):
    root, config = named
    output = root / "named-publication"
    assert cli.main(["publish", str(config), "--statistics", str(root / "named-statistics"),
                     "--output", str(output)]) == 0
    manifest = json.loads((output / "manifest.json").read_text())
    assert (output / "records.jsonl").read_bytes() == (root / "named-statistics/records.jsonl").read_bytes()
    assert {item["status"] for item in manifest["decisions"]} == {"generated"}
    svg = "".join((output / artifact).read_text() for figure in manifest["figures"] for artifact in figure["artifacts"])
    # Each forest row names its ordered pair by the systems' display labels, target first.
    for reference, target in PAIRS:
        assert f"{target} − {reference}" in svg
    assert manifest["contrasts"] == {name: {"reference": a, "target": b} for name, (a, b) in NAMED.items()}


def _publish(root, config, name, **publication):
    cfg = yaml.safe_load(config.read_text())
    cfg["publication"].update(publication)
    path = root / f"{name}.yaml"
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))
    output = root / name
    status = cli.main(["publish", str(path), "--statistics", str(root / "named-statistics"), "--output", str(output)])
    return status, output


def _drawn(output):
    """Each drawn figure's systems, and the ordered pairs of its contrast rows, from the receipt and SVG text."""
    manifest = json.loads((output / "manifest.json").read_text())
    svg = "".join((output / artifact).read_text() for figure in manifest["figures"] for artifact in figure["artifacts"])
    return manifest, svg


@pytest.mark.parametrize("systems,chosen,pairs", [
    (["s5", "s0", "s1"], None, [("s0", "s5"), ("s0", "s1"), ("s5", "s0")]),
    (["s0", "s1", "s5"], ["s1_minus_s0"], [("s0", "s1")]),
    (["s0", "s5"], ["widest", "s5_minus_s0"], [("s0", "s5")]),
    (["s2"], None, []),
])
def test_publication_draws_selected_systems_and_their_named_contrasts(named, capsys, systems, chosen, pairs):
    root, config = named
    tag = "-".join(systems) + ("-" + "-".join(chosen) if chosen else "")
    extra = {"systems": systems, **({"contrasts": chosen} if chosen else {})}
    status, output = _publish(root, config, f"subset-{tag}", **extra)
    assert status == 0, capsys.readouterr().err
    manifest, svg = _drawn(output)
    # The complete generation is exported unchanged.
    assert (output / "records.jsonl").read_bytes() == (root / "named-statistics/records.jsonl").read_bytes()
    assert {item["status"] for item in manifest["decisions"]} == {"generated"}
    assert [item["system"] for item in manifest["systems"]] == systems
    assert {tuple(pair.values()) for pair in manifest["contrasts"].values()} == set(pairs)
    for figure in manifest["figures"]:
        assert figure["plan"]["system_order"] == systems
    drawn = {(reference, target) for reference in SYSTEMS for target in SYSTEMS
             if f"{target} − {reference}" in svg}
    assert drawn == set(pairs)
    if not pairs:
        assert "Direct contrast" not in svg


@pytest.mark.parametrize("extra,message", [
    ({"contrasts": ["nonexistent"]}, "publication.contrasts names 'nonexistent', which the statistics generation"),
    ({"systems": ["s0", "s1"], "contrasts": ["s3_minus_s2"]},
     "publication.contrasts selects s3_minus_s2 .s3 minus s2., but publication.systems omits s2, s3"),
    ({"contrasts": ["widest", "widest"]}, "publication.contrasts repeats a name"),
])
def test_publication_refuses_unknown_or_incompatible_contrast_names(named, capsys, extra, message):
    root, config = named
    capsys.readouterr()
    status, output = _publish(root, config, "refused-" + "-".join(extra.get("contrasts")), **extra)
    assert status == 2 and not output.exists()
    assert pytest.importorskip("re").search(message, capsys.readouterr().err)

