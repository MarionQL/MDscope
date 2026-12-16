"""The face-spacing policy (``contracts.measurements.FACE_SPACING``) on the review's exact-boundary fixture.

A 60 × 60 × 100 Å cell and explicit 1 Å density bins from −50 to +50 Å. Under
the earlier rule the z face spacing was the cell volume over the face area,
99.99999999999999 Å, so both outer bins had invalid denominators in every
frame; under the policy it is the axis vector along the unit normal, exactly
100 Å, and they are observed. The earlier rule is reproduced here as it was
measured: its kernel spacing and its identity (the request without the
policy). Its evidence and checkpoints are a different measurement: execution,
resumption and statistics refuse them and leave them in place, never mix them
with corrected observations.
"""
from dataclasses import replace
import shutil

import MDAnalysis as mda
from MDAnalysis.lib.mdamath import triclinic_vectors
import numpy as np
import pytest

from mdscope.analyses import membrane
from mdscope.analyses.distributions import density
from mdscope.config import load_config, resolve_config, runs
from mdscope.contracts.outputs import ObservationState
from mdscope.core.evidence_io import iter_evidence, load_evidence_manifest
from mdscope.pipeline import streaming
from tests.contracts.test_analysis_hierarchy import without_face_spacing
from tests.pipeline.test_study_workflows import digests, edit, run
from tests.study_fixture import write_study

BOX = triclinic_vectors(np.array([60, 60, 100, 90, 90, 90], dtype=np.float32)).astype(np.float64)
EDGE = {"population": "@heads", "bins": {"z": {"start": -50, "stop": 50, "width": 1}}}
INVALID, OBSERVED, ABSENT = (ObservationState.INVALID_DENOMINATOR, ObservationState.OBSERVED,
                             ObservationState.ABSENT_POPULATION)


def legacy_face(box, axis):
    """``periodic_face`` under the earlier rule: the spacing is the cell volume over the face area."""
    face = membrane.periodic_face(box, axis)
    if face is None:
        return None
    first, second = np.delete(face.cell.box, axis, axis=0)
    return replace(face, spacing=float(np.linalg.det(face.cell.box)) / float(np.linalg.norm(np.cross(first, second))))


def legacy(patch):
    """Measure as the earlier rule did: its kernel spacing, and requests without the policy."""
    patch.setattr(density, "periodic_face", legacy_face)
    request = runs._measurement_request

    def without(estimator, run_id, selections, criterion, *args, **kwargs):
        return request(estimator, run_id, selections, {name: value for name, value in criterion.items()
                                                       if name != "face_spacing"}, *args, **kwargs)

    patch.setattr(runs, "_measurement_request", without)


def study(root):
    config = write_study(root)

    def change(cfg):
        cfg["analyses"] = {"distributions": {"density_1d": {"edge": EDGE}}}
        cfg.pop("fits")
        cfg["publication"].pop("figures")

    return edit(config, change)


def observed(config):
    """Each replica's ``(states, weights)`` of the density, frames × bins, and its scientific_id."""
    found = {}
    for path in sorted((config.parent / "results/replicas").glob("*/*/evidence/density_1d/edge/manifest.json")):
        manifest = load_evidence_manifest(path.parent)
        group, = {stream.group for stream in manifest.streams if stream.role == "bin_weight"}
        stripes = list(iter_evidence(manifest, path.parent, replica=manifest.replica, key=manifest.binding.key,
                                     window=manifest.window, groups=(group,), roles=("bin_weight",),
                                     budget_bytes=16 << 20))
        found["/".join(manifest.replica)] = (np.concatenate([batch.state for batch in stripes]),
                                             np.ma.concatenate([batch.values for batch in stripes]).filled(np.nan),
                                             manifest.binding.key.scientific_id)
    assert len(found) == 4
    return found


def test_the_fixture_is_the_exact_boundary_case():
    assert membrane.periodic_face(BOX, 2).spacing == 100.0
    assert legacy_face(BOX, 2).spacing == 99.99999999999999


def test_evidence_of_the_earlier_rule_is_refused_and_fresh_evidence_observes_the_outer_bins(tmp_path, monkeypatch,
                                                                                            capsys):
    config = study(tmp_path / "earlier")
    shutil.copytree(config.parent, tmp_path / "fresh")
    fresh = tmp_path / "fresh" / config.name
    with monkeypatch.context() as patch:
        legacy(patch)
        assert run("execute", config) == 0
    earlier = observed(config)
    request, = resolve_config(load_config(config))
    for states, _, identity in earlier.values():
        # The earlier identity is the request without the policy: what the base revision measured and recorded.
        assert identity == without_face_spacing(request) != request.key.scientific_id
        assert (states[..., [0, -1]] == INVALID).all() and not (states[..., 1:-1] == INVALID).any()

    # Execution refuses the earlier evidence and leaves it exactly in place.
    before = digests(config.parent)
    capsys.readouterr()
    assert run("execute", config) == 2
    assert "Published evidence is invalid for the configured measurements and was left unchanged" in (
        capsys.readouterr().err)
    assert digests(config.parent) == before
    # Saved-only statistics refuse it too, and write nothing.
    assert run("statistics", config, "--output", tmp_path / "statistics") == 2
    assert not (tmp_path / "statistics").exists()
    assert digests(config.parent) == before

    # Fresh evidence under the policy observes the outer bins; everything inside them is unchanged.
    assert run("execute", fresh) == 0
    corrected = observed(fresh)
    for replica, (states, weights, identity) in corrected.items():
        old_states, old_weights, _ = earlier[replica]
        assert identity == request.key.scientific_id
        assert np.isin(states[..., [0, -1]], (OBSERVED, ABSENT)).all()
        assert np.array_equal(states[..., 1:-1], old_states[..., 1:-1])
        assert np.array_equal(weights[..., 1:-1], old_weights[..., 1:-1], equal_nan=True)
        assert np.isfinite(weights[..., [0, -1]]).all()
    # A replay finds every measurement complete and changes nothing; statistics admit the fresh evidence.
    published = digests(fresh.parent)
    assert run("execute", fresh) == 0
    assert digests(fresh.parent) == published
    with monkeypatch.context() as patch:
        patch.setattr(mda, "Universe", lambda *a, **k: pytest.fail("saved-only statistics opened an input"))
        assert run("statistics", fresh, "--output", tmp_path / "fresh-statistics") == 0


def test_an_interrupted_stream_of_the_earlier_rule_is_not_resumed(tmp_path, monkeypatch, capsys):
    config = study(tmp_path / "study")
    edit(config, lambda cfg: cfg["execution"].update(chunk_frames=4))
    save = streaming.atomic_json

    def interrupt(path, checkpoint):
        if checkpoint.get("next_part") == 2:
            raise OSError("injected checkpoint write failure")
        save(path, checkpoint)

    with monkeypatch.context() as patch:
        legacy(patch)
        patch.setattr(streaming, "atomic_json", interrupt)
        assert run("execute", config) == 2  # the injected OSError is reported, not raised
    stream = sorted((config.parent / "results/replicas").glob("*/*/stream/checkpoint.json"))
    assert len(stream) == 1
    before = digests(config.parent)
    capsys.readouterr()
    assert run("execute", config) == 2
    err = capsys.readouterr().err
    assert "The interrupted stream in" in err and "was started for" in err
    assert digests(config.parent) == before
