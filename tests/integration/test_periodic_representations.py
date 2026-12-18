"""One physical trajectory, stored in different periodic images, measured by every catalog estimator.

The catalog study's synthetic membrane–protein system (``test_complete_catalog``)
is translated so that both protein chains, lipids and waters straddle the
lateral faces, then written four ways:

* ``whole``: every molecule whole, partly outside the primary cell;
* ``wrapped``: every atom wrapped into the primary cell, splitting molecules;
* ``images``: every bonded molecule moved by its own random lattice vector in every frame;
* ``far``: every molecule moved by a large constant lattice vector (up to ±40 cells), as in
  a long, highly unwrapped trajectory.

Coordinates are multiples of 1/64 Å, the cell lengths are whole and DCD stores
Å in float32, so every representation is exact in storage and differences between atoms are
exact in float64. Every estimator that depends only on physical geometry must
then publish the same evidence; a difference is a periodic-geometry defect,
not roundoff. Displacement depends on the continuous history, which every
representation preserves, and is held to the same standard; fitted
measurements start from the same physical configuration.
"""

import shutil

import MDAnalysis as mda
import numpy as np
import pytest
import yaml

from mdscope import cli
from mdscope.core.evidence_io import iter_evidence, load_evidence_manifest
from tests.integration.test_complete_catalog import (
    BOX, PROTEIN_REFERENCE, catalog_config, frame, topology,
)

pytestmark = [pytest.mark.integration, pytest.mark.slow]

FRAMES, INTERVAL = 9, 10.
SHIFT = np.array([41., 37., 0.])            # chains A and B straddle x = 60 and y = 60
LENGTHS = np.asarray(BOX[:3])
REPRESENTATIONS = ("whole", "wrapped", "images", "far")


def physical_frames():
    """The catalog's first system, translated across the lateral faces and quantized to 1/64 Å."""
    rng = np.random.default_rng(97)
    drift = np.zeros((2 * 6 * 6, 2))
    state = rng.random(8) < .5
    frames = []
    for step in range(FRAMES):
        if step:
            drift += rng.normal(0, .4, drift.shape)
            state = np.where(rng.random(8) < .3, ~state, state)
        frames.append(np.round((frame(0, rng, drift, 0, state).astype(float) + SHIFT) * 64) / 64)
    return np.asarray(frames)


def represent(frames, fragments, kind):
    rng = np.random.default_rng(13)
    if kind == "whole":
        return frames
    if kind == "wrapped":
        return frames - np.floor(frames / LENGTHS) * LENGTHS
    out = frames.copy()
    constant = rng.integers(-40, 41, (len(fragments), 3))
    for step in range(len(frames)):
        for index, atoms in enumerate(fragments):
            images = rng.integers(-2, 3, 3) if kind == "images" else constant[index]
            out[step, atoms] += images * LENGTHS
    return out


def write_study(root, positions, first):
    """The study of one replica storing ``positions``; its topology holds the whole ``first`` frame."""
    universe = topology(0)
    universe.atoms.positions = first
    universe.select_atoms("chainID A B").positions = PROTEIN_REFERENCE
    universe.atoms.write(root / "s0.pdb", bonds="all")
    shutil.copyfile(root / "s0.pdb", root / "reference.pdb")
    universe = mda.Universe(str(root / "s0.pdb"))
    with mda.Writer(str(root / "s0_r1.dcd"), universe.atoms.n_atoms) as writer:
        for step, xyz in enumerate(positions):
            universe.atoms.positions = xyz
            universe.dimensions = BOX
            universe.trajectory.ts.time = step * INTERVAL
            writer.write(universe.atoms)
    cfg = catalog_config()
    cfg["systems"] = {"s0": {"topology": "s0.pdb", "composition": {"DPPC": 36, "POPC": 36},
                             "replicas": {"r1": {"trajectory": "s0_r1.dcd"}}}}
    cfg["frames"] = {"start": 1, "stride": 2}
    cfg["statistics"].pop("contrasts")
    analyses = cfg["analyses"]
    analyses["displacement"]["diffusion_coefficient"]["diffusion_coefficient"]["fit_window_ps"] = [20, 60]
    for estimator in ("restricted_mean_episode_duration", "event_survival_function"):
        analyses["derived"][estimator][estimator]["horizon_ps"] = 40
    (root / "study.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
    return root / "study.yaml"


def evidence(root):
    """Every published measurement's decoded rows, by measurement, role and group."""
    saved = {}
    base = root / "results" / "replicas" / "s0" / "r1" / "evidence"
    for path in sorted(base.glob("*/*")):
        manifest = load_evidence_manifest(path)
        key = manifest.binding.key
        for batch in iter_evidence(manifest, path, replica=manifest.replica, key=key, window=manifest.window,
                                   groups=tuple(dict.fromkeys(s.group for s in manifest.streams)),
                                   roles=tuple(dict.fromkeys(s.role for s in manifest.streams)),
                                   budget_bytes=64 << 20):
            values = np.asarray(batch.values.todense() if hasattr(batch.values, "todense") else batch.values.data,
                                dtype=float)
            rows = saved.setdefault((key.estimator_id, key.run_id, batch.role, batch.groups), [])
            rows.append((values, np.asarray(batch.state)))
    return {name: (np.concatenate([v for v, _ in rows]), np.concatenate([s for _, s in rows]))
            for name, rows in saved.items()}


@pytest.fixture(scope="module")
def measured(tmp_path_factory):
    physical = physical_frames()
    fragments = [fragment.indices for fragment in topology(0).atoms.fragments]
    results = {}
    for kind in REPRESENTATIONS:
        root = tmp_path_factory.mktemp(kind)
        config = write_study(root, represent(physical, fragments, kind), physical[0])
        assert cli.main(["resolve", str(config), "--output", str(root / "resolved.yaml")]) == 0
        assert cli.main(["execute", str(root / "resolved.yaml")]) == 0
        results[kind] = evidence(root)
    return results


@pytest.mark.parametrize("kind", REPRESENTATIONS[1:])
def test_every_estimator_publishes_the_same_evidence_in_every_periodic_representation(measured, kind):
    reference, other = measured["whole"], measured[kind]
    assert other.keys() == reference.keys()
    differing = []
    for name, (values, state) in reference.items():
        theirs, their_state = other[name]
        same = (values.shape == theirs.shape and np.array_equal(state, their_state)
                and np.allclose(values, theirs, rtol=1e-9, atol=1e-6, equal_nan=True))
        if not same:
            gap = (np.nanmax(np.abs(values - theirs)) if values.shape == theirs.shape else "shape")
            differing.append((*name[:2], gap, int(np.sum(state != their_state)) if state.shape == their_state.shape
                              else "shape"))
    assert not differing, f"{kind} changes {differing}"


def test_every_catalog_estimator_is_compared(measured):
    from mdscope.contracts.measurements import estimator_definitions

    measured_estimators = {name[0] for name in measured["whole"]}
    frame_estimators = {d.id for d in estimator_definitions() if d.coordinate_role != "saved"}
    assert frame_estimators <= measured_estimators
