"""Typed temporal evidence generations, admission and projected reads (#359)."""
import numpy as np
import pytest


def test_typed_apl_evidence_projects_and_preserves_identity(tmp_path):
    from dataclasses import replace

    import MDAnalysis as mda

    from mdscope.config.runs import bind_measurement_selections, measurement_requests
    from mdscope.contracts.outputs import (
        EvidenceBatch, EvidenceBinding, FrameGrid, FrameRange, ObservationState, PhysicalWindow,
    )
    from mdscope.core.evidence_io import iter_evidence, load_evidence_manifest, write_evidence
    from mdscope.pipeline.persisted_inputs import validate_saved_evidence

    request, = measurement_requests({"analyses": {"membrane": {
        "enabled": True, "headgroup_selection": "name P",
    }}})
    replica = ("project", "condition", "replica")
    topology = mda.Universe.empty(4, n_residues=2, atom_resindex=[0, 0, 1, 1])
    topology.add_TopologyAttr("names", ["P", "C", "P", "C"])
    topology.add_TopologyAttr("bonds", [(0, 1), (2, 3)])
    identities, receipts = bind_measurement_selections(
        topology, (request,), species_anchors={"lipid": np.array([0, 2])},
    )
    binding = EvidenceBinding.from_resolved(request, identities, receipts)
    assert binding.bound_scientific_id == receipts[request.key].fingerprint
    changed_groups, _ = bind_measurement_selections(
        topology, (request,), species_anchors={"other": np.array([0, 2])},
    )
    assert changed_groups.topology_id == identities.topology_id
    with pytest.raises(ValueError, match="resolved measurement receipt"):
        EvidenceBinding.from_resolved(request, changed_groups, receipts)
    grid = FrameGrid(replica, np.array([4, 5, 6]), np.array([8, 10, 12]),
                     np.array([2., 5., 9.]), np.array([True, True, False]),
                     "d" * 64, "source", "periodic")
    batches = []
    for group, count in ((("upper",), 1), (("lower",), 1)):
        for role, unit, values in (
            ("projected_area", "Å²", np.array([[24.], [30.], [0.]])),
            ("eligible_lipid_count", "lipids", np.array([[count], [count], [0]])),
        ):
            batches.append(EvidenceBatch(
                binding, grid, role, unit, (group,), values,
                np.array([[0], [0], [ObservationState.MISSING_OBSERVATION]], dtype=np.uint8),
                np.array([[True], [True], [False]]),
            ))
    hidden = replace(batches[0], values=np.ma.array(batches[0].values, mask=[[1], [0], [0]]))
    with pytest.raises(ValueError, match="Nonfinite observed evidence"):
        write_evidence(tmp_path / "hidden", iter((hidden, *batches[1:])), request, encoding="npy")
    roots = [tmp_path / "npy", tmp_path / "parquet"]
    manifests = [write_evidence(root, iter(batches), request, encoding=codec)
                 for root, codec in zip(roots, ("npy", "parquet-zstd-3"))]
    a, b = manifests
    assert a.scientific_id == b.scientific_id
    assert a.physical_id != b.physical_id
    with pytest.raises(ValueError, match="bonded"):
        write_evidence(tmp_path / "unbound",
                       (replace(batch, binding=replace(binding, bonded_population_bound=False)) for batch in batches),
                       request, encoding="npy")
    kwargs = dict(replica=replica, key=request.key, window=PhysicalWindow(2., 9.),
                  groups=(("upper",),), roles=("projected_area", "eligible_lipid_count"),
                  frames=FrameRange(5, 7), budget_bytes=4194304)
    for root, manifest in zip(roots, manifests):
        assert load_evidence_manifest(root) == manifest
        validate_saved_evidence(manifest, request, root, binding=binding)
        parts = list(iter_evidence(manifest, root, **kwargs))
        area, counts = {p.role: p for p in parts}.values()
        assert area.grid.ordinals.tolist() == [5, 6]
        assert area.grid.time_ps.tolist() == [5., 9.]
        assert area.values[0, 0] / counts.values[0, 0] == 30.
        assert area.state[:, 0].tolist() == [0, ObservationState.MISSING_OBSERVATION]
        assert not area.values.flags.writeable and not area.values.mask.flags.writeable
        assert not area.state.flags.writeable and not area.grid.time_ps.flags.writeable
        with pytest.raises(ValueError, match="budget"):
            list(iter_evidence(manifest, root, **{**kwargs, "budget_bytes": 1}))
    resized = []
    for batch in batches:
        for section in (slice(0, 1), slice(1, 3)):
            stripe = replace(grid, ordinals=grid.ordinals[section], source_indices=grid.source_indices[section],
                             time_ps=grid.time_ps[section], valid=grid.valid[section])
            resized.append(replace(batch, grid=stripe, values=batch.values[section],
                                   state=batch.state[section], eligible=batch.eligible[section]))
    changed = write_evidence(tmp_path / "rechunked", iter(resized), request, encoding="npy")
    assert changed.scientific_id == a.scientific_id
    assert changed.physical_id != a.physical_id
    with pytest.raises(ValueError, match="binding"):
        validate_saved_evidence(a, request, roots[0], binding=replace(binding, grouping_id="e" * 64))
    piece = roots[0] / a.parts[0].path
    payload = piece.read_bytes()
    piece.write_bytes(payload[:-1] + bytes([payload[-1] ^ 1]))
    with pytest.raises(ValueError, match="receipt"):
        validate_saved_evidence(a, request, roots[0])


def _apl_generation(tmp_path, name, *, frames=96, stripe=32, encoding="npy"):
    """Two-leaflet APL evidence in aligned stripes, written by the public writer."""
    from mdscope.config.runs import measurement_requests
    from mdscope.contracts.outputs import EvidenceBatch, EvidenceBinding, FrameGrid, ObservationState
    from mdscope.core.evidence_io import write_evidence

    request, = measurement_requests({"analyses": {"membrane": {
        "enabled": True, "headgroup_selection": "name P",
    }}})
    binding = EvidenceBinding(request.key, "a" * 64, "b" * 64, "c" * 64, True, request.grouping)
    ordinals = np.arange(frames)
    valid = ordinals % 7 != 3
    state = np.where(valid, 0, ObservationState.MISSING_OBSERVATION).astype(np.uint8)[:, None].repeat(2, 1)
    area = np.linspace(55., 65., frames)[:, None].repeat(2, 1)
    counts = np.array([[1, 1]]).repeat(frames, 0)

    def batches():
        for start in range(0, frames, stripe):
            section = slice(start, start + stripe)
            grid = FrameGrid(("project", "condition", "replica"), ordinals[section], 2 * ordinals[section],
                             0.5 * ordinals[section], valid[section], "d" * 64, "source", "periodic")
            for role, unit, values in (("projected_area", "Å²", area), ("eligible_lipid_count", "lipids", counts)):
                yield EvidenceBatch(binding, grid, role, unit, (("lower",), ("upper",)), values[section],
                                    state[section], state[section] == 0)

    root = tmp_path / name
    return request, root, batches, write_evidence(root, batches(), request, encoding=encoding)


def test_admission_budget_covers_aligned_roles_before_payload_decode(tmp_path, monkeypatch):
    from mdscope.core import evidence_io
    from mdscope.pipeline.persisted_inputs import validate_saved_evidence

    request, root, batches, manifest = _apl_generation(tmp_path, "aligned")
    projection = dict(replica=manifest.replica, key=request.key, window=manifest.window)

    def single_role_fits(budget):
        try:
            for group in (("lower",), ("upper",)):
                for role in ("projected_area", "eligible_lipid_count"):
                    for _ in evidence_io.iter_evidence(manifest, root, groups=(group,), roles=(role,),
                                                       budget_bytes=budget, **projection):
                        pass
        except ValueError as exc:
            assert "budget" in str(exc)
            return False
        return True

    # Independently find the smallest budget at which every single stripe projects.
    low, high = 1, 1 << 26
    assert single_role_fits(high) and not single_role_fits(low)
    while high - low > 1:
        middle = (low + high) // 2
        low, high = (low, middle) if single_role_fits(middle) else (middle, high)
    opened = []
    decode = evidence_io._decode
    monkeypatch.setattr(evidence_io, "_decode", lambda *args: opened.append(args[1].path) or decode(*args))
    for budget in (high, high + 1024):
        with pytest.raises(ValueError, match="Aligned evidence stripe exceeds byte budget"):
            validate_saved_evidence(manifest, request, root, budget_bytes=budget)
        with pytest.raises(ValueError, match="Aligned evidence stripe exceeds byte budget"):
            evidence_io.verify_evidence(manifest, root, budget_bytes=budget)
    assert opened == []
    target = tmp_path / "unadmissible"
    with pytest.raises(ValueError, match="Aligned evidence stripe exceeds byte budget.*max_part_bytes"):
        evidence_io.write_evidence(target, batches(), request, encoding="npy", admission_budget_bytes=high)
    assert not target.exists() and not list(tmp_path.glob(".evidence-*"))
    opened.clear()
    validate_saved_evidence(manifest, request, root, budget_bytes=2 * high)
    assert sorted(opened) == sorted(part.path for part in manifest.parts)
    with pytest.raises(ValueError, match="admission budget"):
        validate_saved_evidence(manifest, request, root, budget_bytes=0)


def test_admission_rejects_forged_contradictory_support_with_valid_receipts(tmp_path):
    from dataclasses import asdict, replace
    from hashlib import sha256
    import json

    from mdscope.contracts.outputs import ObservationState
    from mdscope.core.evidence_io import iter_evidence, load_evidence_manifest, verify_evidence
    from mdscope.pipeline.persisted_inputs import validate_saved_evidence

    request, root, _, manifest = _apl_generation(tmp_path, "forged")
    validate_saved_evidence(manifest, request, root)

    def digest(data):
        return sha256(json.dumps(data, sort_keys=True, allow_nan=False).encode()).hexdigest()

    # Forge the upper-leaflet count stripe 0: frame 0 becomes an absent population
    # while the committed area still reports it observed. Each stripe stays valid alone.
    target = next(p for p in manifest.parts if (p.role, p.group, p.frames.start)
                  == ("eligible_lipid_count", ("upper",), 0))
    rows = np.load(root / target.path).copy()
    assert rows["state"][0] == ObservationState.OBSERVED
    rows["state"][0], rows["eligible"][0], rows["value"][0] = ObservationState.ABSENT_POPULATION, False, 0
    np.save(root / target.path, rows, allow_pickle=False)
    payload = (root / target.path).read_bytes()
    forged_part = replace(target, nbytes=len(payload), sha256=sha256(payload).hexdigest(),
                          logical_sha256=sha256(rows.tobytes()).hexdigest())
    parts = tuple(forged_part if p == target else p for p in manifest.parts)
    stream_digest = sha256()
    for part in sorted((p for p in parts if (p.role, p.group) == (target.role, target.group)),
                       key=lambda p: p.frames.start):
        stream_digest.update(np.load(root / part.path).tobytes())
    streams = tuple(replace(s, sha256=stream_digest.hexdigest()) if (s.role, s.group) == (target.role, target.group)
                    else s for s in manifest.streams)
    forged = replace(manifest, streams=streams, parts=parts, scientific_id="", physical_id="")
    def public_data(manifest):
        data = asdict(manifest)
        data["binding"] = {key: value for key, value in data["binding"].items()
                           if value or key not in {"profile_population", "radial_population"}}
        return data

    logical = public_data(forged)
    receipts = logical.pop("parts")
    del logical["scientific_id"], logical["physical_id"]
    scientific_id = digest(logical)
    forged = replace(forged, scientific_id=scientific_id,
                     physical_id=digest({"logical": scientific_id, "parts": receipts}))
    (root / "manifest.json").write_text(json.dumps(public_data(forged)))

    # Receipts and every individual stripe are admissible on their own.
    assert load_evidence_manifest(root) == forged
    assert forged.scientific_id != manifest.scientific_id
    for role in ("projected_area", "eligible_lipid_count"):
        batches = list(iter_evidence(forged, root, replica=forged.replica, key=request.key, window=forged.window,
                                     groups=(("upper",),), roles=(role,), budget_bytes=4 << 20))
        assert len(batches) == 3
    with pytest.raises(ValueError, match="Contradictory aligned evidence support"):
        validate_saved_evidence(forged, request, root)
    with pytest.raises(ValueError, match="Contradictory aligned evidence support"):
        verify_evidence(forged, root, budget_bytes=4 << 20)


def test_sparse_state_preservation_projected_decode_and_conversion(tmp_path, monkeypatch):
    from dataclasses import replace
    import numpy as np
    import pytest

    from mdscope.config.runs import MeasurementRequest, SelectionInput
    from mdscope.contracts.measurements import MeasurementKey, estimator_definition
    from mdscope.contracts.outputs import (
        EvidenceBatch, EvidenceBinding, FrameGrid, FrameRange, ObservationState as State,
        PhysicalWindow, validate_evidence_batch,
    )
    from mdscope.core import evidence_io

    request = MeasurementRequest(
        MeasurementKey("contact_occupancy", "fixture", ""), (SelectionInput("left", "index 0", "source"),),
        (), ("reference", "partner"), "source",
    )
    request = replace(request, key=replace(request.key, scientific_id=request.scientific_fingerprint()))
    binding = EvidenceBinding(request.key, "a" * 64, "b" * 64, "c" * 64, False, request.grouping)
    replica = ("project", "system", "independent-replica")
    grid = FrameGrid(replica, np.arange(5), np.array([2, 4, 6, 8, 10]),
                     np.array([2., 3., 4., 7., 11.]), np.array([1, 1, 1, 0, 1], dtype=bool),
                     "d" * 64, "source", "triclinic")
    groups = (("chain-A:7", "lipid"), ("chain-B:7", "lipid"))
    state = np.array([[0, 0], [0, 0], [State.ABSENT_POPULATION, 0],
                      [State.MISSING_OBSERVATION, State.MISSING_OBSERVATION],
                      [State.INVALID_DENOMINATOR, 0]], dtype=np.uint8)
    eligibility = state == State.OBSERVED
    presence = EvidenceBatch(binding, grid, "pair_presence", "indicator", groups,
                             np.array([1], dtype=np.uint8), state, eligibility,
                             np.array([[0, 0]]), True)
    support = replace(presence, role="pair_eligibility", unit="eligibility", values=eligibility,
                      sparse_indices=None, omitted_zero=False)
    definition = estimator_definition(request.key.estimator_id)
    with pytest.raises(ValueError, match="Duplicate sparse"):
        validate_evidence_batch(replace(presence, sparse_indices=np.array([[0, 0], [0, 0]]),
                                       values=np.ones(2, dtype=np.uint8)), definition)
    with pytest.raises(ValueError, match="attested"):
        validate_evidence_batch(replace(presence, omitted_zero=False), definition)
    with pytest.raises(ValueError, match="attested"):
        validate_evidence_batch(replace(presence, sparse_indices=np.array([[2, 0]])), definition)

    for bad in (
        replace(support, unit="fraction"),
        replace(support, values=support.values.astype(np.float64)),
        replace(support, values=np.zeros_like(support.values)),
    ):
        with pytest.raises(ValueError, match="'pair_eligibility' requires"):
            validate_evidence_batch(bad, definition)
    altered_state = support.state.copy()
    altered_state[0, 0] = State.ABSENT_POPULATION
    altered_eligible = support.eligible.copy()
    altered_eligible[0, 0] = False
    contradictory = replace(support, state=altered_state, eligible=altered_eligible,
                            values=altered_eligible)
    validate_evidence_batch(contradictory, definition)
    for codec in ("npy", "parquet-snappy"):
        target = tmp_path / ("contradiction-" + codec)
        with pytest.raises(ValueError, match="Contradictory"):
            evidence_io.write_evidence(target, iter((presence, contradictory)), request, encoding=codec)
        assert not target.exists()
    with pytest.raises(ValueError, match="budget"):
        evidence_io.write_evidence(tmp_path / "small-budget", iter((presence, support)),
                                   request, encoding="npy", admission_budget_bytes=100)
    assert not (tmp_path / "small-budget").exists()
    encode = evidence_io._encode

    def lossy(rows, encoding):
        altered = rows.copy()
        altered.view(np.uint8)[-1] ^= 1
        return encode(altered, encoding)

    # Publication proves each encoded stripe decodes to its logical receipt.
    for codec in ("npy", "parquet-zstd-1"):
        with monkeypatch.context() as scoped:
            scoped.setattr(evidence_io, "_encode", lossy)
            with pytest.raises(ValueError, match="logical evidence receipt"):
                evidence_io.write_evidence(tmp_path / "lossy", iter((presence, support)), request, encoding=codec)
        assert not (tmp_path / "lossy").exists()
    root = tmp_path / "source"
    with pytest.raises(ValueError, match="Incomplete"):
        evidence_io.write_evidence(root, iter((presence,)), request, encoding="npy")
    assert not root.exists()
    assert not list(tmp_path.glob(".evidence-*"))
    manifest = evidence_io.write_evidence(root, iter((presence, support)), request, encoding="parquet-snappy")
    sibling = (root / "manifest.json").read_bytes()

    def interrupted(*_args, **_kwargs):
        raise OSError("injected manifest commit failure")

    with monkeypatch.context() as scoped:
        scoped.setattr(evidence_io, "atomic_json", interrupted)
        with pytest.raises(OSError, match="injected"):
            evidence_io.write_evidence(tmp_path / "interrupted", iter((presence, support)),
                                       request, encoding="npy")
    assert not (tmp_path / "interrupted").exists()
    assert not list(tmp_path.glob(".evidence-*"))
    assert (root / "manifest.json").read_bytes() == sibling
    converted = evidence_io.convert_evidence(root, tmp_path / "new", request, encoding="npy",
                                             budget_bytes=4 << 20)
    assert manifest.scientific_id == converted.scientific_id
    assert manifest.physical_id != converted.physical_id
    assert (root / "manifest.json").is_file()
    with pytest.raises(FileExistsError):
        evidence_io.write_evidence(root, iter((presence, support)), request, encoding="npy")
    args = dict(replica=replica, key=request.key, window=PhysicalWindow(2.5, 11.),
                groups=groups[:1], roles=("pair_presence",), frames=FrameRange(1, 5), budget_bytes=4 << 20)
    opened = []
    original = evidence_io._read_rows

    def record(root, part, dtype):
        opened.append((part.role, part.group))
        return original(root, part, dtype)

    monkeypatch.setattr(evidence_io, "_read_rows", record)
    with pytest.raises(ValueError, match="budget"):
        list(evidence_io.iter_evidence(manifest, root, **{**args, "budget_bytes": 100}))
    assert opened == []
    with pytest.raises(ValueError, match="budget"):
        evidence_io.verify_evidence(manifest, root, budget_bytes=100)
    assert opened == []
    projected, = evidence_io.iter_evidence(manifest, root, **args)
    assert opened == [(None, None), ("pair_presence", groups[0])]
    assert projected.grid.ordinals.tolist() == [1, 2, 3, 4]
    assert projected.values[:, 0].tolist() == [0, None, None, None]
    assert projected.state[:, 0].tolist() == [0, State.ABSENT_POPULATION,
                                              State.MISSING_OBSERVATION, State.INVALID_DENOMINATOR]
    part = next(item for item in manifest.parts if item.role == "pair_eligibility")
    (root / part.path).unlink()
    with pytest.raises(ValueError, match="Missing or corrupt"):
        evidence_io.verify_evidence(manifest, root)
    assert evidence_io.load_evidence_manifest(tmp_path / "new") == converted
