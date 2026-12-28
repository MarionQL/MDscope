"""Cross-role bounds on aligned evidence at publication and saved admission (#365).

A target count never exceeds its target population, and a composition count
never exceeds its total. Each stripe of a contradiction is valid alone, so the
bound is a property of the aligned roles that publication and admission must
check together, cell by cell on their observed support.
"""
from dataclasses import asdict, replace
from hashlib import sha256
from io import BytesIO
import json

import numpy as np
import pytest

from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import EvidenceBatch, EvidenceBinding, FrameGrid, ObservationState
from mdscope.core.evidence_io import PACK, iter_evidence, load_evidence_manifest, verify_evidence, write_evidence
from analysis_runs import nested

OBSERVED, ABSENT, MISSING = (ObservationState.OBSERVED, ObservationState.ABSENT_POPULATION,
                             ObservationState.MISSING_OBSERVATION)
UNITS = {"target_population": "targets", "occupied_target_count": "targets", "connected_fraction_sum": "targets",
         "unique_partner_count": "entities", "partner_population": "entities"}
FRAMES, STRIPE = 8, 4


def _request(estimator, **options):
    request, = measurement_requests({"analyses": nested("contacts", {"run": {
        "estimator": estimator, "left": "name CA", "right": "resname SOL SOD", "cutoff_A": 4., **options}})})
    return request


def _batches(request, groups, roles, stripe=STRIPE, valid=None, order="stripe"):
    """Aligned batches per stripe; ``roles`` maps a role to its (frames, groups) values and state."""
    identity = "a" * 64
    binding = EvidenceBinding(request.key, identity, identity, identity, True, request.grouping)
    valid = np.ones(FRAMES, bool) if valid is None else valid
    out = []
    for start in range(0, FRAMES, stripe):
        frames = slice(start, start + stripe)
        n = len(range(FRAMES)[frames])
        grid = FrameGrid(("apo", "1"), np.arange(start, start + n), np.arange(start, start + n),
                         np.arange(start, start + n) * 2., valid[frames], identity, "source", "trajectory")
        for role, (values, state) in roles.items():
            unit = UNITS.get(role, "molecules")
            out.append(EvidenceBatch(binding, grid, role, unit, groups, values[frames], state[frames],
                                     state[frames] == OBSERVED))
    if order == "role":
        out.sort(key=lambda batch: list(roles).index(batch.role))
    return out


def _occupancy(occupied, population, state):
    request = _request("coordination_occupancy", axis_kinds=["residue", "molecular_type"],
                       axis_groups=[[], ["SOD", "SOL"]])
    groups = (("A1", "SOD"), ("A1", "SOL"))
    return request, groups, {"occupied_target_count": (occupied, state), "target_population": (population, state)}


def _fraction(fraction, population, state):
    request = _request("connected_partner_fraction", axis_groups=[[], ["SOD", "SOL"]])
    groups = (("union", "SOD"), ("union", "SOL"))
    partners = np.where(state == OBSERVED, 3, 0).astype(np.int64)
    return request, groups, {"unique_partner_count": (np.minimum(partners, 1), state),
                             "partner_population": (partners, state),
                             "connected_fraction_sum": (fraction, state), "target_population": (population, state)}


def _composition(local, available, state):
    request = _request("composition_enrichment", reference="name CB")
    groups = (("SOD", "contact"), ("SOL", "contact"))
    observed = state == OBSERVED
    totals = {"local_total": np.where(observed, local, 0).sum(axis=1, keepdims=True).repeat(2, 1),
              "available_total": np.where(observed, available, 0).sum(axis=1, keepdims=True).repeat(2, 1)}
    return request, groups, {"local_count": (local, state), "available_count": (available, state),
                             **{role: (values, state) for role, values in totals.items()}}


def _valid_state():
    state = np.full((FRAMES, 2), OBSERVED, np.uint8)
    state[2, 1] = ABSENT  # an absent population: not observed, not eligible, value zero
    state[5] = MISSING  # an invalid frame
    valid = np.ones(FRAMES, bool)
    valid[5] = False
    return state, valid


def _write(tmp_path, name, fixture, *values, order="stripe", contradiction=None):
    """Publish consistent roles, or with ``contradiction`` = (role, group column, value) raised at frame 6."""
    state, valid = _valid_state()
    request, groups, roles = fixture(*values, state)
    for role, (array, _) in roles.items():
        array[state != OBSERVED] = 0
    if contradiction is not None:
        role, column, value = contradiction
        roles[role][0][6, column] = value  # frame 6 is observed in both groups, on the second stripe
    root = tmp_path / name
    manifest = write_evidence(root, _batches(request, groups, roles, valid=valid, order=order), request,
                              encoding="npy")
    return request, root, manifest


def _occupancy_values():
    population = np.full((FRAMES, 2), 5, np.int64)
    occupied = np.tile(np.array([[0, 5]]), (FRAMES, 1)).astype(np.int64)  # zero and equal both valid
    return occupied, population


def _fraction_values():
    population = np.full((FRAMES, 2), 3, np.int64)
    # Three per-target fractions of 1/3 + 1/3 + 1/3 can round just above 1 per target.
    fraction = np.tile(np.array([[0., 3 * np.nextafter(1., 2.)]]), (FRAMES, 1))
    return fraction, population


def _composition_values():
    local = np.tile(np.array([[0, 0]]), (FRAMES, 1)).astype(np.int64)  # empty local composition
    local[0] = (0, 4)
    available = np.tile(np.array([[0, 6]]), (FRAMES, 1)).astype(np.int64)  # a reference without SOD
    return local, available


VALID = {"occupancy": (_occupancy, _occupancy_values), "fraction": (_fraction, _fraction_values),
         "composition": (_composition, _composition_values)}


@pytest.mark.parametrize("name", VALID)
def test_consistent_zeros_absent_populations_and_undefined_ratios_are_admitted(tmp_path, name):
    fixture, values = VALID[name]
    request, root, manifest = _write(tmp_path, name, fixture, *values())
    verify_evidence(manifest, root)
    bound = next(s for s in manifest.streams if s.role in ("target_population", "local_total"))
    first, second = iter_evidence(manifest, root, replica=manifest.replica, key=request.key,
                                  window=manifest.window, groups=(bound.group,), roles=(bound.role,),
                                  budget_bytes=1 << 22)
    assert second.state[1, 0] == MISSING


# The raised role, its fixture and consistent values, the group column and the value above the bound.
CONTRADICTIONS = {
    "occupied_target_count": (_occupancy, _occupancy_values, 0, 6),
    "connected_fraction_sum": (_fraction, _fraction_values, 0, 3.001),
    "local_count": (_composition, _composition_values, 1, 1),
    "available_count": (_composition, _composition_values, 1, 7),
}
BOUND = {"occupied_target_count": "target_population", "connected_fraction_sum": "target_population",
         "local_count": "local_total", "available_count": "available_total"}


@pytest.mark.parametrize("role", CONTRADICTIONS)
def test_publication_refuses_a_count_above_its_aligned_bound(tmp_path, role):
    fixture, values, column, value = CONTRADICTIONS[role]
    with pytest.raises(ValueError, match=f"Contradictory evidence: {role} exceeds {BOUND[role]}"):
        _write(tmp_path, role, fixture, *values(), contradiction=(role, column, value))
    assert not (tmp_path / role).exists()


def _stored_payload(root, part):
    """One NPY part's encoded bytes, read from its receipt alone."""
    data = (root / part.path).read_bytes()
    return data if part.offset is None else data[part.offset:part.offset + part.nbytes]


def _stored_rows(root, part):
    return np.load(BytesIO(_stored_payload(root, part)), allow_pickle=False)


def as_files_generation(root):
    """Rewrite a packed generation as the version 2 layout: one numbered file per part, receipts re-signed."""
    manifest = load_evidence_manifest(root)
    parts = []
    for index, part in enumerate(manifest.parts):
        path = f"part-{index:06d}.{part.encoding.split('-')[0]}"
        (root / path).write_bytes(_stored_payload(root, part))
        parts.append(replace(part, path=path, offset=None))
    (root / PACK).unlink()
    return _resign_manifest(root, replace(manifest, version=2, parts=tuple(parts)))


def _forge(root, manifest, role, group, start, mutate):
    """Rewrite one committed stripe and re-sign every receipt, as a writer bypassing publication would."""
    target = next(p for p in manifest.parts if (p.role, p.group, p.frames.start) == (role, group, start))
    rows = _stored_rows(root, target).copy()
    mutate(rows)
    buffer = BytesIO()
    np.save(buffer, rows, allow_pickle=False)
    payload = buffer.getvalue()
    assert len(payload) == target.nbytes  # the same rows and dtype fill the same range of the pack
    with open(root / target.path, "r+b") as handle:
        handle.seek(target.offset)
        handle.write(payload)
    forged_part = replace(target, sha256=sha256(payload).hexdigest(),
                          logical_sha256=sha256(rows.tobytes()).hexdigest())
    parts = tuple(forged_part if p == target else p for p in manifest.parts)
    stream = sha256()
    for part in sorted((p for p in parts if (p.role, p.group) == (role, group)), key=lambda p: p.frames.start):
        stream.update(_stored_rows(root, part).tobytes())
    streams = tuple(replace(s, sha256=stream.hexdigest()) if (s.role, s.group) == (role, group) else s
                    for s in manifest.streams)
    forged = _resign_manifest(root, replace(manifest, streams=streams, parts=parts))
    assert load_evidence_manifest(root) == forged
    return forged


def _resign_manifest(root, manifest):
    """Recompute inventory digests independently of the writer and its validation."""
    def digest(data):
        return sha256(json.dumps(data, sort_keys=True, allow_nan=False).encode()).hexdigest()

    def public_data(manifest):
        data = asdict(manifest)
        data["binding"] = {key: value for key, value in data["binding"].items()
                           if value or key not in {"profile_population", "radial_population", "displacement_cohorts", "displacement_source_id"}}
        for part in data["parts"]:
            if part["offset"] is None:
                del part["offset"]
        return data

    logical = public_data(manifest)
    receipts = logical.pop("parts")
    del logical["scientific_id"], logical["physical_id"]
    # Packing changed files, not measurements: identities keep the version 2 logical schema.
    scientific_id = digest({**logical, "version": 2})
    forged = replace(manifest, scientific_id=scientific_id,
                     physical_id=digest({"logical": scientific_id, "parts": receipts}))
    (root / "manifest.json").write_text(json.dumps(public_data(forged)))
    return forged


@pytest.mark.parametrize("role", CONTRADICTIONS)
def test_saved_admission_refuses_a_forged_count_above_its_aligned_bound(tmp_path, role):
    fixture, values, column, raised = CONTRADICTIONS[role]
    request, root, manifest = _write(tmp_path, role, fixture, *values())
    verify_evidence(manifest, root)
    group = tuple(s.group for s in manifest.streams if s.role == role)[column]

    def mutate(rows):
        rows["value"][2] = raised  # frame 6, on the stripe starting at 4

    forged = _forge(root, manifest, role, group, STRIPE, mutate)
    # The forged stripe is valid alone: its role's own contract admits it.
    _, batch = iter_evidence(forged, root, replica=forged.replica, key=request.key, window=forged.window,
                             groups=(group,), roles=(role,), budget_bytes=1 << 22)
    assert batch.values[2, 0] == raised
    with pytest.raises(ValueError, match=f"Contradictory evidence: {role} exceeds {BOUND[role]}"):
        verify_evidence(forged, root)


def test_bounded_roles_are_held_one_grid_stripe_at_a_time(tmp_path):
    with pytest.raises(ValueError, match="must all arrive before the next stripe"):
        _write(tmp_path, "interleaved", _occupancy, *_occupancy_values(), order="role")
    assert not (tmp_path / "interleaved").exists()


def _role_major(groups, frames, *, contradiction=False):
    """Two role-major batches over one grid stripe: every group's occupied count, then every population."""
    request = _request("coordination_occupancy", axis_kinds=["residue", "molecular_type"],
                       axis_groups=[[], ["SOL"]])
    identity = "a" * 64
    binding = EvidenceBinding(request.key, identity, identity, identity, True, request.grouping)
    grid = FrameGrid(("apo", "1"), np.arange(frames), np.arange(frames), np.arange(frames) * 2.,
                     np.ones(frames, bool), identity, "source", "trajectory")
    keys = tuple((f"A{i}", "SOL") for i in range(groups))
    state = np.full((frames, groups), OBSERVED, np.uint8)
    population = np.full((frames, groups), 5, np.int64)
    occupied = np.random.default_rng(3).integers(0, 6, (frames, groups))
    if contradiction:
        occupied[frames // 2, -1] = 6  # the last group, the last to meet its bound
    return request, [EvidenceBatch(binding, grid, role, "targets", keys, values, state, state == OBSERVED)
                     for role, values in (("occupied_target_count", occupied), ("target_population", population))]


def test_role_major_publication_holds_no_unmatched_validation_payload(tmp_path):
    """128 groups whose unmatched occupied-count stripes (20 MiB) exceed the 16 MiB admission budget.

    The occupied counts of every group arrive before any population. Only
    each unmatched stripe's staged receipt is kept; the stripe is reread when
    its population arrives. Measured: 0.92 MB retained by the writer between
    the batches (the live grid stripe and per-stream receipts) and a 21.9 MB peak, the
    validation of the caller's own batch; holding the stripes instead
    retained 21.7 MB and peaked at 42.7 MB.
    """
    import gc
    import pathlib
    import tracemalloc

    from mdscope.core.evidence_io import DEFAULT_ADMISSION_BYTES, _row_dtype

    groups, frames = 128, 16384
    unmatched = groups * frames * _row_dtype(np.int64, ()).itemsize
    assert unmatched > DEFAULT_ADMISSION_BYTES
    request, batches = _role_major(groups, frames)
    # A small publication first, so one-time imports and caches made under the writer are not
    # counted as retention by the measured one.
    write_evidence(tmp_path / "warm-up", *reversed(_role_major(2, 64)), encoding="npy")
    # Python 3.11 pathlib interns each path component; resizing the interpreter-wide interned
    # string table is global state whose timing earlier tests decide, not writer retention.
    writer = (tracemalloc.Filter(True, "*/core/evidence_io.py", all_frames=True),
              tracemalloc.Filter(False, pathlib.__file__))
    marks = []

    def feed():
        for batch in batches:
            # The writer's live allocations only: cyclic garbage and other threads' allocations
            # depend on the test run, not on the writer.
            gc.collect()
            marks.append(tracemalloc.take_snapshot().filter_traces(writer))
            yield batch

    tracemalloc.start(64)
    manifest = write_evidence(tmp_path / "generation", feed(), request, encoding="npy")
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    # Between the two role batches the writer keeps receipts and digests, not the payload, and
    # its peak is the validation of the caller's own batch, not that plus the unmatched groups.
    growth = marks[1].compare_to(marks[0], "lineno")
    retained = sum(stat.size_diff for stat in growth)
    assert retained < unmatched / 10, [str(stat) for stat in growth[:5]]
    assert peak < 1.5 * unmatched, peak
    tracemalloc.start()
    verify_evidence(manifest, tmp_path / "generation")
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    # Saved admission decodes at most two role stripes at once, within its declared budget.
    assert peak < DEFAULT_ADMISSION_BYTES, peak

    # A contradiction in the last group to meet its bound is still refused, leaving no generation
    # or writer staging beside the published one.
    request, contradictory = _role_major(groups, frames, contradiction=True)
    destination = tmp_path / "refused"
    with pytest.raises(ValueError, match="Contradictory evidence: occupied_target_count exceeds target_population"):
        write_evidence(destination, contradictory, request, encoding="npy")
    assert sorted(path.name for path in tmp_path.iterdir()) == ["generation", "warm-up"]
    # The destination stays free, so the same publication can be retried from its source.
    assert write_evidence(destination, batches, request, encoding="npy") == manifest
