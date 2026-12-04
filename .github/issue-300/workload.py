"""#300 lifecycle workload for the existing #338 command harness.

Usage: workload.py OUTPUT MODE [FRAMES] [CHUNK]

MODE is one of
  stream  one primary streaming pass over the synthetic mixed-observer project;
  resume  the same pass interrupted after a partial observer flush (an earlier
          family wrote chunk 2, a later one failed before the commit), then resumed;
  replay  a completed replica with three outputs from three families deleted,
          recovered by the runner's missing-only replay;
  canonical, canonical_resume (candidate only)
          the stream mode plus one canonical APL observer, supplied as a
          stand-in mdscope.analyses.membrane module with the accepted #359 APL
          request and binding, committing per-chunk evidence parts; the resume
          variant crashes after chunk 2's evidence is published and before its
          checkpoint moves, then resumes.

The fixture is tests/validation_fixture.make_project with its trajectory
extended to FRAMES frames (bounded periodic motion). Products are digested
byte-for-byte, excluding timing/profile diagnostics and provenance, so the
summarizer can check parity across modes and revisions. Times are in-process
perf_counter around the measured call only.
"""
from hashlib import sha256
import json
import os
from pathlib import Path
import sys
from time import perf_counter

# The fixture always comes from the candidate checkout; mdscope from PYTHONPATH.
REPO = Path(os.environ.get("FIXTURE_REPO", Path.cwd())).resolve()
sys.path.insert(0, str(REPO / "tests"))
sys.path.insert(0, str(REPO))

import MDAnalysis as mda  # noqa: E402
from validation_fixture import make_project  # noqa: E402

from mdscope.pipeline import fused_all, runner, streaming  # noqa: E402
from mdscope.registry import fused_output  # noqa: E402

root = Path(sys.argv[1])
mode = sys.argv[2]
frames = int(sys.argv[3]) if len(sys.argv) > 3 else 240
chunk = int(sys.argv[4]) if len(sys.argv) > 4 else 40
if mode not in {"stream", "resume", "replay", "canonical", "canonical_resume"}:
    raise SystemExit(f"Unknown mode {mode}")

project = root / "project"
project.mkdir(parents=True)
rep, cfg = make_project(project, chunk)
u = mda.Universe(str(rep.topology))
initial = u.atoms.positions.copy()
with mda.Writer(str(rep.trajectory), n_atoms=len(u.atoms)) as writer:
    for i in range(frames):
        xyz = initial.copy()
        xyz[:12, 0] += .03 * (i % 16)
        u.atoms.positions = xyz
        writer.write(u.atoms)
cfg["trajectory"].update(start=0, stop=None, stride=1, chunk_frames=chunk)
cfg["progress"]["enabled"] = False
results = root / "results"
repout = results / rep.system / rep.label


def products():
    return {p.relative_to(repout).as_posix(): sha256(p.read_bytes()).hexdigest()
            for p in sorted(repout.rglob("*")) if p.is_file()
            and not {"cache", "raw", "evidence"} & set(p.relative_to(repout).parts)
            and not p.name.endswith(("timings.json", "phase_profile.json", "numerical_provenance.json", "run_metadata.json"))}


decoded, opened = [], []
universe, track = fused_all.mda.Universe, fused_all.track


def counting_universe(*args, **kwargs):
    opened.append(args)
    return universe(*args, **kwargs)


def counting_track(sequence, *args, **kwargs):
    for ts in track(sequence, *args, **kwargs):
        decoded.append(int(ts.frame))
        yield ts


def install_canonical_apl():
    """The first canonical observer, entering only through its scientific family module."""
    import types

    import numpy as np

    from mdscope.config.runs import measurement_requests
    from mdscope.contracts.outputs import EvidenceBatch, EvidenceBinding, FrameGrid

    request, = measurement_requests({"analyses": {"membrane": {
        "enabled": True, "headgroup_selection": "name P"}}})
    binding = EvidenceBinding(request.key, "a" * 64, "b" * 64, "c" * 64, True, request.grouping)

    class LeafletAPL:
        def __init__(self, requests, universe):
            self.rows = []

        def update(self, ts, frame_index):
            xyz = ts.positions
            self.rows.append((frame_index, ts.frame, ts.time, float(np.ptp(xyz[:, 0]) * np.ptp(xyz[:, 1]))))

        def flush(self, part):
            frames, source, times, area = map(np.asarray, zip(*self.rows))
            self.rows = []
            n = len(frames)
            grid = FrameGrid(("synthetic-project", "condition", "replica"), frames.astype(np.int64),
                             source.astype(np.int64), times.astype(float), np.ones(n, bool), "d" * 64,
                             "source", "orthorhombic")
            support = np.zeros((n, 1), "u1"), np.ones((n, 1), bool)
            return (EvidenceBatch(binding, grid, "projected_area", "Å²", (("lower",),),
                                  area.reshape(n, 1), *support),
                    EvidenceBatch(binding, grid, "eligible_lipid_count", "lipids", (("lower",),),
                                  np.full((n, 1), 64, np.int64), *support))

        def prune_from(self, next_part):
            raise AssertionError("the primary stream recovers centrally")

        def finalize(self):
            return {}

    module = types.ModuleType("mdscope.analyses.membrane")
    module.observers = lambda requests, universe: (LeafletAPL(requests, universe),)
    sys.modules[module.__name__] = module
    streaming.measurement_requests = lambda cfg: (request,)


def evidence():
    import numpy as np
    with np.load(repout / "cache/stream_checkpoint.npz") as cp:
        inventory = json.loads(str(cp["evidence_inventory"].item()))
    files = [p for p in (repout / "evidence").rglob("*") if p.is_file()]
    return dict(evidence_parts=len(inventory), evidence_files=len(files),
                evidence_bytes=sum(p.stat().st_size for p in files),
                evidence_digest=sha256(json.dumps(inventory, sort_keys=True).encode()).hexdigest())


result = dict(mode=mode, frames=frames, chunk=chunk)
if mode.startswith("canonical"):
    install_canonical_apl()
if mode == "canonical":
    start = perf_counter()
    streaming.run_streaming_pass(rep, cfg, results)
    result["seconds"] = perf_counter() - start
    result["stream_products"] = products()
    result.update(evidence())
elif mode == "canonical_resume":
    import numpy as np
    savez, commits = streaming.np.savez_compressed, []

    def crash_third_commit(path, **payload):
        if str(path).endswith("stream_checkpoint.tmp.npz"):
            commits.append(path)
        if len(commits) == 3 and str(path).endswith("stream_checkpoint.tmp.npz"):
            raise RuntimeError("injected crash after evidence, before checkpoint")
        return savez(path, **payload)

    streaming.np.savez_compressed = crash_third_commit
    start = perf_counter()
    try:
        streaming.run_streaming_pass(rep, cfg, results)
        raise SystemExit("injected failure did not occur")
    except RuntimeError as exc:
        if "injected crash" not in str(exc):
            raise
    interrupted = perf_counter() - start
    streaming.np.savez_compressed = savez
    with np.load(repout / "cache/stream_checkpoint.npz") as cp:
        result["committed_after_crash"] = [int(cp["processed"]), int(cp["next_part"])]
    result["uncommitted_evidence_on_disk"] = (repout / "evidence/parts/area_per_lipid/default/part-000002").is_dir()
    start = perf_counter()
    streaming.run_streaming_pass(rep, cfg, results)
    result["interrupted_seconds"] = interrupted
    result["resume_seconds"] = perf_counter() - start
    result["seconds"] = interrupted + result["resume_seconds"]
    result["stream_products"] = products()
    result.update(evidence())
elif mode == "stream":
    start = perf_counter()
    streaming.run_streaming_pass(rep, cfg, results)
    result["seconds"] = perf_counter() - start
    result["stream_products"] = products()
elif mode == "resume":
    flush = fused_all.FusedDistances.flush

    def failing(self, part):
        if part == 2:
            raise RuntimeError("injected partial flush")
        return flush(self, part)

    fused_all.FusedDistances.flush = failing
    start = perf_counter()
    try:
        streaming.run_streaming_pass(rep, cfg, results)
        raise SystemExit("injected failure did not occur")
    except RuntimeError as exc:
        if "injected partial flush" not in str(exc):
            raise
    interrupted = perf_counter() - start
    fused_all.FusedDistances.flush = flush
    import numpy as np
    with np.load(repout / "cache/stream_checkpoint.npz") as cp:
        result["committed_after_crash"] = [int(cp["processed"]), int(cp["next_part"])]
    start = perf_counter()
    streaming.run_streaming_pass(rep, cfg, results)
    result["interrupted_seconds"] = interrupted
    result["resume_seconds"] = perf_counter() - start
    result["seconds"] = interrupted + result["resume_seconds"]
    result["stream_products"] = products()
else:
    state = runner.RunState(results)
    runner.run_replicate(rep, cfg, results, state)
    complete = products()
    targets = (fused_output(repout, "bilayer_normal"), fused_output(repout, "solvation"),
               fused_output(repout, "residue_membrane_distance", run_id="B"))
    prefix = runner._replicate_state_prefix(rep)
    for entry in targets:
        entry.path.unlink()
        state.marker(prefix + "-" + entry.checkpoint_key).unlink()
    fused_all.mda.Universe, fused_all.track = counting_universe, counting_track
    start = perf_counter()
    runner.run_replicate(rep, cfg, results, state)
    result["seconds"] = perf_counter() - start
    after = products()
    result["replay_restored_products"] = after == complete
    result["replay_products"] = after
    result["reader_opens"] = len(opened)
    result["frames_decoded"] = len(decoded)
    result["unique_frames_decoded"] = len(set(decoded))
    result["staging_left"] = sorted(p.name for p in repout.glob(".fused-only-*"))
    # A second run is a completed cache hit: it must open no reader.
    opened.clear()
    decoded.clear()
    runner.run_replicate(rep, cfg, results, state)
    result["noop_reader_opens"] = len(opened)
    result["noop_frames_decoded"] = len(decoded)
result["products_digest"] = sha256(json.dumps(
    result.get("stream_products") or result.get("replay_products"), sort_keys=True).encode()).hexdigest()
rep.trajectory.unlink()
(root / "result.json").write_text(json.dumps(result, indent=1))
print(json.dumps({key: value for key, value in result.items() if not key.endswith("products")}))
