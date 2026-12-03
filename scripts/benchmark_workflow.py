"""Summarize persisted MDscope end-to-end profiling without reading trajectories.

Usage:
  python scripts/benchmark_workflow.py results/my_project
  python scripts/benchmark_workflow.py results/my_project --output benchmark.csv
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def summarize(root):
    root = Path(root)
    rows = []
    for path in sorted(root.glob("*/*/streaming_phase_profile.json")):
        data = json.loads(path.read_text())
        for phase in data.get("timings", []):
            rows.append({"system": path.parent.parent.name,
                         "replicate": path.parent.name,
                         "scope": "streaming_phase",
                         "stage": phase["stage"],
                         "seconds": float(phase["seconds"]),
                         "frames": int(data.get("frames_completed", 0)),
                         "seconds_per_frame": phase.get("seconds_per_frame")})
    for path in sorted(root.glob("*/*/stage_timings.json")):
        data = json.loads(path.read_text())
        for phase in data.get("stages", []):
            rows.append({"system": path.parent.parent.name,
                         "replicate": path.parent.name,
                         "scope": "replicate_stage",
                         "stage": phase["stage"],
                         "seconds": float(phase["seconds"]),
                         "frames": None, "seconds_per_frame": None})
    path = root / "project_summary" / "finalization_timings.json"
    if path.exists():
        data = json.loads(path.read_text())
        for phase in data.get("stages", []):
            rows.append({"system": "project", "replicate": "all",
                         "scope": "finalization",
                         "stage": phase["stage"],
                         "seconds": float(phase["seconds"]),
                         "frames": None, "seconds_per_frame": None})
    path = root / "project_summary/statistics/statistics_phase_profile.json"
    if path.exists():
        for phase in json.loads(path.read_text()).get("family_timings", []):
            rows.append(dict(system="project", replicate="all", scope="statistics_family",
                             stage=phase["stage"], seconds=float(phase["seconds"]),
                             frames=None, seconds_per_frame=None))
    return sorted(rows, key=lambda row: (-row["seconds"], row["scope"], row["stage"]))


def summary_main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    rows = summarize(args.root)
    if not rows:
        parser.error("No profiling JSON found. Set MDSCOPE_PROFILE=1 for replicate jobs.")
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    for scope in ("replicate_stage", "streaming_phase", "finalization", "statistics_family"):
        group = [row for row in rows if row["scope"] == scope]
        if not group:
            continue
        print(f"\\n{scope} — slowest stages")
        for row in group[:20]:
            rate = (f" | {row['seconds_per_frame']:.5f} s/frame"
                    if row["seconds_per_frame"] is not None else "")
            print(f"  {row['system']}/{row['replicate']} "
                  f"{row['stage']}: {row['seconds']:.2f} s{rate}")
    print("\\nScopes overlap: streaming phases are contained within replicate stages. "
          "Do not sum them together or interpret the ranking as CPU profiling.")


# The audit extends this existing profile owner. Production code never imports it.
import hashlib
import math
import os
import platform
import subprocess
import sys
import time

REPO = Path(__file__).resolve().parents[1]
SCHEMA_VERSION = 1


def _median(values):
    # Keep initialization measurement free of benchmark-only NumPy imports.
    ordered = sorted(values)
    midpoint = len(ordered)//2
    return float(ordered[midpoint]) if len(ordered) % 2 else float((ordered[midpoint-1] + ordered[midpoint])/2)


def dependency_identity(environment_text):
    """Code under comparison has its own revision, not a dependency identity."""
    import re
    lines = [line for line in environment_text.splitlines()
             if not re.match(r"(?i)(mdscope(?:==|\s+@)|-e .*#egg=mdscope(?:$|&))", line)]
    return hashlib.sha256(("\n".join(lines) + "\n").encode()).hexdigest()


def digest_files(root, *, numerical=False):
    """Stable input identity / logical table parity; timing manifests are excluded."""
    digest = hashlib.sha256()
    for path in sorted(Path(root).rglob('*')):
        if not path.is_file() or path.suffix not in ({'.parquet'} if numerical else {'.parquet', '.npy', '.npz', '.json', '.yaml'}):
            continue
        relative = path.relative_to(root)
        # Publication metadata includes byte sizes and optional timing JSON;
        # compare scientific tables independently of that changing inventory.
        if numerical and relative.as_posix() == 'project_summary/statistics/output_inventory.parquet':
            continue
        if not numerical and (any(part in {'project_summary', '.archives', '.state', 'figures', 'reports'} for part in relative.parts)
                              or path.name in {'autocorrelation.parquet', 'time_series_statistics.parquet'}):
            continue
        digest.update(str(path.relative_to(root)).encode())
        if numerical:
            import pandas as pd
            table = pd.read_parquet(path)
            digest.update(str(list(table.columns)).encode())
            digest.update(str(list(table.dtypes.astype(str))).encode())
            digest.update(pd.util.hash_pandas_object(table, index=False).values.tobytes())
        else:
            digest.update(path.read_bytes())
    return digest.hexdigest()


def proc_tree(pid):
    """Linux process-tree RSS and I/O snapshot; vanished children may be missed."""
    totals = dict(rss_bytes=0, read_bytes=0, write_bytes=0, rchar=0, wchar=0, threads=0)
    # /proc/<pid>/task/<tid>/children is absent in some containers. PPid is
    # available there and also finds processes launched by worker threads.
    statuses = {}
    for base in Path('/proc').iterdir():
        if not base.name.isdecimal():
            continue
        try:
            statuses[int(base.name)] = dict(line.split(':', 1) for line in (base / 'status').read_text().splitlines())
        except (OSError, ValueError):
            continue
    pending, seen = [pid], set()
    while pending:
        current = pending.pop()
        if current in seen or current not in statuses:
            continue
        seen.add(current)
        status = statuses[current]
        totals['rss_bytes'] += int(status.get('VmRSS', '0 kB').split()[0]) * 1024
        totals['threads'] += int(status.get('Threads', '0'))
        pending.extend(p for p, item in statuses.items() if int(item.get('PPid', '-1')) == current)
        try:
            io = dict(line.split(':', 1) for line in (Path('/proc') / str(current) / 'io').read_text().splitlines())
            for key in ('read_bytes', 'write_bytes', 'rchar', 'wchar'):
                totals[key] += int(io[key])
        except OSError:
            continue
    return totals


def classify(records, *, hotspot_share=.5, retained_bytes=64 * 1024**2,
             cpu_efficiency=.5, minimum_speedup=1.1):
    """Rules describe measurements, never assert an unobserved allocation cause."""
    if not (0 < hotspot_share <= 1 and retained_bytes >= 0 and 0 <= cpu_efficiency <= 1 and minimum_speedup > 0):
        raise ValueError("invalid classification thresholds")
    findings = []
    for index, record in enumerate(records):
        if record.get('status') != 'complete':
            findings.append(dict(run=index, rule='incomplete', observation=record.get('status', 'missing')))
            continue
        wall = record.get('wall_seconds')
        if wall is None or not math.isfinite(wall) or wall <= 0:
            raise ValueError('complete measurements need finite positive wall_seconds')
        for phase in record.get('phases', []):
            share = phase['seconds'] / wall
            if share >= hotspot_share:
                findings.append(dict(run=index, rule='hotspot_share', stage=phase['stage'], value=share))
        memory = record.get('replica_memory', [])
        if len(memory) >= 2:
            growth = memory[-1]['rss_bytes'] - memory[0]['rss_bytes']
            if growth >= retained_bytes:
                findings.append(dict(run=index, rule='resident_growth', value=growth,
                                     limitation='RSS includes allocator caching; not proof of a leak'))
        if record.get('repeated_reads', 0) > 0:
            findings.append(dict(run=index, rule='repeated_saved_reads', value=record['repeated_reads'],
                                 limitation='Repeated paths observed; necessity and byte amplification are unmeasured'))
        cpu = record.get('cpu_seconds')
        allocated = record.get('allocated_cpus')
        if cpu is not None and allocated:
            efficiency = cpu / (wall * allocated)
            if efficiency < cpu_efficiency:
                findings.append(dict(run=index, rule='low_allocated_cpu_efficiency', value=efficiency,
                                     limitation='Does not distinguish serial work, I/O and thread overhead'))
    groups = {}
    for r in records:
        if r.get('status') == 'complete' and not r.get('instrumented'):
            groups.setdefault((r['workload'], r['input_identity'], r['workers']), []).append(r['wall_seconds'])
    for workload, identity, workers in sorted(groups):
        base = groups.get((workload, identity, 1))
        if workers == 1 or not base:
            continue
        speedup = _median(base) / _median(groups[workload, identity, workers])
        findings.append(dict(rule='worker_scaling', workload=workload, workers=workers, value=speedup,
                             recommendation='retain default' if speedup < minimum_speedup else 'validate on production'))
    return sorted(findings, key=lambda x: (x['rule'], x.get('run', -1), x.get('stage', ''), x.get('workers', 0)))


def markdown(report):
    lines = ['# MDscope performance audit', '', f"Revision: `{report['revision']}`; schema {SCHEMA_VERSION}.",
             '', 'Synthetic workloads are software evidence, not production performance claims.' if report.get('synthetic', True) else 'Owner-supplied saved data; execution site and input provenance require separate verification.', '',
             '| Workload | Workers | Instrumented | Repeats | Wall median [min, max] s | Peak tree RSS MiB | CPU median s |',
             '|---|---:|---|---:|---:|---:|---:|']
    groups = {}
    for r in report['runs']:
        if r['status'] == 'complete':
            groups.setdefault((r['workload'], r['workers'], r['instrumented']), []).append(r)
    for (workload, workers, instrumented), runs in sorted(groups.items()):
        wall = [r['wall_seconds'] for r in runs]
        lines.append(f"| {workload} | {workers} | {instrumented} | {len(runs)} | "
                     f"{_median(wall):.3f} [{min(wall):.3f}, {max(wall):.3f}] | "
                     f"{max(r['peak_tree_rss_bytes'] for r in runs)/1024**2:.1f} | "
                     f"{_median([r['cpu_seconds'] for r in runs]):.3f} |")
    lines += ['', '## Deterministic observations', '']
    lines += ['- ' + json.dumps(f, sort_keys=True) for f in report['findings']]
    lines += ['', '## Measurement limits', ''] + ['- ' + x for x in report['limitations']]
    return '\n'.join(lines) + '\n'


def child(args):
    """Fresh process isolates high-water marks and allocator history per repeat."""
    import resource
    sys.path.insert(0, str(REPO))
    from tests.benchmarks.workflow_workloads import run_saved, run_portable, run_reporting

    phases, memory, reads = [], [], []
    allocation_sites = []
    allocated_max = 0
    bootstrap_usage = dict(calls=0, active=0, peak_active=0, thread_cpu_seconds=0.)
    if args.instrument:
        os.environ["MDSCOPE_PROFILE"] = "1"
    if args.instrument and args.workload in {'saved', 'finalization'}:
        import mdscope.statistics.time_series as ts
        from mdscope.statistics import common
        import threading
        import pandas as pd
        lock = threading.Lock()
        reduce_batch = common._reduce_bootstrap_batch
        def measured_batch(*a, **kw):
            started_cpu = time.thread_time()
            with lock:
                bootstrap_usage['calls'] += 1
                bootstrap_usage['active'] += 1
                bootstrap_usage['peak_active'] = max(bootstrap_usage['peak_active'], bootstrap_usage['active'])
            try:
                return reduce_batch(*a, **kw)
            finally:
                with lock:
                    bootstrap_usage['active'] -= 1
                    bootstrap_usage['thread_cpu_seconds'] += time.thread_time() - started_cpu
        common._reduce_bootstrap_batch = measured_batch
        original_read = pd.read_parquet

        def read(path, *a, **kw):
            reads.append(str(path))
            return original_read(path, *a, **kw)
        pd.read_parquet = read
        for name in ('collect_time_series', '_temporal', '_block_bootstrap', 'atomic_parquet', 'atomic_parquet_parts'):
            if not hasattr(ts, name):
                continue
            original = getattr(ts, name)

            def wrapper(*a, _name=name, _fn=original, **kw):
                nonlocal allocated_max, allocation_sites
                if args.allocations and _name in {"atomic_parquet", "collect_time_series"}:
                    import tracemalloc
                    current = tracemalloc.get_traced_memory()[0]
                    if current > allocated_max:
                        allocated_max = current
                        allocation_sites = [str(x) for x in tracemalloc.take_snapshot().statistics("lineno")[:20]]
                start = time.perf_counter()
                result = _fn(*a, **kw)
                phases.append(dict(stage=_name, seconds=time.perf_counter() - start))
                if _name == 'collect_time_series' or (_name.startswith('atomic_parquet') and 'summary' in Path(a[0]).parts):
                    memory.append(dict(stage=_name, replica=str(a[0]), **proc_tree(os.getpid())))
                return result
            setattr(ts, name, wrapper)
    if args.allocations:
        import tracemalloc
        tracemalloc.start(1)
    if args.cprofile:
        import cProfile
        profiler = cProfile.Profile()
        profiler.enable()
    started = time.perf_counter()
    if args.workload == 'saved':
        run_saved(args.source, args.destination, draws=args.draws, seed=args.seed, interactions=args.interactions)
    elif args.workload == 'portable':
        run_portable(args.destination)
    elif args.workload == 'finalization':
        from mdscope.pipeline.runner import finalize_project
        finalize_project(args.config, results_dir=args.destination)
    elif args.workload == 'reporting':
        run_reporting(args.destination)
    elif args.workload == 'initialization':
        import mdscope.cli  # noqa: F401
    elif args.workload == 'command':
        subprocess.run([token.replace('{output}', str(args.destination)) for token in args.command], check=True)
    wall = time.perf_counter() - started
    if args.cprofile:
        profiler.disable()
        profiler.dump_stats(str(args.result.with_suffix('.pstats')))
    usage = resource.getrusage(resource.RUSAGE_SELF)
    descendants = resource.getrusage(resource.RUSAGE_CHILDREN)
    worker_limit = None
    if args.workload in {'saved', 'finalization'}:
        from mdscope.statistics.common import _bootstrap_workers
        worker_limit = _bootstrap_workers()
    result = dict(bootstrap_worker_limit=worker_limit, bootstrap_batch_usage=bootstrap_usage if args.instrument else None, work_seconds=wall, cpu_seconds=usage.ru_utime + usage.ru_stime + descendants.ru_utime + descendants.ru_stime,
                  process_peak_rss_bytes=usage.ru_maxrss * (1024 if sys.platform == 'linux' else 1),
                  replica_memory=memory, io_at_exit=proc_tree(os.getpid()),
                  phases=[dict(stage=name, seconds=sum(p['seconds'] for p in phases if p['stage'] == name))
                          for name in sorted({p['stage'] for p in phases})],
                  saved_reads=len(reads), repeated_reads=len(reads)-len(set(reads)))
    if args.allocations:
        result['python_allocated_peak_bytes'] = tracemalloc.get_traced_memory()[1]
        result['retained_python_allocations'] = allocation_sites
        result['largest_checkpoint_python_bytes'] = allocated_max
    # CPU/RSS above exclude parity hashing. Process-tree samples include hashing;
    # separate the result marker so the parent can stop sampling before it.
    args.result.write_text(json.dumps(result))
    if args.workload in {'saved', 'finalization'} or (args.workload == 'command' and args.destination.exists()):
        result['numerical_digest'] = digest_files(args.destination, numerical=True)
        result['numerical_digest_exclusions'] = ['project_summary/statistics/output_inventory.parquet: publication byte/path metadata includes optional timing profiles']
    args.result.write_text(json.dumps(result))


def audit(args):
    sys.path.insert(0, str(REPO))
    from tests.benchmarks.workflow_workloads import saved_fixture

    if args.audit.exists():
        raise FileExistsError(f'Use a fresh audit directory: {args.audit}')
    args.audit.mkdir(parents=True)
    source = args.saved_results.resolve() if args.saved_results else args.audit / 'inputs'
    if args.saved_results:
        if not source.is_dir() or source == args.audit.resolve() or args.audit.resolve().is_relative_to(source):
            raise ValueError('saved input directory must exist and contain neither audit outputs nor itself')
    else:
        saved_fixture(source, frames=args.frames, replicas=args.replicas, observables=args.observables,
                      interactions=args.interactions, seed=args.seed)
    identity = digest_files(source)
    env = {**os.environ, 'MDSCOPE_PROFILE': '0', 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1',
           'MKL_NUM_THREADS': '1', 'NUMEXPR_NUM_THREADS': '1', 'VECLIB_MAXIMUM_THREADS': '1'}
    import mdscope
    implementation = Path(mdscope.__file__).resolve().parent
    revision = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=implementation, text=True).strip()
    report = dict(schema_version=SCHEMA_VERSION, revision=revision,
                  dirty=bool(subprocess.check_output(['git', 'status', '--porcelain'], cwd=implementation)),
                  harness_revision=subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=REPO, text=True).strip(),
                  harness_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  implementation_path=str(implementation), input_path=str(source),
                  synthetic=not bool(args.saved_results),
                  environment=dict(python=sys.version, platform=platform.platform(), cpu_count=os.cpu_count(),
                                   affinity=sorted(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else None,
                                   native_threads=1),
                  thresholds=dict(hotspot_share=args.hotspot_share, retained_mib=args.retained_mib, cpu_efficiency=args.cpu_efficiency, minimum_speedup=args.minimum_speedup),
                  dimensions={k: getattr(args, k) for k in ('frames', 'replicas', 'observables', 'interactions', 'draws', 'seed')},
                  runs=[], limitations=[
                      'Wall includes fresh interpreter/imports and work, excludes post-work parity hashing (50 ms marker resolution). CPU includes imports/work. Work-only wall is also recorded.',
                      'RSS sampled every 50 ms on Linux across descendants; shared pages may be counted twice and brief peaks missed.',
                      'I/O at exit is process-local; sampled_tree_io_max stores simultaneous descendant-counter maxima, not cumulative tree I/O; exited/brief children can be missed. read_bytes may be zero for page-cache hits; rchar includes cached reads.',
                      'The mdscope implementation entry is excluded from dependency identity because its source revision is compared separately; full pip freeze is retained.',
                      'CPU includes child processes but not unrelated Slurm tasks. Native thread limits are requests, not measured utilization.',
                      'Instrumented timings and tracemalloc runs are separate from uninstrumented timings; phase scopes can overlap.',
                      'Retained RSS cannot distinguish live objects from allocator caching. Synthetic data cannot establish production acceptance.',
                      'Full-resolution 160-frame GROMACS benchmark unavailable; restored release fixtures contain only 41/40 frames.',
                      'Copy volume and I/O amplification causes unavailable without native allocation/syscall instrumentation. Saved-read counters instrument pandas only; Arrow batch joins are not counted.',
                  ])
    environment_text = subprocess.check_output([sys.executable, '-m', 'pip', 'freeze'], text=True)
    (args.audit / 'environment.txt').write_text(environment_text)
    report['environment']['dependencies_sha256'] = dependency_identity(environment_text)
    if args.saved_results:
        from mdscope.config import load_config, iter_replicates
        resolved = load_config(args.config, check_paths=False)
        encoded = json.dumps(resolved, sort_keys=True, default=str)
        (args.audit / 'resolved_config.json').write_text(encoded)
        report['configuration_identity'] = hashlib.sha256(encoded.encode()).hexdigest()
        report['dimensions'] = dict(frames=None, observables=None, interactions=None,
                                    replicas=len(list(iter_replicates(resolved, args.config))),
                                    draws=resolved['statistics']['bootstrap_draws'], seed=resolved['statistics']['seed'])
        report['limitations'].append('Production frame/observable/interaction counts are not inferred from CLI synthetic dimensions; actual configuration is recorded in resolved_config.json.')
    (args.audit / 'harness.patch').write_bytes(subprocess.check_output(['git', 'diff', 'HEAD'], cwd=REPO))
    (args.audit / 'revision.patch').write_bytes(subprocess.check_output(['git', 'diff', 'HEAD'], cwd=implementation))
    for workload in args.workloads:
        for workers in (args.workers if workload in {'saved', 'finalization'} else [1]):
            for repeat in range(args.repeat + int(args.instrument)):
                instrumented = repeat == args.repeat
                label = f'{workload}-w{workers}-r{repeat}'
                result = args.audit / f'{label}.json'
                destination = args.audit / label
                if workload == 'finalization':
                    import shutil
                    shutil.copytree(source, destination, ignore=lambda directory, names:
                                    [n for n in names if n in {'project_summary', '.archives', 'figures', 'reports'}]
                                    if Path(directory).resolve() == source else [])
                    if digest_files(destination) != identity or digest_files(source) != identity:
                        raise RuntimeError('Saved inputs changed during snapshot staging; timing not started')
                cmd = [sys.executable, str(Path(__file__).resolve()), '--child', '--workload', workload,
                       '--source', str(source), '--destination', str(destination), '--result', str(result),
                       '--draws', str(args.draws), '--seed', str(args.seed), '--interactions', str(args.interactions)]
                if args.config:
                    cmd += ['--config', str(args.config.resolve())]
                if instrumented:
                    cmd.append('--instrument')
                    if args.cprofile:
                        cmd.append('--cprofile')
                    if args.allocations:
                        cmd.append('--allocations')
                if workload == 'command':
                    cmd += ['--command', *args.command]
                start = time.perf_counter()
                peak = max_threads = 0
                measured_wall = None
                tree_io_max = dict(read_bytes=0, write_bytes=0, rchar=0, wchar=0)
                with (args.audit / f'{label}.log').open('w') as log:
                    process = subprocess.Popen(cmd, env={**env, 'MDSCOPE_STATS_WORKERS': str(workers)}, stdout=log, stderr=log)
                    while process.poll() is None:
                        if measured_wall is None:
                            if result.exists():
                                measured_wall = time.perf_counter() - start
                            else:
                                sample = proc_tree(process.pid)
                                peak = max(peak, sample['rss_bytes'])
                                max_threads = max(max_threads, sample['threads'])
                                for key in tree_io_max:
                                    tree_io_max[key] = max(tree_io_max[key], sample[key])
                        time.sleep(.05)
                record = json.loads(result.read_text()) if result.exists() else {}
                record.update(workload=workload, workers=workers, instrumented=instrumented,
                              allocated_cpus=int(os.environ.get('SLURM_CPUS_PER_TASK', len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else os.cpu_count() or 1)),
                              wall_seconds=measured_wall or time.perf_counter() - start, peak_tree_rss_bytes=peak,
                              peak_tree_threads=max_threads, sampled_tree_io_max=tree_io_max, input_identity=identity, command=cmd,
                              exit_code=process.returncode, status='complete' if process.returncode == 0 else 'failed',
                              output_bytes=sum(p.stat().st_size for p in destination.rglob('*') if p.is_file()))
                if 'cpu_seconds' in record:
                    record['cpu_hours'] = record['cpu_seconds']/3600
                    record['allocated_cpu_hours'] = record['wall_seconds']*record['allocated_cpus']/3600
                report['runs'].append(record)
                report['findings'] = classify(report['runs'], hotspot_share=args.hotspot_share, retained_bytes=args.retained_mib*1024**2, cpu_efficiency=args.cpu_efficiency, minimum_speedup=args.minimum_speedup)
                (args.audit / 'audit.json').write_text(json.dumps(report, indent=2))
                (args.audit / 'audit.md').write_text(markdown(report))
                print(f"{label}: {record['status']} {record['wall_seconds']:.3f}s {peak/1024**2:.1f} MiB", flush=True)
    failure = None
    if digest_files(source) != identity:
        failure = 'Source inputs changed during audit; results are not matched acceptance'
    digests = {r.get('numerical_digest') for r in report['runs'] if r['workload'] in {'saved', 'finalization'} and r['status'] == 'complete'}
    if len(digests) > 1 or None in digests:
        failure = 'Numerical parity failed across repeats/workers; inspect audit.json'
    if any(r['status'] != 'complete' for r in report['runs']):
        failure = 'One or more workloads failed; inspect retained logs'
    report['acceptance_status'] = 'failed' if failure else 'complete'
    if failure:
        report['findings'].append(dict(rule='acceptance_failure', observation=failure))
    (args.audit / 'audit.json').write_text(json.dumps(report, indent=2))
    (args.audit / 'audit.md').write_text(markdown(report))
    if failure:
        raise RuntimeError(failure)


def compare_reports(paths, output, *, require_parity=False):
    """Compare repeated matched runs; unmatched dimensions report descriptive slopes."""
    reports = [json.loads(path.read_text()) for path in paths]
    for report in reports:
        if report.get('schema_version') != SCHEMA_VERSION:
            raise ValueError('unsupported audit schema')
    records = []
    baseline = reports[0]
    incomplete_groups = False
    for candidate in reports[1:]:
        same_environment = baseline['environment'] == candidate['environment']
        groups = lambda report: {(r['workload'], r['workers']) for r in report['runs'] if r['workload'] in {'saved', 'finalization'}}
        incomplete_groups |= groups(baseline) != groups(candidate)
        for workload, workers in sorted({(r['workload'], r['workers']) for r in baseline['runs'] if r['workload'] in {'saved', 'finalization'}}):
            a = [r for r in baseline['runs'] if r['status'] == 'complete' and not r['instrumented'] and r['workers'] == workers and r['workload'] == workload]
            b = [r for r in candidate['runs'] if r['status'] == 'complete' and not r['instrumented'] and r['workers'] == workers and r['workload'] == workload]
            if not a or not b:
                continue
            config_match = baseline.get('configuration_identity') == candidate.get('configuration_identity')
            if workload == 'finalization' and not baseline.get('configuration_identity'):
                config_match = False
            matched = (a[0]['input_identity'] == b[0]['input_identity']
                       and baseline['dimensions'] == candidate['dimensions'] and config_match)
            parity = {r.get('numerical_digest') for r in a + b}
            entry = dict(workload=workload, baseline=baseline['revision'], candidate=candidate['revision'], workers=workers,
                         same_environment=same_environment, matched_inputs=matched,
                         parity=matched and len(parity) == 1 and None not in parity,
                         repeats=[len(a), len(b)])
            for key in ('wall_seconds', 'cpu_seconds', 'peak_tree_rss_bytes', 'output_bytes'):
                left, right = [r[key] for r in a], [r[key] for r in b]
                entry[key] = dict(baseline_median=float(_median(left)), candidate_median=float(_median(right)),
                                  baseline_range=[min(left), max(left)], candidate_range=[min(right), max(right)])
            entry['interpretation'] = ('matched comparison; workload qualification remains authoritative' if matched and same_environment
                                       else 'unmatched descriptive comparison; no improvement claim')
            if not matched:
                changed = [k for k in baseline['dimensions'] if baseline['dimensions'][k] != candidate['dimensions'][k]]
                if len(changed) == 1:
                    dimension = changed[0]
                    left_dimension, right_dimension = baseline['dimensions'][dimension], candidate['dimensions'][dimension]
                    ratio = right_dimension / left_dimension if left_dimension and right_dimension else 0
                    if ratio > 0 and ratio != 1:
                        entry['scaling'] = dict(dimension=dimension, ratio=ratio, slopes={
                            key: math.log(value['candidate_median']/value['baseline_median']) / math.log(ratio)
                            for key, value in entry.items() if isinstance(value, dict) and 'baseline_median' in value
                            and value['baseline_median'] > 0 and value['candidate_median'] > 0})
            records.append(entry)
    output.write_text(json.dumps(dict(schema_version=SCHEMA_VERSION, comparisons=records), indent=2))
    if require_parity:
        if incomplete_groups or not records or any(not r['matched_inputs'] or not r['same_environment'] or not r['parity']
                              or min(r['repeats']) < 2 for r in records):
            raise RuntimeError('Acceptance requires matched repeated inputs/config/environment and exact cross-revision numerical parity')
        if any(report.get('acceptance_status') != 'complete' for report in reports):
            raise RuntimeError('Acceptance requires completed audit/source-consistency verification')
        if any(r['status'] != 'complete' for report in reports for r in report['runs']):
            raise RuntimeError('Acceptance includes failed/incomplete runs')
    return records


def main():
    if not any(flag in sys.argv for flag in ('--audit', '--child', '--compare')):
        return summary_main()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path)
    parser.add_argument('--compare', nargs='+', type=Path)
    parser.add_argument('--comparison-output', type=Path)
    parser.add_argument('--require-parity', action='store_true')
    parser.add_argument('--child', action='store_true', help=argparse.SUPPRESS)
    parser.add_argument('--workloads', nargs='+', choices=['saved', 'portable', 'initialization', 'reporting', 'finalization', 'command'],
                        default=['initialization', 'portable', 'saved', 'reporting'])
    parser.add_argument('--saved-results', type=Path)
    parser.add_argument('--config', type=Path)
    parser.add_argument('--frames', type=int, default=256)
    parser.add_argument('--replicas', type=int, default=3)
    parser.add_argument('--observables', type=int, default=32)
    parser.add_argument('--interactions', type=int, default=8)
    parser.add_argument('--draws', type=int, default=64)
    parser.add_argument('--seed', type=int, default=2026)
    parser.add_argument('--repeat', type=int, default=3)
    parser.add_argument('--workers', nargs='+', type=int, default=[1])
    parser.add_argument('--instrument', action='store_true')
    parser.add_argument('--allocations', action='store_true')
    parser.add_argument('--cprofile', action='store_true')
    parser.add_argument('--hotspot-share', type=float, default=.5)
    parser.add_argument('--retained-mib', type=float, default=64)
    parser.add_argument('--cpu-efficiency', type=float, default=.5)
    parser.add_argument('--minimum-speedup', type=float, default=1.1)
    for name in ('source', 'destination', 'result'):
        parser.add_argument('--' + name, type=Path, help=argparse.SUPPRESS)
    parser.add_argument('--workload', help=argparse.SUPPRESS)
    parser.add_argument('--command', nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if min(args.frames, args.replicas, args.observables, args.draws, args.repeat, *args.workers) < 1 or args.frames < 2 or args.interactions < 0:
        parser.error('positive dimensions, frames >= 2 and interactions >= 0 required')
    if args.compare:
        if len(args.compare) < 2 or args.comparison_output is None:
            parser.error('--compare needs at least two audits and --comparison-output')
        compare_reports(args.compare, args.comparison_output, require_parity=args.require_parity)
        return
    if not args.child and args.audit is None:
        parser.error('--audit is required')
    if not args.child and ('finalization' in args.workloads) != bool(args.saved_results and args.config):
        parser.error('finalization requires --saved-results and --config, and vice versa')
    if args.saved_results and args.workloads != ['finalization']:
        parser.error('production finalization must run separately from synthetic workloads')
    if 'command' in args.workloads and not args.command:
        parser.error('command workload requires --command (last option)')
    if args.allocations or args.cprofile:
        args.instrument = True
    if args.child:
        child(args)
    else:
        audit(args)


if __name__ == '__main__':
    main()
