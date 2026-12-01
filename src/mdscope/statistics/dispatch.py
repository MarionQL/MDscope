"""Replicate-aware MDscope statistics with explicit functional ownership."""

from ..config.mechanisms import mechanism_settings
from importlib import import_module

from ..contracts.statistics import STATISTICS_FAMILIES
from ..core.progress import stage_progress

_ANALYZERS = {
    "time_series": ("time_series", "analyze_time_series"),
    "profiles": ("profiles", "analyze_profiles"),
    "interactions": ("interactions", "analyze_interactions"),
    "solvation_rdfs": ("solvation", "analyze_solvation_rdfs"),
    "diffusion": ("diffusion", "analyze_multi_origin_diffusion"),
    "coupling": ("coupling", "analyze_coupling"),
    "lipid_contacts": ("lipid_contacts", "analyze_lipid_contacts"),
}


def _input_snapshot(root, replicate_paths):
    """Detect concurrent edits during statistics without gating future reads."""
    from pathlib import Path
    root = Path(root)
    records = []
    for relative in replicate_paths:
        rep = root / relative
        # Grouped temporal RMSF also consumes atom membership from raw/.
        for folder in ('raw', 'summary', 'extensions', 'interactions', 'cache', 'profiles'):
            for path in sorted((rep / folder).rglob('*')):
                if path.suffix not in {'.parquet', '.npz', '.npy'} or not path.is_file():
                    continue
                if path.name in {'time_series_statistics.parquet', 'autocorrelation.parquet'}:
                    continue  # statistics outputs, not inputs
                stat = path.stat()
                records.append((str(path.relative_to(root)) if path.is_relative_to(root) else str(path.resolve()), stat.st_size, stat.st_mtime_ns))
    return records


def measurement_definitions(cfg):
    """Persist producer selections using the existing scientific identity owner."""
    from ..config.mechanisms import measurement_identity
    from ..contracts.outputs import MECHANISM_ANALYSES
    return {name: measurement_identity(cfg,name) if name in MECHANISM_ANALYSES else
            {'analysis':spec, 'selections':{k:v for k,v in cfg.get('selections',{}).items() if k != 'mechanisms'}}
            for name,spec in cfg.get('analyses',{}).items()}


def analyze_project(cfg, root, system_repouts, *, output_root=None, synthesize=True):
    import os
    from pathlib import Path
    from time import perf_counter

    from ..config import statistics_family_config
    from ..core.persistence import archive_output, atomic_json
    from ..core.profiling import PhaseProfiler
    profiler = PhaseProfiler.from_environment()
    started_total = perf_counter()
    families = STATISTICS_FAMILIES
    output_root = Path(output_root) if output_root is not None else Path(root)
    dest = output_root / "project_summary/statistics"
    from .dependencies import family_dependencies, reuse_family, output_receipt
    import json
    previous_dir = Path(root) / "project_summary/statistics"
    try:
        previous_complete = json.loads((previous_dir / "manifest.json").read_text()).get('status') == 'complete'
    except (OSError, ValueError, AttributeError):
        previous_complete = False

    if (dest / "manifest.json").exists():
        archive_output(dest / "manifest.json", output_root / ".archives/statistics/manifests",
                       "previous.json")
    manifest = {
        "families": {
            name: ("enabled" if statistics_family_config(cfg, name) is not None
                   and (name != "lipid_contacts" or
                        cfg.get("analyses", {}).get("lipid_contacts", {}).get("enabled", False))
                   else "disabled")
            for name in families
        },
        "replica_population": {system: [rep.name for rep in reps] for system, reps in system_repouts.items()},
        "reuse": {},
        "numerical_provenance": {
            system: {rep.name: json.loads((rep / 'numerical_provenance.json').read_text())
                     if (rep / 'numerical_provenance.json').is_file() else None for rep in reps}
            for system, reps in system_repouts.items()
        },
        "methods": cfg.get("statistics", {}),
        "input_analyses": cfg.get("analyses", {}),
        "input_selections": cfg.get("selections", {}),
        "measurement_definitions": measurement_definitions(cfg),
        "status": "running",
        "replicate_paths": [Path(os.path.relpath(rep, root)).as_posix()
                            for reps in system_repouts.values() for rep in reps],
    }
    verbose = cfg.get("progress", {}).get("enabled", True)
    with stage_progress("Statistics input inventory", enabled=verbose):
        matched = cfg.get("statistics", {}).get("matched_window_ps") is not None
        bounds = None
        if matched:
            manifest["families"]["matched_time_series"] = manifest["families"]["time_series"]
            if manifest["families"]["matched_time_series"] == "enabled":
                from .windows import matched_grid
                grid = matched_grid(cfg, system_repouts)
                bounds = [float(grid[0]), float(grid[-1])]
                manifest["matched_scalar_window_ps"] = bounds
        inputs_before = profiler.call(
            "input_inventory", _input_snapshot, root, manifest["replicate_paths"]
        )
        atomic_json(dest / "manifest.json", manifest)
    # Exploratory correlations are raw within-replica summaries, not a CI family.
    from ..config.validators.statistics import residue_correlations_settings
    correlation_settings = residue_correlations_settings(cfg)
    corr_folder = dest / "residue_correlations"
    if corr_folder.exists():
        archive_output(corr_folder, output_root / ".archives/statistics/residue_correlations",
                       "previous")
    manifest["derived"] = {"residue_correlations": "disabled"}
    if correlation_settings["enabled"]:
        from .residue_correlations import write_raw_residue_correlations
        with stage_progress("Statistics raw residue correlations", enabled=verbose):
            count = profiler.call("residue_correlations", write_raw_residue_correlations,
                                  cfg, output_root, system_repouts)
        manifest["derived"]["residue_correlations"] = "complete"
        manifest["residue_correlation_rows"] = count
    for family in STATISTICS_FAMILIES:
        folder = STATISTICS_FAMILIES[family]
        dependencies = (family_dependencies(cfg, family, system_repouts)
                        if manifest['families'][family] == 'enabled' else None)
        if (manifest["families"][family] == "enabled" and previous_complete
                and reuse_family(previous_dir / folder, dest / folder, dependencies)):
            manifest["reuse"][family] = "reused"
            if family == 'profiles':
                from .residue_response import refresh_residue_response
                refresh_residue_response(dest / folder, cfg, system_repouts)
            continue
        if (dest / folder).exists():
            archive_output(dest / folder, output_root / ".archives/statistics" / folder, "previous")
        if manifest["families"][family] == "disabled":
            if verbose:
                print(f"Statistics {family}: skipped (disabled)", flush=True)
            continue
        with stage_progress(f"Statistics {family}", enabled=verbose):
            module, function = _ANALYZERS[family]
            analyze = getattr(import_module(f".{module}", __package__), function)
            profiler.call(family, analyze, cfg, output_root, system_repouts)
            manifest["reuse"][family] = "computed"
            atomic_json(dest / folder / "dependencies.json", {
                "dependencies": dependencies, "outputs": output_receipt(dest / folder),
            })
    matched_folder = dest / "matched_time_series"
    if matched_folder.exists():
        archive_output(matched_folder, output_root / ".archives/statistics/matched_time_series", "previous")
    if bounds is not None:
        from .time_series import analyze_time_series
        matched_cfg = {**cfg, "statistics": {**cfg["statistics"], "scalar_window_ps": bounds}}
        with stage_progress("Statistics matched_time_series", enabled=verbose):
            profiler.call(
                "matched_time_series", analyze_time_series, matched_cfg, output_root,
                system_repouts, output_name="matched_time_series",
            )
    # Save an equal-replica, descriptive contrast for chemically matched
    # ceramide scaffold populations when that opt-in measurement is present.
    scaffold_folder = dest / "ceramide_scaffold"
    if scaffold_folder.exists():
        archive_output(scaffold_folder, output_root / ".archives/statistics/ceramide_scaffold",
                       "previous")
    manifest.setdefault("derived", {})["ceramide_scaffold"] = "disabled"
    from ..config.mechanisms import mechanism_names, cohort_comparisons_requested
    if "molecular_contacts" in mechanism_names(cfg) and cohort_comparisons_requested(mechanism_settings(cfg, "molecular_contacts")):
        from .ceramide_scaffold import write_scaffold_condition_summary
        with stage_progress("Statistics ceramide scaffold comparisons", enabled=verbose):
            count = profiler.call("ceramide_scaffold",
                                  write_scaffold_condition_summary,
                                  cfg, output_root, system_repouts)
        manifest["derived"]["ceramide_scaffold"] = "complete"
        manifest["ceramide_scaffold_contrast_rows"] = count
    coverage_folder = dest / "coverage"
    if coverage_folder.exists():
        archive_output(coverage_folder, output_root / ".archives/statistics/coverage", "previous")
    from .coverage import write_contrast_coverage
    with stage_progress("Statistics contrast coverage", enabled=verbose):
        profiler.call(
            "contrast_coverage", write_contrast_coverage,
            dest, system_repouts, manifest["families"],
        )
    if cfg.get("statistics", {}).get("enabled", True):
        from .figure_inputs import write_figure_inputs
        manifest["derived"]["figure_inputs"] = profiler.call(
            "figure_inputs", write_figure_inputs, cfg, root, previous_dir, dest,
            system_repouts, previous_complete,
        )
    with stage_progress("Statistics input verification", enabled=verbose):
        if inputs_before != profiler.call(
            "input_verification", _input_snapshot, root, manifest["replicate_paths"]
        ):
            raise RuntimeError('Persisted statistics inputs changed during finalization; retry on stable outputs')
    manifest["status"] = "complete"
    atomic_json(dest / "manifest.json", manifest)
    from .evidence import write_evidence
    try:
        if synthesize:
            write_evidence(dest, cfg)
    except BaseException:
        manifest['status'] = 'failed_evidence'
        atomic_json(dest / 'manifest.json', manifest)
        raise
    if profiler.enabled:
        measured = sum(profiler.seconds.values())
        total = perf_counter() - started_total
        atomic_json(dest / "statistics_phase_profile.json", {
            "elapsed_seconds": total,
            "measured_seconds": measured,
            "other_seconds": max(0.0, total - measured),
            "replicate_count": sum(map(len, system_repouts.values())),
            "family_timings": [
                {"stage": name, "seconds": float(seconds), "calls": profiler.calls[name]}
                for name, seconds in sorted(profiler.seconds.items(),
                                            key=lambda item: -item[1])
            ],
            "note": "Single-run wall timings include NumPy, I/O and processing; "
                    "do not sum nested timers from other project phases.",
        })
