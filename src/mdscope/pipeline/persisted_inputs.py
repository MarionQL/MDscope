"""Read-only persisted-input inspection shared by YAML authoring and finalization.

Registry owns artifact paths/schemas. This module owns readiness facts; browsing
requires saved provenance/markers while compatible direct finalization retains
its existing structural validation policy. No topology/trajectory is opened.
"""
import json
from copy import deepcopy
from pathlib import Path
from zipfile import BadZipFile, ZipFile

import numpy as np
import pandas as pd

from ..config import analysis_runs
from ..contracts.outputs import reuse_columns
from ..core.provenance import config_hash
from ..mechanisms.residue_occlusion import (
    FRACTION_COLUMNS,
    IDENTITY_COLUMNS,
    OCCLUSION_FILE,
    WATER_COLUMNS,
)
from ..observables.density_1d import missing_membrane_density_runs
from ..observables.hydration import temporal_hydration_profiles
from ..observables.lipid_enrichment import footprint_pending
from ..registry import (
    artifact_schema,
    core_saved_contracts,
    required_artifacts,
    saved_output_plan,
)


def check_artifact(path: Path, *, verified=None) -> int:
    """Check a required product using its metadata only."""
    stat = path.stat()
    fingerprint = (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
    if verified is not None and verified.get(path) == fingerprint:
        return stat.st_size
    size = stat.st_size
    if not path.is_file() or not size:
        raise ValueError(f"Missing or empty artifact: {path}")
    if path.suffix == ".parquet":
        from pyarrow.parquet import read_metadata
        read_metadata(path)
    elif path.suffix == ".npy":
        np.load(path, allow_pickle=False, mmap_mode="r")
    elif path.suffix == ".npz":
        # ZIP CRC verification streams payload blocks instead of loading a
        # potentially large order-profile array into RAM.
        with ZipFile(path) as archive:
            if not archive.namelist() or archive.testzip() is not None:
                raise ValueError(f"Invalid NPZ payload: {path}")
    elif path.suffix == ".json" and not isinstance(json.loads(path.read_text()), dict):
        raise ValueError(f"Expected a JSON object: {path}")
    after = path.stat()
    if fingerprint != (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns, after.st_ctime_ns):
        raise ValueError(f"Artifact changed during validation: {path}")
    if verified is not None:
        verified[path] = fingerprint
    return size


def validate_analysis_output(entry, cfg, *, verified=None):
    """Check enabled primary/companion products before reuse or finalization."""
    try:
        occlusion = entry.path.parent / OCCLUSION_FILE
        from ..config.mechanisms import mechanism_settings
        from ..contracts.outputs import MECHANISM_ANALYSES
        spec = mechanism_settings(cfg, entry.name) if entry.name in MECHANISM_ANALYSES else cfg["analyses"].get(entry.name, {})
        for path in required_artifacts(entry, cfg):
            check_artifact(path, verified=verified)
            if path.suffix == ".parquet":
                from pyarrow.parquet import read_schema
                expected_columns = reuse_columns(entry, path)
                if expected_columns is not None:
                    missing = set(expected_columns) - set(read_schema(path).names)
                    if missing:
                        raise ValueError(f"{path}: missing columns {sorted(missing)}")
        if entry.name in MECHANISM_ANALYSES:
            audit = json.loads((entry.path.parent / "selection_audit.json").read_text())
            if audit.get("analysis") != entry.name or audit.get("schema_version") != 1 or not isinstance(audit.get("identity"), dict):
                raise ValueError(f"{entry.name}: invalid scientific identity metadata")
            times = pd.read_parquet(entry.path, columns=["time_ps"])["time_ps"].to_numpy(float)
            if not len(times) or not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
                raise ValueError(f"{entry.path}: invalid sampled time grid")
            if entry.name == "local_membrane" and spec.get("residue_surface_sites"):
                from ..mechanisms.geometry import _id
                surface = entry.path.parent / "residue_surface_sites.parquet"
                columns = [f"sdc4_surface_site_{_id(label)}_{suffix}"
                           for label in spec["residue_surface_sites"]
                           for suffix in ("leaflet_height_A", "nearest_lipid_distance_A", "nearest_lipid_atom_index",
                                          "nearest_lipid_molecule_id", "nearest_lipid_species")]
                fields = set(read_schema(surface).names)
                if not {"time_ps", *columns} <= fields:
                    raise ValueError(f"{surface}: missing configured surface-site identity columns")
                sites = pd.read_parquet(surface, columns=["time_ps", *columns])
                if not np.array_equal(sites["time_ps"].to_numpy(float), times):
                    raise ValueError(f"{surface}: surface-site time grid disagrees with primary")
                for column in columns:
                    if column.endswith("nearest_lipid_species"):
                        if sites[column].isna().any() or sites[column].astype(str).str.strip().eq("").any():
                            raise ValueError(f"{surface}: missing nearest-lipid species")
                    elif column.endswith(("nearest_lipid_atom_index", "nearest_lipid_molecule_id", "nearest_lipid_distance_A")):
                        values = pd.to_numeric(sites[column], errors="coerce").to_numpy(float)
                        if not np.isfinite(values).all() or (values < 0).any():
                            raise ValueError(f"{surface}: invalid nearest-lipid identity or distance")
                        if column.endswith(("atom_index", "molecule_id")) and not np.equal(values, np.floor(values)).all():
                            raise ValueError(f"{surface}: noninteger topology identity")
            if entry.name == "residue_environment":
                rows = pd.read_parquet(occlusion, columns=["time_ps", "topology_residue_index"])
                if rows.duplicated().any() or not np.array_equal(np.sort(rows.time_ps.unique()), times):
                    raise ValueError(f"{occlusion}: invalid residue/time identity grid")
                counts = rows.groupby("topology_residue_index", sort=False).size()
                if counts.empty or not counts.eq(len(times)).all():
                    raise ValueError(f"{occlusion}: incomplete residue coverage")
        if entry.name == "membrane_order":
            index = pd.read_parquet(entry.path.parent / "profile_index.parquet")
            for filename in index["file"]:
                path = entry.path.parent / str(filename)
                if path.parent != entry.path.parent:
                    raise ValueError(f"Invalid profile filename: {filename}")
                check_artifact(path, verified=verified)
                with np.load(path, allow_pickle=False) as profile:
                    if not {"time_ps", "values", "positions", "labels"} <= set(profile.files):
                        raise ValueError(f"{path}: missing order-profile arrays")
        if entry.name in {"residue_environment", "molecular_distributions"}:
            if entry.name == "residue_environment":
                columns = set(read_schema(occlusion).names)
                required = {*IDENTITY_COLUMNS, *FRACTION_COLUMNS}
                if spec.get("residue_water_cutoff_A") is not None:
                    required.update(WATER_COLUMNS)
                if not required <= columns:
                    raise ValueError(f"{occlusion}: missing residue occlusion columns")
            if entry.name == "molecular_distributions":
                path = entry.path.parent / "lipid_density_maps.npz"
                with np.load(path, allow_pickle=False) as maps:
                    expected = set(artifact_schema(entry, path)["array_keys"])
                    if not expected <= set(maps.files):
                        raise ValueError(f"{path}: missing density-map arrays {sorted(expected - set(maps.files))}")
                    if entry.name == "molecular_distributions":
                        shape = (len(maps["species"]), len(maps["x_edges_A"])-1, len(maps["y_edges_A"])-1)
                        if (int(maps["nframes"]) != len(times) or maps["counts"].shape != shape
                                or maps["density_per_nm2"].shape != shape or maps["enrichment_fold"].shape != shape
                                or not np.all(np.diff(maps["x_edges_A"]) > 0) or not np.all(np.diff(maps["y_edges_A"]) > 0)):
                            raise ValueError(f"{path}: map shapes or frame coverage disagree")
        if entry.name == "residue_membrane_distance":
            directory = entry.path.parent
            matrix = np.load(entry.path, allow_pickle=False, mmap_mode="r")
            times = np.load(directory / "time_ps.npy", allow_pickle=False)
            from pyarrow.parquet import read_metadata
            residues = read_metadata(directory / "residues.parquet").num_rows
            if (matrix.ndim != 2 or times.ndim != 1 or matrix.shape != (len(times), residues)
                    or not len(times) or not np.isfinite(times).all() or np.any(np.diff(times) <= 0)):
                raise ValueError(f"{directory}: distance matrix/time/residue shape or time-axis mismatch")
    except (OSError, ValueError, KeyError, EOFError, TypeError, IndexError, BadZipFile) as exc:
        raise RuntimeError(
            f"invalid required {entry.name} artifact: {exc}. Existing outputs were preserved; "
            "restore the required product or recompute in a separate output directory."
        ) from exc


def replicate_state_prefix(rep) -> str:
    # Keep the historical replica marker filename. It encodes identity only.
    identity_hash = config_hash({
        "system": rep.system,
        "replicate": rep.label,
    })
    return f"rep-{identity_hash}"


def validate_replica_summary(repout, rep):
    """Validate the common frame-grid and available checkpoint identity facts."""
    timeseries = repout / "summary" / "timeseries.parquet"
    if not timeseries.is_file():
        raise ValueError(f"missing {timeseries}; finish the replica before offline statistics or plotting")
    times = pd.read_parquet(timeseries, columns=["time_ps"])["time_ps"]
    if (times.empty or not np.isfinite(times.to_numpy(dtype=float)).all()
            or not times.is_monotonic_increasing or not times.is_unique):
        raise ValueError(f"invalid time_ps in {timeseries} (empty, nonfinite, duplicated or nonmonotonic)")
    checkpoint = repout / "cache" / "stream_checkpoint.npz"
    if checkpoint.is_file():
        with np.load(checkpoint, allow_pickle=False) as cp:
            if "replicate_identity" in cp and not np.array_equal(
                    cp["replicate_identity"], [rep.system, rep.label]):
                raise ValueError("checkpoint replicate identity mismatch")
            if "processed" in cp:
                count = cp["processed"]
                if count.shape != () or count.dtype.kind not in "iu" or len(times) != int(count):
                    raise ValueError("summary frame count disagrees with checkpoint")
    return times.to_numpy(float)


def validate_saved_analysis(entry, cfg, times):
    """Check registered products and their applicable saved-data prerequisites."""
    core = core_saved_contracts(cfg, entry.name)
    if core:
        for item in core:
            path = entry.path.parent.parent / item["path_within_replica"]
            check_artifact(path)
            table = pd.read_parquet(path, columns=item["columns"])
            if "time_ps" in table:
                selected = table.loc[table["group"] == item["group"]] if item.get("group") is not None else table
                if not np.array_equal(selected["time_ps"].to_numpy(float), times):
                    raise ValueError(f"{path}: time grid or group coverage disagrees with summary")
        validate_additional_products(entry.path.parent.parent, cfg, times, analysis=entry.name)
        return
    validate_analysis_output(entry, cfg)
    from ..contracts.outputs import MECHANISM_ANALYSES
    if entry.name in MECHANISM_ANALYSES:
        from ..config.mechanisms import measurement_identity
        audit = json.loads((entry.path.parent / "selection_audit.json").read_text())
        if audit.get("identity") != measurement_identity(cfg, entry.name):
            raise ValueError(f"{entry.name}: scientific settings changed; rerun this analysis")
    if entry.name in MECHANISM_ANALYSES:
        saved_times = pd.read_parquet(entry.path, columns=["time_ps"])["time_ps"].to_numpy(float)
        if not np.array_equal(saved_times, times):
            raise ValueError(f"{entry.path}: time grid disagrees with summary")
    if entry.name == "lipid_enrichment" and footprint_pending(
            entry.path, cfg["analyses"]["lipid_enrichment"]):
        raise ValueError("lipid footprint settings changed; run MDscope with this config")
    if entry.name == "hydration":
        temporal_hydration_profiles(entry.path.parents[2], cfg, times)


def validate_additional_products(repout, cfg, times, *, analysis=None):
    """Check derived prerequisites not represented by registered primary products."""
    if analysis is None or analysis == "hydration":
        temporal_hydration_profiles(repout, cfg, times)
    if analysis in {None, "density_1d"} and missing_membrane_density_runs(repout, cfg):
        raise ValueError("missing membrane-relative density; run MDscope with this config")
    msd = cfg.get("analyses", {}).get("membrane", {}).get("msd", {})
    if analysis in {None, "membrane"} and msd.get("enabled") and msd.get("multi_origin"):
        for name in ("multi_origin_diffusion.parquet", "multi_origin_msd.parquet"):
            check_artifact(repout / "summary" / name)


def validate_replica_products(cfg, root, replicates):
    # Finalization consumes persisted replica products, not the trajectory.
    # A changed reporting configuration or source revision must not force
    # expensive completed trajectories to be rerun. Validate the actual
    # required input using its persisted structure.
    missing = []
    verbose = cfg.get("progress", {}).get("enabled", True)
    for index, rep in enumerate(replicates, 1):
        if verbose:
            print(f"Validating replica {index}/{len(replicates)} {rep.system}/{rep.label}", flush=True)
        repout = root / rep.system / rep.label
        try:
            times = validate_replica_summary(repout, rep)
            for entry in saved_output_plan(cfg, repout):
                validate_saved_analysis(entry, cfg, times)
            validate_additional_products(repout, cfg, times)
            if requires_temporal_rmsf_statistics(cfg):
                from ..observables.rmsf import temporal_rmsf_readiness
                ready, reason = temporal_rmsf_readiness(repout, times)
                if not ready:
                    raise ValueError(reason)
        except (OSError, ValueError, KeyError, ImportError, EOFError, TypeError, IndexError, BadZipFile, RuntimeError) as exc:
            missing.append(
                f"{rep.system}/{rep.label}: {exc}; invalid persisted inputs under {repout}; "
                "inspect the affected saved artifact before retrying"
            )
    if missing:
        raise RuntimeError(
            "Cannot finalize: required persisted replica data are missing or invalid. "
            "Existing outputs were not replaced. "
            + "; ".join(missing)
        )


def _verified_saved_configuration(current, saved, system, replica, analysis, run_id="default", *, saved_identity=None):
    """Compare source identity and analysis settings, not reporting options."""
    from ..contracts.outputs import MECHANISM_ANALYSES
    from ..config.mechanisms import measurement_identity
    for key in ("trajectory", "time", "selections", "cache"):
        a, b = current.get(key), saved.get(key)
        if key == "trajectory":
            a = {k: v for k, v in (a or {}).items() if k != "chunk_frames"}
            b = {k: v for k, v in (b or {}).items() if k != "chunk_frames"}
        if key == "selections":
            def scientific_selections(value):
                value = deepcopy(value or {})
                if analysis in MECHANISM_ANALYSES:
                    value.pop("mechanisms", None)
                    value.pop("glycans", None)
                value["groups"] = {name: {k: v for k, v in spec.items()
                                          if k not in {"label", "linestyle"}}
                                   for name, spec in value.get("groups", {}).items()}
                return value
            a, b = scientific_selections(a), scientific_selections(b)
        if a != b:
            return False, key + " configuration differs"
    if system not in saved["systems"]:
        return False, "saved condition identity differs"
    if current["systems"][system].get("topology") != saved["systems"][system].get("topology"):
        return False, "topology source differs"
    def by_label(cfg):
        return {str(item.get("label", f"rep{i}")): {k: v for k, v in item.items() if k != "plot_label"}
                for i, item in enumerate(cfg["systems"][system]["replicates"], 1)}
    if replica not in by_label(saved) or by_label(current)[replica] != by_label(saved)[replica]:
        return False, "replicate input identity differs"
    if analysis in {"rmsd", "rmsf"} and (
            current.get("analyses", {}).get("alignment") != saved.get("analyses", {}).get("alignment")):
        return False, "alignment configuration differs"
    if analysis in MECHANISM_ANALYSES:
        if measurement_identity(current, analysis) != (saved_identity if saved_identity is not None else measurement_identity(saved, analysis)):
            return False, "analysis scientific identity differs"
        return True, ""
    active = {r.run_id: r.spec for r in analysis_runs(current, analysis)}
    previous = {r.run_id: r.spec for r in analysis_runs(saved, analysis)}
    if run_id in active:
        # Labels are presentation; compare the actual selected run, not siblings.
        clean = lambda spec: {k: v for k, v in spec.items() if k not in {"label", "enabled"}}
        if run_id not in previous or clean(active[run_id]) != clean(previous[run_id]):
            return False, "analysis settings differ"
    return True, ""


def inspect_results_directory(document, base, results_directory):
    """Read-only inventory of registered per-replica analysis artifacts.

    Registered products require matching saved provenance and a completed stage
    plus shared summary-time/checkpoint and artifact checks. These are readiness
    facts, not evidence of chemical validity or sampling convergence.
    """
    from ..config import iter_replicates, resolve_config
    from ..registry import core_saved_contracts, required_artifacts, saved_output_plan

    root = Path(results_directory).expanduser()
    if not root.is_absolute():
        root = Path(base) / root
    root = root.resolve()
    if not root.is_dir():
        raise ValueError(f"Results directory does not exist: {root}")
    cfg = resolve_config(document, base=Path(base))
    saved = None
    saved_config = root / "resolved_config.yaml"
    if saved_config.is_file():
        import yaml
        try:
            saved = resolve_config(yaml.safe_load(saved_config.read_text()), base=Path(base))
        except (OSError, ValueError, TypeError, KeyError, yaml.YAMLError):
            saved = None
    inventory = []
    for replica in iter_replicates(cfg, Path(base) / "analysis.yaml"):
        replica_root = root / replica.system / replica.label
        try:
            times = validate_replica_summary(replica_root, replica)
            summary_error = None
        except (OSError, ValueError, KeyError, TypeError, EOFError, BadZipFile, RuntimeError) as exc:
            times, summary_error = None, str(exc)
        current_entries = list(saved_output_plan(cfg, replica_root))
        saved_entries = []
        if saved is not None:
            try:
                saved_entries = list(saved_output_plan(saved, replica_root))
            except (KeyError, ValueError, TypeError):
                pass
        entries = {entry.checkpoint_key: (entry, cfg) for entry in current_entries}
        for entry in saved_entries:
            entries.setdefault(entry.checkpoint_key, (entry, saved))
        for entry, source_cfg in entries.values():
            required = required_artifacts(entry, source_cfg)
            present = []
            for path in required:
                try:
                    if path.is_file() and path.stat().st_size > 0:
                        present.append(path)
                except OSError:
                    pass  # An inaccessible product is unavailable, never verified.

            mechanism_audit = None
            verified = False
            reason = "Missing or unreadable saved resolved configuration"
            provenance_unknown = saved is None
            if saved is None and len(present) == len(required):
                try:
                    for path in required:
                        check_artifact(path)
                except (RuntimeError, OSError, ValueError, KeyError, TypeError) as exc:
                    reason, provenance_unknown = str(exc), False
            if saved is not None:
                try:
                    from ..contracts.outputs import MECHANISM_ANALYSES, MECHANISM_OPTIONS
                    mechanism_audit = None
                    if entry.name in MECHANISM_ANALYSES and (entry.path.parent / "selection_audit.json").is_file():
                        audit_data = json.loads((entry.path.parent / "selection_audit.json").read_text())
                        if (not isinstance(audit_data, dict) or not isinstance(audit_data.get("settings"), dict)
                                or not isinstance(audit_data.get("identity"), dict)):
                            raise ValueError("Invalid independent measurement audit")
                        mechanism_audit = audit_data
                    compatible, reason = _verified_saved_configuration(
                        cfg, saved, replica.system, replica.label, entry.name, entry.run_id or "default",
                        saved_identity=mechanism_audit.get("identity") if mechanism_audit else None)
                    if compatible and len(present) == len(required):
                        key = (replicate_state_prefix(replica) + "-" +
                               ("summary" if core_saved_contracts(source_cfg, entry.name)
                                else entry.checkpoint_key))
                        marker = root / ".state" / f"{key}.json"
                        try:
                            completed = json.loads(marker.read_text()).get("status") == "complete"
                        except (OSError, ValueError, AttributeError):
                            completed = False
                        if not completed:
                            reason = "No completed analysis stage marker"
                        else:
                            if summary_error:
                                raise ValueError(summary_error)
                            validate_saved_analysis(entry, cfg if entry.name in MECHANISM_ANALYSES else source_cfg, times)
                            verified = True
                            reason = "Validated stage marker, saved configuration, summary and registered artifacts"
                except (RuntimeError, OSError, ValueError, KeyError, TypeError) as exc:
                    reason = str(exc)
            statistics_ready, statistics_reason = verified, reason
            if verified and entry.name == "rmsf":
                from ..observables.rmsf import temporal_rmsf_readiness
                statistics_ready, statistics_reason = temporal_rmsf_readiness(replica_root, times)
            inventory.append({
                "reason": reason,
                "statistics_ready": statistics_ready,
                "statistics_reason": statistics_reason,
                "summary_valid": summary_error is None,
                "source_spec": deepcopy(
                    {key: value for key, value in mechanism_audit["settings"].items()
                     if key in MECHANISM_OPTIONS[entry.name] or key in {"enabled", "label"}}
                    if mechanism_audit else next(
                        (run.spec for run in analysis_runs(source_cfg, entry.name)
                         if run.run_id == (entry.run_id or "default")),
                        source_cfg["analyses"].get(entry.name, {}))),
                "expected_replicates": [r.label for r in iter_replicates(cfg, Path(base) / "analysis.yaml")
                                        if r.system == replica.system],
                "scheduled": entry.checkpoint_key in {item.checkpoint_key for item in current_entries},
                "analysis": entry.name,
                "run_id": entry.run_id or "default",
                "condition": replica.system,
                "replica": replica.label,
                "present": len(present),
                "required": len(required),
                "status": ("verified_existing" if verified else
                           "unknown" if provenance_unknown and len(present) == len(required) else
                           "incompatible" if len(present) == len(required) else
                           "partial" if present else "missing"),
                "missing": [str(path.relative_to(root)) for path in required
                            if path not in present],
            })
    return inventory




def requires_temporal_rmsf_statistics(cfg):
    """An exact request is stronger than legacy family-wide skip semantics."""
    from ..config import statistics_family_config
    if statistics_family_config(cfg, "profiles") is None:
        return False
    profiles = cfg.get("statistics", {}).get("metric_selection", {}).get("profiles") if isinstance(
        cfg.get("statistics", {}).get("metric_selection"), dict) else None
    return bool(cfg.get("statistics", {}).get("enabled", False) and profiles and
                any(item["profile"] == "rmsf" or item["profile"].startswith("rmsf__group_")
                    for item in profiles))


def unavailable_saved_statistics(cfg, inventory, *, allow_scheduled=True):
    """Exact temporal RMSF needs more persisted inputs than a static raw plot."""
    from ..config import analysis_enabled
    if not requires_temporal_rmsf_statistics(cfg):
        return []
    if allow_scheduled and analysis_enabled(cfg, "rmsf"):
        return []
    from ..config import iter_replicates
    rows = {(row["condition"], row["replica"]): row for row in inventory or []
            if row["analysis"] == "rmsf"}
    for rep in iter_replicates(cfg, Path("analysis.yaml")):
        row = rows.get((rep.system, rep.label))
        if not row or row["status"] != "verified_existing" or not row.get("statistics_ready", False):
            return ["profiles"]
    return []


def configuration_with_saved_sources(cfg, inventory, *, statistics=False):
    """Use fully verified saved-only sources in downstream readers, never scheduling.

    Returns a detached resolved configuration. The user's enable switches and
    saved resolved_config.yaml are preserved; no replicate task runs here.
    """
    from ..config import iter_replicates
    result = deepcopy(cfg)
    replicas = list(iter_replicates(cfg, Path("analysis.yaml")))
    by_key = {(r["analysis"], r["run_id"], r["condition"], r["replica"]): r
              for r in inventory}
    ready = {}
    for analysis, run_id in sorted({(r["analysis"], r["run_id"]) for r in inventory}):
        rows = [by_key.get((analysis, run_id, rep.system, rep.label)) for rep in replicas]
        if rows and all(row and row["status"] == "verified_existing" and "source_spec" in row
                        and (not statistics or row.get("statistics_ready", True))
                        for row in rows):
            ready.setdefault(analysis, {})[run_id] = rows[0]["source_spec"]
    for analysis, runs in ready.items():
        current = result["analyses"].get(analysis, {})
        if not current.get("enabled", False):
            source = deepcopy(next(iter(runs.values())))
            source["enabled"] = True
            if "default" not in runs:
                source["runs"] = deepcopy(runs)
            result["analyses"][analysis] = source
        elif current.get("runs") is not None:
            active_runs = {run.run_id for run in analysis_runs(result, analysis)}
            for name, spec in runs.items():
                if name != "default" and name not in active_runs:
                    # Saved run specs already include their original base values.
                    current["runs"][name] = deepcopy(spec)
    return result


def results_coverage(inventory):
    """Group exact analysis/run/condition/replica identities without collapsing runs."""
    grouped = {}
    expected = {}
    for entry in inventory:
        key = (entry["analysis"], entry["run_id"], entry["condition"])
        grouped.setdefault(key, {})[entry["replica"]] = entry["status"]
        expected.setdefault(key, set()).update(entry.get("expected_replicates", []))
    for key, labels in expected.items():
        for label in labels:
            grouped[key].setdefault(label, "missing")
    return [
        {"analysis": analysis, "run_id": run_id, "condition": condition,
         "replicas": dict(sorted(replicas.items())),
         "verified": sum(v == "verified_existing" for v in replicas.values()),
         "total": len(replicas),
         "status": ("verified_existing" if all(
             v == "verified_existing" for v in replicas.values()) else
             "partial" if any(v == "verified_existing" for v in replicas.values())
             else "unavailable")}
        for (analysis, run_id, condition), replicas in sorted(grouped.items())
    ]


def validate_saved_evidence(manifest, request, root: Path, *, binding=None, dependency_receipts=None,
                            budget_bytes: int | None = None) -> None:
    """Admit only complete evidence for the exact configured and bound request.

    Readers with a known topology/cohort must supply its expected binding.
    Saved-only validation checks the attested binding and every committed part.
    ``budget_bytes`` (default 16 MiB) is checked before any payload is decoded
    against all required roles of one group stripe together. That is a
    conservative bound for joint downstream reduction; admission itself
    decodes one role stripe at a time.
    """
    from ..core.evidence_io import load_evidence_manifest, verify_evidence

    if (request.key != manifest.binding.key
            or request.key.scientific_id != request.scientific_fingerprint()
            or request.coordinate_role != manifest.coordinate_role
            or request.grouping != manifest.binding.grouping_axes
            or tuple(key for key, _ in manifest.dependencies) != request.dependencies):
        raise ValueError("Incompatible evidence request or dependency identity")
    if binding is not None and manifest.binding != binding:
        raise ValueError("Incompatible topology-bound evidence binding")
    if dependency_receipts is not None and dependency_receipts != manifest.dependencies:
        raise ValueError("Incompatible scientific dependency receipts")
    if manifest != load_evidence_manifest(root):
        raise ValueError("Stale or incomplete committed evidence manifest")
    verify_evidence(manifest, root, budget_bytes=budget_bytes)
