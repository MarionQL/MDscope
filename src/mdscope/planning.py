"""Read-only, conservative inventory of configured MDscope work.

The artifact inventory reuses registry.analysis_output_plan and
registry.required_artifacts.  Entries not registered there are explicitly
reported as *unmapped*, rather than guessed from file naming conventions.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from .config import (
    GROUP_ANALYSES,
    analysis_runs,
    iter_replicates,
    project_root,
    statistics_family_config,
)
from .contracts.state_feature_spec import SDC4_FEATURES
from .contracts.statistics import (
    ESTIMATOR_FLAGS,
    STATISTICS_CANDIDATES,
    STATISTICS_FAMILIES,
    STATISTICS_METRIC_CONTRACTS,
)
from .core.glycans import glycan_definition
from .registry import (
    analysis_output_plan,
    artifact_schema,
    configured_profile_variables,
    density_output_contracts,
    required_artifacts,
    scalar_contracts,
    state_feature_catalog,
    structural_profile_contracts,
)

# Interpretation of coordinates, not a claim about PBC or bulk density.
# See docs/MEASUREMENTS.md for the actual estimator contracts.
FITTED_ANALYSES = frozenset({"rmsd", "rmsf"})
SAVED_DATA_ANALYSES = frozenset({"shared_states", "coupling_screen"})
CONTROL_ANALYSES = frozenset({"alignment", "lifetimes"})


# Per-analysis semantics describe *eligibility*, never promise supported CIs.
# Output file names and companions remain owned by registry.py.
ANALYSIS_METADATA = {
    "alignment": ("Coordinate alignment control", (), ()),
    "rmsd": ("Fitted-structure displacement", ("time_series",), ("time_series",)),
    "rmsf": ("Fitted-structure atom/residue fluctuation", ("profiles",), ("profiles",)),
    "radius_of_gyration": ("Structure radius of gyration", ("time_series",), ("time_series",)),
    "density_1d": ("Selected-atom density along one axis", ("profiles",), ("profiles",)),
    "membrane": ("Bilayer area, thickness and lipid MSD", ("time_series", "diffusion"), ("time_series", "diffusion")),
    "membrane_order": ("Lipid-tail C-H orientational order", ("profiles", "time_series"), ("profiles",)),
    "residue_membrane_distance": ("Residue-to-membrane minimum distance", ("profiles",), ("profiles",)),
    "dssp": ("Per-residue secondary structure", ("profiles",), ("profiles",)),
    "sasa": ("Surface accessibility with explicit occluders", ("profiles",), ("profiles",)),
    "salt_bridges": ("Protein salt-bridge contact events", ("interactions",), ("interactions",)),
    "hydrogen_bonds": ("Hydrogen-bond contact events", ("interactions",), ("interactions",)),
    "ligand_contacts": ("Ligand–protein contact events", ("interactions",), ("interactions",)),
    "lipid_hydrogen_bonds": ("Lipid-associated hydrogen-bond events", ("interactions",), ("interactions",)),
    "lifetimes": ("Contact persistence postprocessing", ("interactions",), ("interactions",)),
    "bilayer_normal": ("Local lipid normal orientations", ("time_series",), ("time_series",)),
    "lipid_enrichment": ("Protein footprint / leaflet lipid enrichment", ("time_series",), ("lipid_enrichment",)),
    "lipid_contacts": ("Per-molecule lipid neighborhood contacts", ("time_series", "lipid_contacts"), ("lipid_contacts",)),
    "local_environment": ("Protein–lipid/glycan neighborhood observables", ("time_series",), ("time_series",)),
    "coupling_screen": ("Saved-feature coupling diagnostics", ("coupling",), ()),
    "potassium_bridge_audit": ("SDC4 acidic-patch–potassium–HS audit", (), ()),
    "solvation": ("Site-resolved water and ion coordination", ("solvation_rdfs", "time_series"), ("solvation",)),
    "hydration": ("Unique-water hydration per sugar/residue/group", ("profiles", "time_series"), ("profiles",)),
    "shared_states": ("Replicate-balanced shared-state inference", (), ("shared_states",)),
}
from .contracts.outputs import MECHANISM_ANALYSES
from .config.mechanisms import mechanism_settings
ANALYSIS_METADATA.update({name: (name.replace("_", " ").capitalize(),
                                  ("time_series", "profiles"), ("sdc4",))
                          for name in MECHANISM_ANALYSES})
REQUIRED_TOPOLOGY = {
    "rmsd": ("alignment atom set",),
    "rmsf": ("alignment atom set",),
    "membrane": ("lipid headgroup selection and valid box",),
    "membrane_order": ("lipid-tail carbon chains and C-H sites; bonds verify tail naming where available",),
    "sasa": ("target/occluder atoms and radii; optional FreeSASA backend",),
    "solvation": ("target chemical sites and water/ion identities",),
    "hydration": ("water oxygens, target identities; topology bonds, glycan residues and "
                  "attachment atoms for linear glycan chains",),
    "residue_membrane_distance": ("query residues and membrane atom selection",),
    "bilayer_normal": ("lipid anchor selections and sufficient neighbors",),
    "lipid_enrichment": ("footprint and lipid anchor selections",),
    "hydrogen_bonds": ("donor/hydrogen/acceptor topology chemistry",),
    "lipid_hydrogen_bonds": ("lipid molecules and H-bond donor chemistry",),
}




def _format(path: str) -> str:
    """Identify the *storage container*, not an invented column schema."""
    return {
        ".parquet": "Parquet",
        ".json": "JSON",
        ".npz": "NumPy NPZ",
        ".npy": "NumPy NPY",
    }.get(Path(path).suffix.lower(), "other")


def _relative(path: Path, root: Path) -> str:
    return path.relative_to(root).as_posix()


def _selection_inputs(spec: dict) -> dict[str, Any]:
    """Expose user selections without reinterpreting MDAnalysis expressions."""
    fields = (
        "selection", "target_selection", "occluder_selection",
        "membrane_selection", "membrane_center_selection",
        "headgroup_selection", "lipid_selection", "protein_selection",
        "water_selection", "water_oxygen_selection", "ligand_selection",
        "alignment_selection", "features",
    )
    result = {name: spec[name] for name in fields if spec.get(name) is not None}
    for name in (
        "selections", "species_selections", "targets", "tm_chains",
        "ectodomains", "hs_chains", "lipid_anchors",
        "ion_selections", "motifs",
    ):
        if spec.get(name):
            result[name] = spec[name]
    return result


def _source(name: str, cfg: dict) -> str:
    if name in FITTED_ANALYSES:
        # RMSD/RMSF use the source-frame features when structural fitting is
        # disabled. Calling them "fitted" in the plan would misstate provenance.
        return ("fitted" if cfg["analyses"]["alignment"].get("enabled", True)
                else "source")
    if name in SAVED_DATA_ANALYSES:
        return "saved_replica_products"
    if name in CONTROL_ANALYSES:
        return "control"
    if name == "membrane" and cfg["analyses"]["membrane"].get("msd", {}).get("multi_origin"):
        return "source_or_separately_synchronized_msd_source"
    return "source"


def _inference_design(cfg, reps):
    """Schema-only permutation resolution based on configured replicate labels."""
    from collections import Counter

    from .statistics.permutation_resolution import permutation_floor
    counts = Counter(rep.system for rep in reps)
    labels = {}
    for rep in reps:
        labels.setdefault(rep.system, set()).add(rep.label)
    tests = cfg.get("statistics", {}).get("hypothesis_tests", {}) or {}
    design = tests.get("design", "independent")
    pairs = []
    for index, left in enumerate(counts):
        for right in list(counts)[index + 1:]:
            n = len(labels[left] & labels[right]) if design == "paired" else None
            value, kind = permutation_floor(counts[left], counts[right], n_matched=n, tests=tests)
            pairs.append({
                "system_1": left, "system_2": right,
                "n_replicates_system_1": counts[left],
                "n_replicates_system_2": counts[right],
                "n_matched_pairs": n,
                "resolution_kind": "monte_carlo" if kind == "monte_carlo_resolution" else kind,
                "min_attainable_p": value if kind == "exact" else None,
                "monte_carlo_resolution": value if kind == "monte_carlo_resolution" else None,
            })
    return {"design": design, "comparisons": pairs}


def build_plan(cfg: dict, config_path: str | Path, *,
               validation_mode: str = "schema_only",
               topology_counts: dict | None = None) -> dict[str, Any]:
    """Describe enabled work using real registered primary/companion outputs.

    No disk access and no trajectory or bootstrap computations occur here.
    Topology counts, when supplied, must come from genuine topology preflight.
    """
    from .config.runs import structural_selection_requirements
    config_path = Path(config_path).resolve()
    reps = list(iter_replicates(cfg, config_path))
    template_root = Path("__replica__")
    entries = analysis_output_plan(cfg, template_root)

    outputs = []
    registered_by_name: dict[str, list[str]] = {}
    for entry in entries:
        required = required_artifacts(entry, cfg)
        relative_paths = [_relative(Path(p), template_root) for p in required]
        registered_by_name.setdefault(entry.name, []).extend(relative_paths)
        for index, path in enumerate(relative_paths):
            outputs.append({
                "analysis": entry.name,
                "run_id": entry.run_id or "default",
                "path_within_replica": path,
                "format": _format(path),
                "role": "primary" if index == 0 else "required_companion",
                "status": "registered_required",
                **artifact_schema(entry, Path(path)),
                "rows": None,  # No trajectory sampling has been inspected.
            })

    selected = []
    state_sources = state_feature_catalog(cfg)["sources"]
    order_spec = cfg["analyses"]["membrane_order"]
    for name in cfg["analyses"]:
        for run in analysis_runs(cfg, name):
            status = ("registered" if name in registered_by_name
                      else "saved_data_stage" if name in SAVED_DATA_ANALYSES
                      else "control" if name in CONTROL_ANALYSES
                      else "primary_artifact_not_registered")
            meta = ANALYSIS_METADATA.get(name)
            candidate_statistics = meta[1] if meta else ()
            candidate_figures = meta[2] if meta else ()
            selected.append({
                "id": f"{name}:{run.run_id}",
                "analysis": name,
                "run_id": run.run_id,
                "label": run.label,
                "purpose": meta[0] if meta else "Not cataloged",
                "coordinate_source": _source(name, cfg),
                "selection_inputs": _selection_inputs(mechanism_settings(cfg, name) if name in MECHANISM_ANALYSES else run.spec),
                **({"effective_settings": mechanism_settings(cfg, name)} if name in MECHANISM_ANALYSES else {}),
                **({"state_model_inputs": {
                    "preset": run.spec.get("preset", "sdc4"),
                    "features": (run.spec.get("features") if run.spec.get("features") is not None else SDC4_FEATURES),
                    "feature_sources": run.spec.get("feature_sources", {}),
                    "source_prerequisites": {
                        alias: state_sources[source["source"]]
                        for alias, source in run.spec.get("feature_sources", {}).items()},
                    "alignment": run.spec.get("alignment", "exact"),
                    "scaling": run.spec.get("scaling", "standardize"),
                }} if name == "shared_states" else {}),
                **({"glycan_definitions": {
                    glycan: glycan_definition(cfg["selections"]["glycans"], glycan)
                    for glycan in run.spec.get("glycans") or []}}
                   if name == "hydration" else {}),
                # Effective naming shared by membrane_order and SDC4 local order.
                **({"tail_naming": {
                    "tail_preset": order_spec.get("tail_preset"), "tails": order_spec["tails"],
                    "lipid_overrides": order_spec.get("lipid_overrides") or {}}}
                   if name == "membrane_order" or (
                       name == "local_membrane" and (run.spec.get("local_order") or {}).get("enabled"))
                   else {}),
                "required_topology": list(REQUIRED_TOPOLOGY.get(name, ())),
                "topology_requirements_status": ("partial_contract" if name in REQUIRED_TOPOLOGY
                                                 else "not_registered"),
                "statistics_eligibility": [
                    {"family": family,
                     "status": ("enabled_conditional" if statistics_family_config(cfg, family)
                                is not None else "disabled")}
                    for family in candidate_statistics
                ],
                "plot_family_eligibility": [
                    {"family": family,
                     "status": "conditional_on_saved_data"}
                    for family in candidate_figures
                ],
                "artifact_catalog_status": status,
                "descriptive_figures": analysis_figure_candidates(cfg, name),
            })

    # Hydration can be implicitly scheduled by enabled SDC4 sugar-water metrics.
    if "hydration" in registered_by_name and not any(
            item["analysis"] == "hydration" for item in selected):
        meta = ANALYSIS_METADATA["hydration"]
        selected.append({
            "id": "hydration:default",
            "analysis": "hydration", "run_id": "default",
            "label": "Hydration (required by SDC4)",
            "purpose": meta[0],
            "coordinate_source": "source",
            "selection_inputs": {},
            "required_topology": list(REQUIRED_TOPOLOGY["hydration"]),
            "topology_requirements_status": "partial_contract",
            "statistics_eligibility": [
                {"family": family,
                 "status": ("enabled_conditional" if statistics_family_config(cfg, family)
                            is not None else "disabled")}
                for family in meta[1]
            ],
            "plot_family_eligibility": [
                {"family": family,
                 "status": "conditional_on_saved_data"}
                for family in meta[2]
            ],
            "artifact_catalog_status": "registered_implicit",
            "descriptive_figures": analysis_figure_candidates(cfg, "hydration"),
        })

    from .contracts.statistics import statistics_output_contract
    project_statistics = []
    for family in STATISTICS_FAMILIES:
        project_statistics.append({
            "family": family,
            "status": ("enabled_conditional" if statistics_family_config(cfg, family) is not None
                       else "disabled"),
            "output_directory": f"project_summary/statistics/{STATISTICS_FAMILIES[family]}/",
            "files": [f"project_summary/statistics/{STATISTICS_FAMILIES[family]}/{file}"
                      for file in STATISTICS_CANDIDATES[family]],
            "files_status": "conditional_candidates_from_statistics_writers",
            "independent_condition_units": "simulation_replicates",
            "candidate_source_runs": [
                {
                    "analysis": item["analysis"],
                    "run_id": item["run_id"],
                    "selection_inputs": item["selection_inputs"],
                    "status": "candidate; exact metric identity requires saved data",
                }
                for item in selected
                if family in (ANALYSIS_METADATA.get(item["analysis"], ("", (), ()))[1])
            ],
            "output_schema": statistics_output_contract(family),
            "metric_contract": {
                "identity_fields": STATISTICS_METRIC_CONTRACTS[family][0],
                "row_grain": STATISTICS_METRIC_CONTRACTS[family][1],
                "supported_estimators": STATISTICS_METRIC_CONTRACTS[family][2],
                "figure_id_patterns": STATISTICS_METRIC_CONTRACTS[family][3],
                "figure_ids_status": "conditional; exact dynamic IDs require saved data",
                "output_columns_status": "identity fields only; complete writer schema not catalogued",
                "raw_analysis_independent": True,
                "figure_selection_independent": True,
                "descriptive_selection": "included_identity",
                "inferential_selection": "per_entry_inference_boolean_default_true",
                "independent_estimator_toggles": sorted(ESTIMATOR_FLAGS[family]),
                "estimator_flag_default": "inference:true (legacy); specific flags override",
                "unsupported_estimator_policy": "reject_before_execution",
                "unavailable_estimate_policy": "nullable_ci_p_and_q_not_fabricated",
                "eligibility_requirements": {
                    "replicate_independence": "simulation_replicates",
                    "temporal": ("correlated_frames; full_grid_and_valid_blocks_required"
                                 if family in {"time_series", "profiles", "interactions"}
                                 else "not_a_framewise_bootstrap"),
                    "between_condition_ci": (
                        "complete_eligible_replicates; paired/unpaired design honored"
                    ),
                    "dynamic_ids": "requires_saved_data; schema_only_candidates",
                },
                "configured_statistical_figure_ids": [
                    identifier for identifier in (cfg.get("plots", {}).get("include") or [])
                    if identifier.split(":", 1)[0] == (
                        "solvation" if family == "solvation_rdfs" else family
                    )
                ],
            },
            "metric_selection": (
                cfg.get("statistics", {}).get("metric_selection", {}).get(family)
                if family in {"time_series", "interactions", "profiles",
                               "solvation_rdfs", "diffusion", "coupling"} and
                cfg.get("statistics", {}).get("metric_selection") is not None
                else None
            ),
            "metric_identity": (
                ["group", "metric"] if family == "time_series"
                else ["kind", "interaction", "metric"] if family == "interactions"
                else ["profile"] if family == "profiles"
                else ["solvent", "target_class", "site_class"] if family == "solvation_rdfs"
                else ["metric"] if family == "diffusion"
                else ["mechanism"] if family == "coupling"
                else None
            ),
            "metric_identity_status": (
                "saved_data_dependent; no dynamic identities invented"
                if family in {"time_series", "interactions", "profiles",
                               "solvation_rdfs", "diffusion", "coupling"}
                else "not_yet_registered"
            ),
        })
    if (cfg.get("statistics", {}).get("matched_window_ps") is not None and
            statistics_family_config(cfg, "time_series") is not None):
        project_statistics.append({
            "family": "matched_time_series",
            "status": "enabled_conditional",
            "output_directory": "project_summary/statistics/matched_time_series/",
            "files": None,
            "files_status": "depends_on_common_matched_window",
            "independent_condition_units": "simulation_replicates",
        })

    from .reporting.production import publication_plan
    reporting = publication_plan(cfg)
    reporting["catalog"] = [
        dict(item, selected=item["id"] in reporting["figure_ids"])
        for items in authoring_catalog(cfg, include_inactive=True)["figures"].values()
        for item in items
    ]

    analyses = cfg["analyses"]
    membrane_msd = analyses["membrane"].get("msd", {})
    additional_passes = []
    if analyses["membrane"].get("enabled") and membrane_msd.get("enabled") and membrane_msd.get("multi_origin"):
        additional_passes.append("multi_origin_msd")
    if analyses["potassium_bridge_audit"].get("enabled"):
        additional_passes.append("potassium_bridge_audit")
    if analyses["dssp"].get("enabled") and analyses["dssp"].get("backend") == "parallel":
        additional_passes.append("parallel_dssp")

    from .config import residue_response_settings
    response = residue_response_settings(cfg)
    response_status = ("disabled_statistics" if not cfg["statistics"].get("enabled", True)
                       or statistics_family_config(cfg, "profiles") is None
                       else "disabled" if not response["enabled"]
                       else "empty_selection" if response["profiles"] == [] or response["chains"] == []
                       else "conditional_saved_profile_contrasts")
    return {
        "residue_response": {
            "settings": response, "status": response_status,
            "exploratory": True, "trajectory_reads": False,
            "requires": ["replicate_profiles.parquet", "system_comparisons.parquet"],
            "manifest": "project_summary/statistics/profiles/residue_response_manifest.json",
        },
        "schema_version": 1,
        "inference_design": _inference_design(cfg, reps),
        "validation": {
            "mode": validation_mode,
            "topology_checked": topology_counts is not None,
            "trajectory_frames_checked": False,
        },
        "project": cfg["project"],
        "resolved_output_directory": str(project_root(cfg, config_path)),
        "systems": [
            {"id": system, "label": spec.get("label", system),
             "replicates": sum(rep.system == system for rep in reps)}
            for system, spec in cfg["systems"].items()
        ],
        "replicates": [
            {"system": rep.system, "id": rep.label, "index": rep.index,
             "topology": str(rep.topology), "trajectory": str(rep.trajectory),
             "msd_trajectory": str(rep.msd_trajectory) if rep.msd_trajectory else None}
            for rep in reps
        ],
        "selections": cfg["selections"],
        "structural_selection_requirements": structural_selection_requirements(cfg),
        "topology_counts": topology_counts,
        "analyses": selected,
        "registered_replica_outputs": outputs,
        "observable_contracts": scalar_contracts(cfg),
        "structural_profile_outputs": structural_profile_contracts(cfg) + density_output_contracts(cfg),
        "profile_variables": configured_profile_variables(cfg),
        "conditional_replica_outputs": [
            {"path_within_replica": "summary/timeseries.parquet",
             "format": "Parquet", "status": "written_if_nonempty",
             "columns": ["time_ps"], "columns_status": "partial"},
            {"path_within_replica": "summary/group_timeseries.parquet",
             "format": "Parquet", "status": "written_if_nonempty",
             "columns": ["group", "time_ps"], "columns_status": "partial"},
        ],
        "statistics_families": project_statistics,
        "reporting": reporting,
        "additional_trajectory_passes": additional_passes,
        "coverage": {
            "registered_artifact_contracts": True,
            "all_generated_files_cataloged": False,
            "parquet_and_npz_schemas_cataloged": False,
            "partial_verified_column_schemas": True,
            "individual_figure_ids_cataloged": True,
            "unregistered_analysis_names": sorted({
                item["analysis"] for item in selected
                if item["artifact_catalog_status"] == "primary_artifact_not_registered"
            }),
        },
        "notes": [
            "Registered artifact paths are per-replica relative paths, not completed files.",
            "Some optional raw/cache/profiles and specialized statistics products are not yet cataloged.",
            "Fixed-column schemas are described for verified producer paths only; dynamic columns remain unregistered.",
            "Enabled statistics/figures are conditional on supported saved inputs, not guaranteed results.",
            "Statistics file lists are writer-produced candidates; empty/unsupported families may write none.",
            "Coordinate-frame labels describe input streams, not PBC or reference-model suitability.",
            "Missing/unavailable numerical values must not be silently treated as measured zeros.",
        ],
    }


# Writer-owned saved identity columns. This mapping is for reading existing
# statistics, not an alternate identity or output schema.
SAVED_STATISTICS_IDENTITY = {
    "time_series": ("replicate_statistics.parquet", ("group", "metric")),
    "profiles": ("replicate_profile_statistics.parquet", ("profile",)),
    "interactions": (
        "replicate_interaction_metrics.parquet",
        ("interaction_type", "interaction", "metric"),
    ),
    "solvation_rdfs": (
        "replicate_rdf.parquet", ("solvent", "target_class", "site_class"),
    ),
    "diffusion": ("replicate_common_lag_slopes.parquet", ("metric",)),
    "coupling": ("replicate_correlations.parquet", ("mechanism",)),
    "lipid_contacts": (
        "replicate_statistics.parquet",
        ("level", "leaflet", "species_a", "species_b", "metric"),
    ),
}


def inspect_saved_statistics(root: str | Path, *, max_identities: int = 256) -> dict:
    """Inspect completed statistics read-only; bound high-cardinality discovery.

    Schemas come from actual Parquet metadata, not an independently maintained
    GUI column list. Only identity columns are scanned, stopping at the cap.
    """
    import json

    import pyarrow.parquet as pq

    if max_identities < 1:
        raise ValueError("max_identities must be positive")
    dest = Path(root) / "project_summary" / "statistics"
    from .statistics.manifest import read_statistics_manifest
    manifest_file = dest / "manifest.json"
    facts = read_statistics_manifest(manifest_file)
    if facts.state == "missing":
        raise FileNotFoundError(f"No saved statistics manifest: {manifest_file}")
    if facts.state == "invalid":
        raise ValueError(f"Invalid saved statistics manifest {manifest_file}: {facts.error}")
    if not facts.complete:
        raise ValueError("Statistics are incomplete; cannot claim an output catalog")
    result = {}
    for family, (identity_file, columns) in SAVED_STATISTICS_IDENTITY.items():
        folder = dest / STATISTICS_FAMILIES[family]
        if facts.family_disabled(family):
            result[family] = {'status':'disabled','files':{},'identities':[],
                              'identities_truncated':False}
            continue
        files = {}
        for path in sorted(folder.glob("*.parquet")):
            info = pq.ParquetFile(path)
            schema = info.schema_arrow
            files[path.name] = {
                "columns": schema.names,
                "column_types": {
                    field.name: str(field.type) for field in schema
                },
                "rows": info.metadata.num_rows,
                "path": path.relative_to(Path(root)).as_posix(),
                "row_grain": (
                    STATISTICS_METRIC_CONTRACTS[family][1]
                    if path.name == identity_file else None
                ),
                "row_grain_status": (
                    "family_identity_source"
                    if path.name == identity_file else "not_verified_per_file"
                ),
            }
        source = folder / identity_file
        if not source.is_file():
            result[family] = {"status": "not_materialized",
                              "files": files, "identities": [],
                              "identities_truncated": False}
            continue
        reader = pq.ParquetFile(source)
        available = set(reader.schema_arrow.names)
        if not set(columns) <= available:
            raise ValueError(f"Saved statistics {source} lacks identity columns")
        identities = []
        seen = set()
        truncated = False
        for batch in reader.iter_batches(batch_size=4096, columns=list(columns)):
            for row in zip(*(batch.column(i).to_pylist()
                             for i in range(len(columns)))):
                identity = tuple(None if item is None else str(item) for item in row)
                if identity in seen:
                    continue
                if len(identities) >= max_identities:
                    truncated = True
                    break
                seen.add(identity)
                identities.append({
                    **dict(zip(columns, identity)),
                    "id": (f"statistics:{family}:"
                           + json.dumps(identity, separators=(",", ":"), ensure_ascii=False)),
                })
            if truncated:
                break
        result[family] = {
            "status": "saved",
            "identity_columns": list(columns),
            "identity_id_format": "statistics:<family>:<JSON array of persisted identity values>",
            "source_analysis_run_status": "not inferred from statistics rows; see plan candidate_source_runs",
            "identities": identities,
            "identities_truncated": truncated,
            "files": files,
        }
    return {"status": "complete", "families": result,
            "identity_limit": max_identities}


def analysis_figure_candidates(cfg, name):
    """Describe exact compositions, independent of topology and saved files."""
    from .contracts.reporting import COMPOSITION_BINDINGS, composition_descriptor
    return [dict(composition_descriptor(identifier),
                 availability="conditional_on_saved_data",
                 reason="Requires compatible saved numerical products; run mdscope plotting for validated publication")
            for identifier in COMPOSITION_BINDINGS if identifier.split(".", 1)[0] == name]


def authoring_catalog(cfg, *, include_inactive=False):
    """Share numerical ownership and the canonical catalog with configuration UI."""
    from copy import deepcopy
    from .config import normalize_analysis_booleans
    from .contracts.reporting import COMPOSITION_BINDINGS
    configured = deepcopy(cfg)
    normalize_analysis_booleans(configured)
    if include_inactive:
        for spec in configured["analyses"].values():
            spec["enabled"] = True
            for key, run in (spec.get("runs") or {}).items():
                spec["runs"][key] = {**run, "enabled": True} if isinstance(run, dict) else {"enabled": True}
        membrane = configured["analyses"]["membrane"]
        for field in ("area_per_lipid", "thickness", "msd"):
            membrane.setdefault(field, {})["enabled"] = True
        for name in GROUP_ANALYSES:
            configured["analyses"][name].pop("groups", None)
        distance = configured["analyses"]["residue_membrane_distance"]
        for spec in [distance, *(distance.get("runs") or {}).values()]:
            if isinstance(spec, dict):
                spec["groups"] = True
        density = configured["analyses"]["density_1d"]
        for spec in [density, *(density.get("runs") or {}).values()]:
            if isinstance(spec, dict):
                for key, target in (spec.get("selections") or {}).items():
                    spec["selections"][key] = {**({"selection": target} if isinstance(target, str) else target), "groups": True}
    owners = dict.fromkeys(identifier.split(".", 1)[0] for identifier in COMPOSITION_BINDINGS)
    figures = {owner: analysis_figure_candidates(configured, owner) for owner in owners
               if include_inactive or owner in {"quality_control", "integrative"}
               or configured["analyses"].get(owner, {}).get("enabled", False)}
    return {"scalars": scalar_contracts(configured),
            "profiles": configured_profile_variables(configured, include_optional=include_inactive),
            "motifs": configured["selections"].get("motifs", {}),
            "glycans": configured["selections"].get("glycans", {}),
            "state_features": state_feature_catalog(configured), "figures": figures}
