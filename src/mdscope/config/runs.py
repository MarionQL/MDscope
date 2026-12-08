"""Analysis instances, replica identity, labels and sampled trajectory time."""
from __future__ import annotations

from copy import deepcopy
from dataclasses import asdict, dataclass, replace
from hashlib import sha256
import json
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray

from ..contracts.measurements import (
    CONTACT_OBSERVABLES, DSSP_STATES, EVENT_ROLES, GROUPED_PERSISTENCE, SINGLE_ROLE_OBSERVABLES, STATE_ROLES,
    CoordinateRole, GapPolicy, MeasurementKey, estimator_definition, residence_refusal,
)

from ..contracts.outputs import EXTENSION_ANALYSES, MEMBRANE_ANALYSES
from ..core.periodic import RECONSTRUCTION
from .defaults import DEFAULT_INSTANCE_ID, MULTI_RUN_ANALYSES, merge

@dataclass(frozen=True)
class AnalysisRun:
    name: str
    run_id: str
    label: str
    spec: dict[str, Any]


@dataclass(frozen=True)
class Replicate:
    system: str
    index: int
    topology: Path
    trajectory: Path
    label: str
    msd_trajectory: Path | None = None


def _validate_path_component(value: str, field: str) -> str:
    value = str(value)
    if not value or value in {".", ".."} or "/" in value or "\\" in value:
        raise ValueError(
            f"{field} must be a non-empty filesystem-safe name without / or \\"
        )
    return value


def analysis_spec(cfg: dict, name: str) -> dict:
    """Read mapping and boolean analysis forms without mutating editor documents."""
    raw = cfg.get("analyses", {}).get(name, {})
    raw = {"enabled": raw} if isinstance(raw, bool) else raw
    if not isinstance(raw, dict):
        raise ValueError(f"analyses.{name} must be a mapping or boolean")
    return raw


def analysis_runs(cfg: dict, name: str) -> list[AnalysisRun]:
    raw = analysis_spec(cfg, name)
    runs = raw.get("runs")
    base = {k: deepcopy(v) for k, v in raw.items() if k != "runs"}
    if runs is None:
        return [
            AnalysisRun(
                name, DEFAULT_INSTANCE_ID, str(
                    base.get("label", name.replace("_", " ").title())
                ), base
            )
        ] if base.get("enabled", False) else []
    if name not in MULTI_RUN_ANALYSES:
        supported = ", ".join(sorted(MULTI_RUN_ANALYSES))
        raise ValueError(
            f"analyses.{name}.runs is not supported; named runs are only used "
            f"for {supported}"
        )
    if not isinstance(runs, dict) or not runs:
        raise ValueError(f"analyses.{name}.runs must be a non-empty mapping")
    enabled = bool(base.get("enabled", True))
    out = []
    seen = set()
    for run_id, run_spec in runs.items():
        run_id = _validate_path_component(
            str(run_id),
            f"analyses.{name}.runs run ID",
        )
        if run_id in seen:
            raise ValueError(f"Duplicate analyses.{name}.runs ID {run_id!r}")
        seen.add(run_id)
        if run_id == DEFAULT_INSTANCE_ID:
            raise ValueError(
                f"{DEFAULT_INSTANCE_ID!r} is reserved and cannot be used as a "
                "named run"
            )
        run_spec = {"enabled": run_spec} if isinstance(run_spec, bool) else run_spec
        if not isinstance(run_spec, dict):
            raise ValueError(f"analyses.{name}.runs.{run_id} must be a mapping or boolean")
        spec = merge(base, run_spec)
        spec["enabled"] = enabled and bool(run_spec.get("enabled", True))
        spec.pop("runs", None)
        if spec["enabled"]:
            out.append(AnalysisRun(
                name,
                run_id,
                str(run_spec.get("label", run_id.replace("_", " ").title())),
                spec
            ))
    return out


def analysis_enabled(cfg: dict, name: str) -> bool:
    return bool(analysis_runs(cfg, name))


def mechanisms_enabled(cfg: dict) -> bool:
    """Independent measurement activation without importing the execution pipeline."""
    from .mechanisms import mechanism_names
    return bool(mechanism_names(cfg))


def membrane_enabled_names(cfg):
    return tuple(
        name for name in MEMBRANE_ANALYSES
        if cfg.get("analyses", {}).get(name, {}).get("enabled", False)
    )


def extensions_enabled_names(cfg):
    specs = cfg.get("analyses", {})
    names = []
    for name in EXTENSION_ANALYSES:
        if not specs.get(name, {}).get("enabled", False):
            continue
        # Parallel DSSP requires the specialized worker implementation.
        if name in {"dssp", "sasa"} and specs.get("dssp", {}).get("enabled", False) and specs["dssp"].get("backend", "serial") != "serial":
            continue
        names.append(name)
    if specs.get("hydration", {}).get("enabled", False):
        names.append("hydration")
    return tuple(names)


def distance_enabled_names(cfg):
    return tuple(run.run_id for run in analysis_runs(cfg, "residue_membrane_distance"))


def structural_selection_requirements(cfg):
    """Global structural roles actually consumed by enabled production paths."""
    analyses = cfg["analyses"]
    enabled = lambda name: bool(analyses.get(name, {}).get("enabled", False))
    features = [name for name in ("alignment", "rmsd", "rmsf") if enabled(name)]
    protein = [name for name in ("rmsd", "rmsf", "dssp", "salt_bridges", "ligand_contacts") if enabled(name)]
    if enabled("radius_of_gyration") and not analyses["radius_of_gyration"].get("selection"):
        protein.append("radius_of_gyration")
    if enabled("hydrogen_bonds") and analyses["hydrogen_bonds"].get("between") is None:
        protein.append("hydrogen_bonds")
    for name in ("local_environment", "hydration"):
        if enabled(name) and not analyses[name].get("protein_selection") and (name != "hydration" or analyses[name].get("include_protein", True)):
            protein.append(name)
    if any(not (run.spec.get("target_selection") or run.spec.get("selection")) for run in analysis_runs(cfg, "sasa")):
        protein.append("sasa")
    if any(not run.spec.get("selection") for run in analysis_runs(cfg, "residue_membrane_distance")):
        protein.append("residue_membrane_distance")
    return {"protein": protein, "features": features,
            "alignment": ["alignment"] if enabled("alignment") else []}


def project_root(cfg: dict, config_path: str | Path) -> Path:
    """Resolve project.output relative to the YAML, not the working directory."""
    path = Path(cfg["project"]["output"])
    return (path if path.is_absolute() else Path(config_path).resolve().parent / path).resolve()


def iter_replicates(cfg: dict, config_path: str | Path):
    base = Path(config_path).resolve().parent
    for system, spec in cfg["systems"].items():
        top = Path(spec["topology"])
        top = top if top.is_absolute() else (base / top).resolve()
        for i, rep in enumerate(spec["replicates"], 1):
            if isinstance(rep, dict):
                traj = Path(rep["trajectory"])
                msd_source = rep.get("msd_trajectory")
                label = str(rep.get("label", f"rep{i}"))
            else:
                traj = Path(rep)
                msd_source = None
                label = f"rep{i}"
            traj = traj if traj.is_absolute() else (base / traj).resolve()
            msd_path = Path(msd_source) if msd_source else None
            if msd_path is not None and not msd_path.is_absolute():
                msd_path = (base / msd_path).resolve()
            yield Replicate(system, i, top, traj, label, msd_path)


def analysis_groups(cfg: dict) -> dict[str, dict]:
    out = {}
    for i, (group_id, raw) in enumerate(
        (cfg.get("selections", {}).get("groups", {}) or {}).items()
    ):
        spec = {"selection": raw} if isinstance(raw, str) else raw
        if not isinstance(spec, dict):
            raise ValueError(
                f"selections.groups.{group_id} must be a selection string "
                "or mapping"
            )
        group_id = _validate_path_component(
            str(group_id),
            "selections.groups group ID",
        )
        out[group_id] = {
            "selection": spec.get("selection"),
            "alignment_selection": spec.get("alignment_selection"),
            "label": str(spec.get("label", group_id)),
            "linestyle": spec.get("linestyle", ["-", "--", "-.", ":"][i % 4]),
        }
    return out


def system_label(cfg: dict, system: str) -> str:
    return str(cfg.get("systems", {}).get(system, {}).get("label", system))


def replicate_specs(cfg: dict, system: str) -> list[dict]:
    out = []
    for i, rep in enumerate(cfg.get("systems", {}).get(system, {}).get("replicates", []), 1):
        if isinstance(rep, dict):
            out.append({
                "id": str(rep.get("label", f"rep{i}")),
                "label": str(
                    rep.get("plot_label", rep.get("label", f"Replicate {i}"))
                ),
            })
        else:
            out.append({"id": f"rep{i}", "label": f"Replicate {i}"})
    return out


def replicate_label(cfg: dict, system: str, rep_id: str) -> str:
    return next(
        (x["label"] for x in replicate_specs(cfg, system) if x["id"] == str(rep_id)),
        str(rep_id)
    )


def group_label(cfg: dict, group_id: str) -> str:
    return analysis_groups(cfg).get(str(group_id), {}).get("label", str(group_id))


def profile_dir(repout: Path, analysis: str, run_id: str = DEFAULT_INSTANCE_ID) -> Path:
    return Path(repout) / "profiles" / analysis / run_id


def time_ps(ts, frame_index: int, cfg: dict) -> float:
    # When dt_ps is supplied it is interpreted as spacing between
    # analyzed frames, after trajectory.stride.
    spec = cfg.get("time", {})
    if spec.get("dt_ps") is not None:
        return float(spec.get("origin_ps", 0.0)) + frame_index * float(spec["dt_ps"])
    try:
        value = float(ts.time)
        if np.isfinite(value):
            return value
    except Exception:
        pass
    raise RuntimeError("Trajectory has no usable time. Set time.dt_ps in the YAML config.")




@dataclass(frozen=True)
class SelectionInput:
    """A named atom selection and the coordinate role in which it is consumed."""

    id: str
    expression: str
    coordinate_role: CoordinateRole
    required: bool = True


@dataclass(frozen=True)
class ResolvedSelection:
    """Exact membership of a selection in one topology's atom order."""

    selection: SelectionInput
    topology_id: str
    atom_indices: NDArray[np.int64]
    fingerprint: str

    @property
    def absent(self) -> bool:
        return not len(self.atom_indices)


@dataclass(frozen=True)
class MeasurementRequest:
    """Immutable scientific input to plan binding, before trajectory access."""

    key: MeasurementKey
    selections: tuple[SelectionInput, ...]
    criterion_values: tuple[tuple[str, str], ...]
    grouping: tuple[str, ...]
    coordinate_role: CoordinateRole
    dependencies: tuple[MeasurementKey, ...] = ()
    # Computational settings (scratch budgets). They bound execution, never
    # change a result, and stay outside the scientific fingerprint.
    resources: tuple[tuple[str, str], ...] = ()

    def scientific_fingerprint(self) -> str:
        """Derive the configured scientific identity from this request's inputs."""
        definition = estimator_definition(self.key.estimator_id)
        return _scientific_digest({
            "estimator": definition.id, "units": definition.units,
            "reduction": definition.reduction, "support": definition.support_policy,
            "evidence": definition.required_evidence_roles, "role": self.coordinate_role,
            "groups": self.grouping, "selections": [asdict(item) for item in self.selections],
            "criterion": self.criterion_values,
            "dependencies": [asdict(key) for key in self.dependencies],
        })


# Estimators reduced from one exact geometric search of left × right atoms
# (analyses/contacts): physical pairs, and target × partner coordination.
PAIR_ESTIMATORS = frozenset({"contact_count", "atom_pair_contact_count", "contact_neighbors_per_entity",
                             "contact_pair_enrichment", "contact_occupancy"})
COORDINATION_ESTIMATORS = frozenset({"composition_enrichment", "connected_partner_fraction", "residue_occlusion",
                                     "coordination_count", "normalized_coordination_count",
                                     "coordination_occupancy"})
CONTACT_ESTIMATORS = PAIR_ESTIMATORS | COORDINATION_ESTIMATORS | {"shared_entity_bridge_occupancy"}
# Chemically qualified triplets (analyses/hydrogen_bonds) feed the same pair
# and partner reductions; only the unique-partner count is a coordination.
HBOND_PAIR_ESTIMATORS = frozenset({"hydrogen_bond_occupancy", "hydrogen_bond_count", "hbonds_per_reference_entity",
                                   "hbonded_neighbors_per_entity"})
HBOND_ESTIMATORS = HBOND_PAIR_ESTIMATORS | {"unique_hbonded_partner_count"}
# Selection-wide totals and residue/type participation profiles: a union partner axis.
_PARTICIPATION_ESTIMATORS = frozenset({"hydrogen_bond_count"})
_TYPE_PAIR_ESTIMATORS = frozenset({"contact_neighbors_per_entity", "contact_pair_enrichment",
                                   "hbonds_per_reference_entity", "hbonded_neighbors_per_entity"})
# A bonded molecular-type target is a population. Its per-entity mean coordination is
# normalized_coordination_count with that target; the other population means divide
# their summed per-target evidence by the eligible target population.
_POPULATION_VARIANTS = {
    "coordination_count": "the per-entity mean coordination of a molecular-type population is "
                          "normalized_coordination_count with a molecular_type target",
}
_POPULATION_TARGETS = frozenset({"normalized_coordination_count", "coordination_occupancy",
                                 "connected_partner_fraction", "unique_hbonded_partner_count"})


def _encoded(values):
    return tuple((key, json.dumps(value, sort_keys=True, allow_nan=False)) for key, value in sorted(values.items()))


def _measurement_request(estimator_id, run_id, selections, criterion, grouping, dependencies=(), resources=None):
    definition = estimator_definition(estimator_id)
    request = MeasurementRequest(
        MeasurementKey(estimator_id, run_id, ""), selections, _encoded(criterion), grouping,
        definition.coordinate_role, dependencies, _encoded(resources or {}),
    )
    return replace(request, key=replace(request.key, scientific_id=request.scientific_fingerprint()))


def _scientific_digest(identity) -> str:
    return sha256(json.dumps(identity, sort_keys=True, allow_nan=False).encode()).hexdigest()


def area_per_lipid_enabled(cfg: dict) -> bool:
    """Whether the existing membrane request asks for whole-leaflet APL."""
    membrane = analysis_spec(cfg, "membrane")
    return bool(membrane.get("enabled") and membrane.get("area_per_lipid", {}).get("enabled", True))


# Options each geometry estimator reads. A molecular axis is the minimum-image
# vector between two ordered endpoint centers; a reference is an explicit
# source-frame ``axis``; each request measures one declared component.
_GEOMETRY_OPTIONS = {
    "endpoint_distance": {"endpoints"},
    "projected_endpoint_displacement": {"endpoints", "axis", "planar"},
    "relative_position": {"endpoints", "frame"},
    "orientation_relative_to_reference": {"endpoints", "axis", "convention", "output", "vector", "reference"},
    "signed_axis_crossing_angle": {"endpoints", "vector"},
    "spatial_span": {"axis"},
    "dihedral_angle": {"endpoints"},
    "conformational_categories": {"endpoints", "bins"},
    "minimum_distance_proximity": {"budget_bytes"},
}


def _geometry_requests(runs):
    """Expand named source geometry with explicit ordered site expressions."""
    for name, run in runs.items():
        estimator = run["estimator"]
        definition = estimator_definition(estimator)
        if estimator not in _GEOMETRY_OPTIONS:
            raise ValueError(f"{name}: expected a supported geometry estimator")
        options = {key: value for key, value in run.items() if key not in {"estimator", "sites"}}
        if set(options) - _GEOMETRY_OPTIONS[estimator]:
            raise ValueError(f"{name}: {estimator} does not use {sorted(set(options) - _GEOMETRY_OPTIONS[estimator])}")
        # A vector is two ordered endpoints (tail, head) or one selection's sequence-oriented principal axis.
        per_vector = 2
        if "vector" in _GEOMETRY_OPTIONS[estimator]:
            if options.setdefault("vector", "endpoints") not in {"endpoints", "principal"}:
                raise ValueError(f"{name}: vector must be endpoints or principal")
            per_vector = 1 if options["vector"] == "principal" else 2
        expected = (2 * per_vector if estimator == "signed_axis_crossing_angle"
                    else 4 if estimator in {"dihedral_angle", "conformational_categories"}
                    else 1 if estimator == "spatial_span" else 2)
        if estimator == "orientation_relative_to_reference":
            if options.setdefault("reference", "axis") not in {"axis", "sites"}:
                raise ValueError(f"{name}: the reference is a fixed axis or two reference sites")
            if options["reference"] == "sites" and "axis" in options:
                raise ValueError(f"{name}: a site-defined reference takes no fixed axis")
            expected = per_vector + (2 if options["reference"] == "sites" else 0)
        expressions = run["sites"]
        if not isinstance(expressions, (list, tuple)) or len(expressions) != expected:
            raise ValueError(f"{name}: expected {expected} ordered site selections")
        torsion = estimator in {"dihedral_angle", "conformational_categories"}
        if "endpoints" in _GEOMETRY_OPTIONS[estimator]:
            modes = options.setdefault("endpoints", ["atom" if torsion else "cog"] * expected)
            if len(modes) != expected or set(modes) - ({"atom"} if torsion else {"atom", "cog", "com"}):
                raise ValueError(f"{name}: invalid endpoint modes")
            axes = 2 if estimator == "signed_axis_crossing_angle" else 1
            if options.get("vector") == "principal" and "atom" in modes[:axes]:
                raise ValueError(f"{name}: a principal axis weighs its sites as cog or com")
        resources = {}
        if estimator == "minimum_distance_proximity":
            resources["budget_bytes"] = options.pop("budget_bytes", 1 << 20)
            if type(resources["budget_bytes"]) is not int or resources["budget_bytes"] < 256:
                raise ValueError(f"{name}: invalid nearest-distance scratch budget")
        if estimator == "relative_position":
            frame = options.setdefault("frame", [["x", [1, 0, 0]], ["y", [0, 1, 0]], ["z", [0, 0, 1]]])
            try:
                names = [str(item[0]) for item in frame]
                vectors = np.asarray([item[1] for item in frame], dtype=float)
                units = vectors / np.linalg.norm(vectors, axis=1)[:, None]
                valid = (len(frame) in {1, 2, 3} and all(isinstance(item[0], str) and item[0] for item in frame)
                         and len(set(names)) == len(names) and vectors.shape == (len(frame), 3)
                         and np.isfinite(units).all()
                         and np.allclose(units @ units.T, np.eye(len(frame)), rtol=0, atol=1e-9))
            except (TypeError, ValueError, IndexError):
                valid = False
            if not valid:
                raise ValueError(f"{name}: frame is one to three named orthogonal nonzero source-frame axes")
        if "axis" in _GEOMETRY_OPTIONS[estimator] and options.get("reference") != "sites":
            axis = np.asarray(options.setdefault("axis", [0, 0, 1]), dtype=float)
            if axis.shape != (3,) or not np.isfinite(axis).all() or not np.any(axis):
                raise ValueError(f"{name}: expected a finite nonzero source-frame axis")
        if estimator == "orientation_relative_to_reference":
            if options.setdefault("convention", "directed") not in {"directed", "axial"}:
                raise ValueError(f"{name}: invalid orientation convention")
            if options.setdefault("output", "angle") not in {"angle", "cosine"}:
                raise ValueError(f"{name}: invalid angular output")
        if type(options.setdefault("planar", False) if estimator == "projected_endpoint_displacement"
                else False) is not bool:
            raise ValueError(f"{name}: planar must be boolean")
        if (estimator == "spatial_span" or options.get("vector") == "principal"
                or set(options.get("endpoints", ())) & {"cog", "com"}):
            options["reconstruction"] = RECONSTRUCTION
        if estimator == "conformational_categories":
            bins = options.get("bins", ())
            names = [item[0] for item in bins]
            edges = [(lo, hi) for _, lo, hi in bins]
            if (not edges or len(set(names)) != len(names) or not all(isinstance(x, str) and x for x in names)
                    or edges[0][0] != -180 or edges[-1][1] != 180
                    or any(not lo < hi for lo, hi in edges)
                    or any(left[1] != right[0] for left, right in zip(edges, edges[1:]))):
                raise ValueError(f"{name}: torsion bins must partition [-180, 180)")
        selections = tuple(SelectionInput(f"site_{index}", expr, "source",
                                         required=estimator != "minimum_distance_proximity")
                           for index, expr in enumerate(expressions))
        yield _measurement_request(estimator, name, selections, options, definition.group_axes, resources=resources)


# Options each named #353 membrane run reads besides ``estimator``, ``axis`` and ``budget_bytes``.
_MEMBRANE_OPTIONS = {
    "thickness": {"anchors"},
    "bilayer_normal": {"anchors", "radius_A", "min_neighbors"},
    "lipid_order": {"carbons", "leaflets"},
    "signed_surface_distance": {"anchors", "target", "surface", "sign", "grouping"},
}
# Version of the shared periodic leaflet rule (``analyses.membrane._periodic_bands``).
LEAFLET_GEOMETRY = "periodic-marker-bands/solvent-gap"


def _membrane_requests(spec):
    """Expand named membrane geometry and order runs under ``analyses.membrane.runs``.

    Every run declares its estimator and comparable selections. ``axis``
    defaults to the membrane axis. Order runs declare their C–H carbon
    sites and an explicit ``leaflets`` cohort policy (``dynamic`` or
    ``fixed``). Surface-distance runs declare the target, the
    ``surface`` (``lower``, ``upper`` or ``midplane``), the ``sign``
    (``axis``, or ``outward`` from the bilayer for a leaflet surface) and
    residue or whole-selection grouping.
    """
    default_axis = str(spec.get("axis", "z")).lower()
    for name, run in (spec.get("runs") or {}).items():
        if not isinstance(run, dict) or run.get("estimator") not in _MEMBRANE_OPTIONS:
            raise ValueError(f"{name}: expected a membrane estimator among {sorted(_MEMBRANE_OPTIONS)}")
        estimator = run["estimator"]
        options = {key: value for key, value in run.items() if key not in {"estimator", "budget_bytes"}}
        unknown = set(options) - _MEMBRANE_OPTIONS[estimator] - {"axis"}
        if unknown:
            raise ValueError(f"{name}: {estimator} does not use {sorted(unknown)}")
        options["axis"] = str(options.get("axis", default_axis)).lower()
        if options["axis"] not in {"x", "y", "z"}:
            raise ValueError(f"{name}: axis must be x, y or z")
        options["leaflet_geometry"] = LEAFLET_GEOMETRY
        resources = {"budget_bytes": run.get("budget_bytes", 1 << 26)}
        if type(resources["budget_bytes"]) is not int or resources["budget_bytes"] < 4096:
            raise ValueError(f"{name}: membrane scratch budget must be at least 4096 bytes")
        roles = {"lipid_order": ("carbons",),
                 "signed_surface_distance": ("anchors", "target")}.get(estimator, ("anchors",))
        for role in roles:
            if not isinstance(options.get(role), str) or not options[role].strip():
                raise ValueError(f"{name}: {estimator} requires a {role} selection")
        selections = tuple(SelectionInput(role, options.pop(role), "source") for role in roles)
        grouping = estimator_definition(estimator).group_axes
        if estimator == "bilayer_normal":
            radius = options.setdefault("radius_A", 15.)
            neighbors = options.setdefault("min_neighbors", 5)
            if type(radius) not in (int, float) or not 0 < radius < np.inf:
                raise ValueError(f"{name}: radius_A must be a positive finite Å distance")
            if type(neighbors) is not int or neighbors < 3:
                raise ValueError(f"{name}: a local plane fit needs min_neighbors of at least 3")
            options["radius_A"] = float(radius)
        elif estimator == "lipid_order":
            if options.get("leaflets") not in {"dynamic", "fixed"}:
                raise ValueError(f"{name}: lipid order needs an explicit leaflets cohort policy, dynamic or fixed")
            options["ch_vectors"] = "topology-bonded"
        elif estimator == "signed_surface_distance":
            if options.get("surface") not in {"lower", "upper", "midplane"}:
                raise ValueError(f"{name}: surface must be lower, upper or midplane")
            if options.get("sign") not in {"axis", "outward"}:
                raise ValueError(f"{name}: sign must be axis (along the oriented normal) or outward")
            if options["sign"] == "outward" and options["surface"] == "midplane":
                raise ValueError(f"{name}: the midplane has no outward side; use sign axis")
            target_grouping = options.pop("grouping", "residue")
            if target_grouping not in {"residue", "selection"}:
                raise ValueError(f"{name}: grouping must be residue or selection")
            grouping = ("residue", "surface") if target_grouping == "residue" else ("surface",)
            options["reconstruction"] = RECONSTRUCTION
        yield _measurement_request(estimator, name, selections, options, grouping, resources=resources)


def _contact_requests(runs, family="contacts"):
    """Expand named contact or hydrogen-bond runs: ``left`` is the reference or target, ``right`` the partner.

    Every run on identical selections shares one search; each exact criterion
    filters it once. Hydrogen-bond runs also declare ``hydrogens`` (each
    bonded to its donor) and ``acceptors``, a D–A ``cutoff_A`` (default
    3.0 Å) and a D–H···A ``angle_deg`` (default 150°); ``inclusive`` applies
    to both thresholds.
    """
    hbonds = family == "hydrogen_bonds"
    # A hydrogen-bond bridge is the shared-entity bridge under the water-bridge criterion, and the
    # H-bond-qualified connected partner fraction is the contact estimator on qualifying triplets.
    supported, pair_estimators = ((HBOND_ESTIMATORS | {"shared_entity_bridge_occupancy", "connected_partner_fraction"},
                                   HBOND_PAIR_ESTIMATORS)
                                  if hbonds else (CONTACT_ESTIMATORS, PAIR_ESTIMATORS))
    roles = ("left", "right", "hydrogens", "acceptors") if hbonds else ("left", "right")
    allowed = {"axis_kinds", "axis_groups", "exclude_neighbors", "cutoff_A", "inclusive", "budget_bytes"}
    allowed |= {"angle_deg"} if hbonds else {"chemistry"}
    for name, spec in runs.items():
        estimator = spec["estimator"]
        if estimator not in supported:
            raise ValueError(f"{name}: unsupported {family} estimator")
        options = {k: v for k, v in spec.items() if k not in {"estimator", "reference", *roles}}
        if set(options) - allowed:
            raise ValueError(f"{name}: unknown {family} criterion option")
        if hbonds:
            options.setdefault("cutoff_A", 3.)
            angle = options.setdefault("angle_deg", 150.)
            if type(angle) not in (int, float) or not 0 < angle < 180:
                raise ValueError(f"{name}: angle_deg must be a D–H···A angle in (0, 180) degrees")
        cutoff = options.get("cutoff_A")
        if type(cutoff) not in (int, float) or not 0 < cutoff < np.inf:
            raise ValueError(f"{name}: contact detection requires a positive finite cutoff in Å")
        if type(options.setdefault("inclusive", True)) is not bool:
            raise ValueError(f"{name}: inclusive must be boolean")
        # A search's own frame budget, divided among its live allocations (contacts.pairs.budget_shares).
        resources = {"budget_bytes": options.pop("budget_bytes", 1 << 26)}
        if type(resources["budget_bytes"]) is not int or resources["budget_bytes"] < 4096:
            raise ValueError(f"{name}: contact scratch budget must be at least 4096 bytes")
        if options.setdefault("chemistry", "hydrogen_bond" if hbonds else "geometric") not in (
                {"hydrogen_bond"} if hbonds else {"geometric", "salt_bridge"}):
            raise ValueError(f"{name}: unsupported contact chemistry")
        grouping = estimator_definition(estimator).group_axes
        if estimator in pair_estimators:
            kinds = options.setdefault("axis_kinds", ["residue", "residue"])
            participation = estimator in _PARTICIPATION_ESTIMATORS and len(kinds) == 2 and kinds[1] == "union"
            if len(kinds) != 2 or set(kinds) - {"residue", "molecular_type", "union"} or (
                    "union" in kinds and not participation):
                raise ValueError(f"{name}: use residue or bonded molecular-type axes, or a union partner axis "
                                 "for a participation count")
            if estimator in _TYPE_PAIR_ESTIMATORS and list(kinds) != ["molecular_type"] * 2:
                raise ValueError(f"{name}: the estimator requires two molecular-type axes")
            neighbors = options.setdefault("exclude_neighbors", 0)
            if type(neighbors) is not int or neighbors < 0 or (neighbors and set(kinds) - {"residue", "union"}):
                raise ValueError(f"{name}: exclude_neighbors is a nonnegative residue-axis sequence separation")
        else:
            # A bonded molecular-type target is a population: its normalized count is a per-entity mean.
            targets = {"residue_occlusion": ("residue",), "composition_enrichment": ("union",),
                       "shared_entity_bridge_occupancy": ("residue",),
                       }.get(estimator, ("union", "residue", "molecular_type") if estimator in _POPULATION_TARGETS
                             else ("union", "residue"))
            partners = (("molecular_type", "union") if estimator in COORDINATION_ESTIMATORS | HBOND_ESTIMATORS
                        and estimator != "composition_enrichment" else ("molecular_type",))
            kinds = options.setdefault("axis_kinds", [targets[0], "molecular_type"])
            if len(kinds) == 2 and kinds[0] == "molecular_type" and estimator in _POPULATION_VARIANTS:
                raise ValueError(f"{name}: {_POPULATION_VARIANTS[estimator]}")
            if len(kinds) != 2 or kinds[0] not in targets or kinds[1] not in partners:
                raise ValueError(f"{name}: invalid target or partner axis for {estimator}")
            neighbors = options.setdefault("exclude_neighbors", None)
            if neighbors is not None and (type(neighbors) is not int or neighbors < 0):
                raise ValueError(f"{name}: exclude_neighbors is a nonnegative sequence separation")
            if estimator == "composition_enrichment":
                grouping = ("molecular_type", "region")
        selections = tuple(SelectionInput(role, spec[role], "source", required=False) for role in roles)
        if "reference" in spec:
            # Matched local reference: the reference region's local composition is the availability.
            if estimator != "composition_enrichment" or not isinstance(spec["reference"], str):
                raise ValueError(f"{name}: only composition enrichment takes a matched local reference selection")
            selections += (SelectionInput("reference", spec["reference"], "source"),)
        yield _measurement_request(estimator, name, selections, options, grouping, resources=resources)


def _parent(name, role, spec, prior, allowed):
    """The exact configured parent request a derived run names by estimator and run."""
    if not isinstance(spec, dict) or not {"estimator", "run"} <= set(spec):
        raise ValueError(f"{name}: {role} names its saved parent by estimator and run")
    matches = [request for request in prior
               if (request.key.estimator_id, request.key.run_id) == (spec["estimator"], spec["run"])]
    if spec["estimator"] not in allowed:
        raise ValueError(f"{name}: {role} cannot use {spec['estimator']}; supported: {sorted(allowed)}")
    if not matches:
        raise ValueError(f"{name}: {role} parent {spec['estimator']}/{spec['run']} is not configured")
    return matches[0]


def _group(name, role, spec):
    group = spec.get("group")
    if not isinstance(group, (list, tuple)) or not group or not all(isinstance(x, str) and x for x in group):
        raise ValueError(f"{name}: {role} needs its exact canonical group, a list of identity labels")
    return list(group)


def _derived_requests(runs, prior):
    """Expand explicit saved-only derived runs on configured parents (#355, #368).

    Episodes take ``events`` (a residue × residue contact or H-bond
    occupancy run: one persistent physical target–partner pair per group), a
    physical restriction ``horizon_ps`` common to every compared system and
    an optional ``gap_ps`` (default 0). Survival is saved at its exact
    Kaplan–Meier steps; an optional ``duration_step_ps``, which divides the
    horizon, adds a regular evaluation grid. A state-conditioned mean pairs an explicit
    ``state`` (a conformational bin group, DSSP ``codes`` with a ``label`` at
    one residue, or ``present`` true/false of an event identity) with an
    ``outcome`` observable group; a correlation pairs observables ``x`` and
    ``y`` with ``method`` pearson (default) or spearman. Groups are the
    parents' canonical identities, matched exactly at inference.
    """
    observables = CONTACT_OBSERVABLES | set(SINGLE_ROLE_OBSERVABLES)
    for name, run in runs.items():
        if not isinstance(run, dict):
            raise ValueError(f"{name}: expected a derived run mapping")
        estimator = run.get("estimator")
        definition = estimator_definition(estimator) if isinstance(estimator, str) else None
        if definition is None or definition.family != "derived":
            raise ValueError(f"{name}: expected a derived estimator")
        if estimator in ("restricted_mean_episode_duration", "event_survival_function"):
            survival = estimator == "event_survival_function"
            allowed = {"estimator", "events", "horizon_ps", "gap_ps"} | ({"duration_step_ps"} if survival else set())
            if set(run) - allowed:
                raise ValueError(f"{name}: unsupported episode options {sorted(set(run) - allowed)}")
            events = run.get("events")
            if isinstance(events, dict) and events.get("estimator") in GROUPED_PERSISTENCE:
                raise ValueError(f"{name}: {residence_refusal(events['estimator'], ())}")
            parent = _parent(name, "events", events, prior, EVENT_ROLES)
            refusal = residence_refusal(parent.key.estimator_id,
                                        json.loads(dict(parent.criterion_values)["axis_kinds"]))
            if refusal:
                raise ValueError(f"{name}: {refusal}")
            horizon = run.get("horizon_ps")
            if type(horizon) not in (int, float) or not 0 < horizon < np.inf:
                raise ValueError(f"{name}: episodes need an explicit positive finite common horizon_ps")
            criterion = {"gap_ps": GapPolicy(run.get("gap_ps", 0.)).gap_ps, "convention": "observed_span",
                         "horizon_ps": float(horizon)}
            if survival and "duration_step_ps" in run:
                step = run["duration_step_ps"]
                if (type(step) not in (int, float) or not 0 < step <= horizon
                        or abs(horizon / step - round(horizon / step)) > 1e-9):
                    raise ValueError(f"{name}: duration_step_ps must be positive and divide horizon_ps")
                criterion["duration_step_ps"] = float(step)
            yield _measurement_request(estimator, name, (), criterion, definition.group_axes, (parent.key,))
        elif estimator == "state_conditioned_mean":
            if set(run) - {"estimator", "state", "outcome"}:
                raise ValueError(f"{name}: a state-conditioned mean takes only state and outcome")
            state_spec, outcome_spec = run.get("state"), run.get("outcome")
            state = _parent(name, "state", state_spec, prior, STATE_ROLES)
            outcome = _parent(name, "outcome", outcome_spec, prior, observables)
            definition_state = {"group": _group(name, "state", state_spec)}
            extra = set(state_spec) - {"estimator", "run", "group", "codes", "label", "present"}
            if state.key.estimator_id == "dssp":
                codes = state_spec.get("codes")
                if (not isinstance(codes, str) or not codes or set(codes) - set(DSSP_STATES)
                        or len(set(codes)) != len(codes) or not isinstance(state_spec.get("label"), str)):
                    raise ValueError(f"{name}: a DSSP state needs distinct codes from {DSSP_STATES} and a label")
                definition_state.update(codes="".join(sorted(codes, key=DSSP_STATES.index)),
                                        label=state_spec["label"])
                extra -= {"codes", "label"}
            elif state.key.estimator_id == "conformational_categories":
                definition_state["label"] = definition_state["group"][-1]
            else:
                if type(state_spec.get("present")) is not bool:
                    raise ValueError(f"{name}: an event state declares present: true or false")
                definition_state.update(present=state_spec["present"],
                                        label="present" if state_spec["present"] else "absent")
                extra -= {"present"}
            if extra:
                raise ValueError(f"{name}: unsupported state options {sorted(extra)}")
            criterion = {"state": definition_state, "outcome_group": _group(name, "outcome", outcome_spec)}
            yield _measurement_request(estimator, name, (), criterion, definition.group_axes,
                                       tuple(dict.fromkeys((state.key, outcome.key))))
        else:
            if set(run) - {"estimator", "x", "y", "method"}:
                raise ValueError(f"{name}: a correlation takes only x, y and method")
            method = run.get("method", "pearson")
            if method not in ("pearson", "spearman"):
                raise ValueError(f"{name}: correlation method must be pearson or spearman")
            x = _parent(name, "x", run.get("x"), prior, observables)
            y = _parent(name, "y", run.get("y"), prior, observables)
            groups = _group(name, "x", run["x"]), _group(name, "y", run["y"])
            if x.key == y.key and groups[0] == groups[1]:
                raise ValueError(f"{name}: a correlation pairs two different observables")
            if any(set(run[axis]) - {"estimator", "run", "group"} for axis in ("x", "y")):
                raise ValueError(f"{name}: correlated observables take only estimator, run and group")
            yield _measurement_request(estimator, name, (), {"method": method, "x_group": groups[0],
                                                              "y_group": groups[1]},
                                       definition.group_axes, tuple(dict.fromkeys((x.key, y.key))))


def _displacement_requests(runs):
    for name, run in runs.items():
        if not isinstance(run, dict):
            raise ValueError(f"{name}: expected a displacement run mapping")
        estimator = run.get("estimator")
        if estimator not in ("single_origin_msd", "multi_origin_msd", "diffusion_coefficient"):
            raise ValueError(f"{name}: unknown displacement estimator")
        diffusion = estimator == "diffusion_coefficient"
        allowed = {"estimator", "anchors", "axis", "grouping", "budget_bytes"}
        if diffusion:
            allowed.add("fit_window_ps")
        if set(run) - allowed:
            raise ValueError(f"{name}: unsupported displacement options {sorted(set(run) - allowed)}")
        axis, grouping = run.get("axis", "z"), run.get("grouping", "leaflet")
        if axis not in ("x", "y", "z") or grouping not in ("leaflet", "molecular_type"):
            raise ValueError(f"{name}: expected axis x, y or z and leaflet or molecular_type grouping")
        anchors = run.get("anchors")
        if not isinstance(anchors, str) or not anchors.strip():
            raise ValueError(f"{name}: displacement requires a bound anchors selection")
        budget = run.get("budget_bytes", 64 << 20)
        if type(budget) is not int or budget < 4096:
            raise ValueError(f"{name}: budget_bytes must be an integer of at least 4096")
        options = {"axis": axis, "leaflets": "fixed"}
        if diffusion:
            from ..contracts.measurements import diffusion_fit_window

            options["fit_window_ps"] = diffusion_fit_window(run.get("fit_window_ps"))
        groups = ("leaflet",) if grouping == "leaflet" else ("molecular_type", "leaflet")
        yield _measurement_request(estimator, name, (SelectionInput("anchors", anchors, "validated_msd_source", False),),
                                   options, groups, resources={"budget_bytes": budget})


def _distribution_requests(runs):
    """Bind ordered physical grids and explicitly named reference/selection roles."""
    from math import prod

    for name, run in runs.items():
        if not isinstance(run, dict):
            raise ValueError(f"{name}: expected a distribution run mapping")
        estimator = run.get("estimator")
        ranks = {"density_1d": 1, "density_2d": 2, "density_3d": 3, "rdf": 1}
        if estimator not in ranks:
            raise ValueError(f"{name}: expected one of {tuple(ranks)}")
        rdf = estimator == "rdf"
        rank = ranks[estimator]
        budget = run.get("budget_bytes", 64 << 20)
        if type(budget) is not int or budget < 4096:
            raise ValueError(f"{name}: budget_bytes must be an integer of at least 4096")
        edges = run.get("edges_A")
        if (not isinstance(edges, (tuple, list)) or len(edges) != rank
                or any(not isinstance(axis, (tuple, list)) or len(axis) < 2 for axis in edges)):
            raise ValueError(f"{name}: edges_A needs {rank} ordered arrays of at least two edges")
        cells = prod(len(axis) - 1 for axis in edges)
        roles = 6 if rdf else 3 if rank == 1 else 2
        if (cells * (10 if rank == 3 else 8) > budget // 4
                or cells * 10 * roles > 1 << 20):
            raise ValueError(f"{name}: distribution grid exceeds the budget for one evidence row. "
                             "Use fewer bins or raise budget_bytes")
        if (any(type(x) not in (int, float) or not -1e12 < x < 1e12 for axis in edges for x in axis)
                or any(left >= right for axis in edges for left, right in zip(axis, axis[1:]))):
            raise ValueError(f"{name}: edges_A must be finite, strictly increasing Å coordinates")
        options = {"edges_A": [[float(x) for x in axis] for axis in edges]}

        def selection(role, required=True):
            expression = run.get(role)
            if not isinstance(expression, str) or not expression.strip():
                raise ValueError(f"{name}: requires a {role} selection")
            return SelectionInput(role, expression, "source", required)

        if rdf:
            if edges[0][0] < 0:
                raise ValueError(f"{name}: radial edges start at a nonnegative radius")
            mode = run.get("reference")
            if mode not in ("bulk", "aqueous"):
                raise ValueError(f"{name}: RDF reference must be bulk or aqueous")
            options["reference"] = mode
            options["partner_name"] = run.get("partner_name", "partner")
            if not isinstance(options["partner_name"], str) or not options["partner_name"].strip():
                raise ValueError(f"{name}: partner_name must be a nonempty scientific label")
            selections = (selection("target"), selection("partner", False))
            grouping = ("reference", "partner")
            allowed = {"target", "partner", "partner_name"}
            if mode == "aqueous":
                width = run.get("half_width_A")
                axis = run.get("axis", "z")
                if type(width) not in (int, float) or not 0 < width < 1e12 or axis not in ("x", "y", "z"):
                    raise ValueError(f"{name}: aqueous reference needs positive half_width_A and axis x, y or z")
                options.update(half_width_A=float(width), axis=axis)
                selections += (selection("membrane"),)
                allowed |= {"membrane", "half_width_A", "axis"}
        else:
            mode = run.get("reference", "box_center")
            axis = run.get("axis", "z")
            weighting = run.get("weighting", "number")
            group = run.get("grouping", "selection")
            leaflets = run.get("leaflets", False)
            if (mode not in ("box_center", "membrane", "domain_pair") or axis not in ("x", "y", "z")
                    or weighting not in ("number", "mass") or group not in ("selection", "molecular_type")
                    or type(leaflets) is not bool
                    or leaflets and (group != "molecular_type" or rank == 3)):
                raise ValueError(f"{name}: unsupported Cartesian density reference, axis, weighting or grouping")
            if rank != 1 and axis != "z":
                raise ValueError(f"{name}: 2D and 3D density grids use ordered x, y and optional z")
            options.update(reference=mode, axis=axis, weighting=weighting)
            selections = (selection("population", False),)
            grouping = (group, "leaflet") if leaflets else (group,)
            allowed = {"population", "axis", "weighting", "grouping", "leaflets"}
            if mode == "membrane" and group == "selection":
                selections += (selection("membrane"),)
                allowed.add("membrane")
            if mode == "domain_pair":
                domains = run.get("domain_pair")
                if (rank != 2 or not isinstance(domains, (list, tuple)) or len(domains) != 2
                        or any(not isinstance(expr, str) or not expr.strip() for expr in domains)
                        or "direction_xy" in run):
                    raise ValueError(f"{name}: domain_pair requires 2D density and two ordered domain selections")
                selections += tuple(SelectionInput(role, expr, "source") for role, expr in
                                    zip(("domain_first", "domain_second"), domains, strict=True))
                allowed.add("domain_pair")
            if "direction_xy" in run:
                direction = run["direction_xy"]
                if (rank != 2 or not isinstance(direction, (tuple, list)) or len(direction) != 2
                        or any(type(x) not in (int, float) or not -1e12 < x < 1e12 for x in direction)
                        or max(map(abs, direction)) < 1e-12):
                    raise ValueError(f"{name}: direction_xy requires a nonzero finite vector and a 2D grid")
                options["direction_xy"] = [float(x) for x in direction]
                allowed.add("direction_xy")
        unknown = set(run) - allowed - {"estimator", "edges_A", "reference", "budget_bytes"}
        if unknown:
            raise ValueError(f"{name}: unsupported distribution options {sorted(unknown)}")
        yield _measurement_request(estimator, name, selections, options, grouping, resources={"budget_bytes": budget})


def measurement_requests(cfg: dict) -> tuple[MeasurementRequest, ...]:
    """Expand checked APL and exact named SASA requests from the existing YAML."""
    from ..contracts.sasa import ELIGIBLE_ATOMS, SASA_DEFAULTS, sasa_algorithm
    from .validation import validate_measurement_requests

    requests = []
    spec = analysis_spec(cfg, "membrane")
    # Partial in-memory plans may omit selectors. The YAML validator requires
    # a headgroup selection before an enabled membrane job is runnable.
    if area_per_lipid_enabled(cfg) and "headgroup_selection" in spec:
        requests.append(_measurement_request(
            "area_per_lipid", DEFAULT_INSTANCE_ID,
            (SelectionInput("headgroups", spec.get("headgroup_selection"), "source"),),
            {"axis": str(spec.get("axis", "z")).lower()}, ("leaflet",),
        ))

    sasa_runs = analysis_runs(cfg, "sasa")
    surface = {}
    for run in sasa_runs:
        spec = run.spec
        target = spec.get("target_selection") or spec.get("selection") or cfg.get("selections", {}).get("protein")
        occluder = spec.get("occluder_selection") or target
        selectors = (SelectionInput("target", target, "source"),
                     SelectionInput("occluder", occluder, "source"))
        criterion = {**SASA_DEFAULTS, **{name: spec[name] for name in (
            "algorithm", "periodic", "probe_radius_A", "element_radii_A",
            "n_points", "n_slices", "atom_sasa_expected_matches",
        ) if spec.get(name) is not None}}
        criterion["algorithm"] = sasa_algorithm(criterion["algorithm"])
        criterion["probe_radius_A"] = float(criterion["probe_radius_A"])
        if "element_radii_A" in criterion:
            criterion["element_radii_A"] = {str(k).upper(): float(v) for k, v in criterion["element_radii_A"].items()}
        grouping = spec.get("grouping") or "residue"
        if grouping not in {"residue", "molecular_type"}:
            raise ValueError(f"SASA run {run.run_id}: invalid grouping")
        criterion["eligible_atoms"] = spec.get("eligible_atoms") or "all"
        if criterion["eligible_atoms"] not in ELIGIBLE_ATOMS:
            raise ValueError(f"SASA run {run.run_id}: eligible_atoms must be one of {ELIGIBLE_ATOMS}")
        surface[run.run_id] = _measurement_request(
            "sasa", run.run_id, selectors, criterion,
            ("chain", "residue") if grouping == "residue" else ("molecular_type",),
        )
    requests.extend(surface.values())
    for run in sasa_runs:
        reference = run.spec.get("reference_run")
        if reference is None:
            continue
        if not isinstance(reference, str) or reference not in surface or reference == run.run_id:
            raise ValueError(f"SASA run {run.run_id}: unknown/self reference_run {reference!r}")
        observed = surface[run.run_id]
        isolated = surface[reference]
        requests.append(_measurement_request(
            "sasa_burial", run.run_id, observed.selections, {}, observed.grouping,
            (isolated.key, observed.key),
        ))
    requests.extend(_geometry_requests(analysis_spec(cfg, "geometry").get("runs", {})))
    for estimator in ("rmsd", "radius_of_gyration", "shape_anisotropy", "dssp", "rmsf"):
        for name, options in analysis_spec(cfg, estimator).get("runs", {}).items():
            definition = estimator_definition(estimator)
            criteria = {key: value for key, value in options.items() if key != "selection"}
            if estimator in {"radius_of_gyration", "shape_anisotropy"}:
                if criteria.setdefault("weights", "mass") not in {"mass", "equal"}:
                    raise ValueError(f"{name}: gyration weights must be mass or equal")
                if type(criteria.setdefault("periodic", True)) is not bool:
                    raise ValueError(f"{name}: gyration periodic flag must be boolean")
                if criteria["periodic"]:
                    criteria["reconstruction"] = RECONSTRUCTION
            elif estimator == "rmsf" and criteria.setdefault("sites", "ca") not in {"ca", "selected"}:
                raise ValueError(f"{name}: RMSF sites must be ca or selected")
            elif estimator == "dssp":
                if not isinstance(criteria.get("backend_version"), str):
                    raise ValueError(f"{name}: DSSP needs its exact mkdssp backend_version")
                criteria["reconstruction"] = RECONSTRUCTION
            selections = (SelectionInput("measurement", options["selection"], definition.coordinate_role),)
            grouping = ("chain", "residue") if estimator == "dssp" else definition.group_axes
            requests.append(_measurement_request(estimator, name, selections, criteria, grouping))
    requests.extend(_membrane_requests(analysis_spec(cfg, "membrane")))
    requests.extend(_displacement_requests(analysis_spec(cfg, "displacement").get("runs", {})))
    requests.extend(_distribution_requests(analysis_spec(cfg, "distributions").get("runs", {})))
    requests.extend(_contact_requests(analysis_spec(cfg, "contacts").get("runs", {})))
    requests.extend(_contact_requests(analysis_spec(cfg, "hydrogen_bonds").get("runs", {}), "hydrogen_bonds"))
    requests.extend(_derived_requests(analysis_spec(cfg, "derived").get("runs", {}), requests))
    result = tuple(requests)
    validate_measurement_requests(result)
    return result


@dataclass(frozen=True)
class BoundMeasurement:
    """Topology-local grouping and selection receipt for one configured request."""

    selections: tuple[ResolvedSelection, ...]
    fingerprint: str
    topology_id: str
    grouping_id: str


def bind_measurement_selections(universe, requests, *, species_anchors=None):
    """Bind selections and declared groups on one topology without sampling frames.

    Whole-leaflet requests require #360 to supply eligible bonded anchors and
    leaflet support before evidence can be produced. #361 supplies anchors
    when selecting the bonded-lipid SASA grouping. Current SASA is residue-level.
    """
    from ..core.molecules import build_identity_table

    from .validation import validate_measurement_requests

    validate_measurement_requests(requests)
    selected = {}
    expressions = {}
    for request in requests:
        for selection in request.selections:
            if selection not in selected:
                if selection.expression not in expressions:
                    expressions[selection.expression] = universe.select_atoms(selection.expression).indices
                atoms = expressions[selection.expression]
                if selection.required and not len(atoms):
                    raise ValueError(f"Required selection {selection.id!r} matched zero atoms: {selection.expression}")
                selected[selection] = atoms
    roles = {}
    for selection, atoms in selected.items():
        roles[selection.id] = np.union1d(roles.get(selection.id, np.empty(0, np.int64)), atoms)
    table = build_identity_table(universe, roles, species_anchors=species_anchors)
    bound = {}
    for selection, atoms in selected.items():
        atoms.flags.writeable = False
        bound[selection] = ResolvedSelection(
            selection, table.topology_id, atoms, _scientific_digest({
                "topology": table.topology_id, "selection": asdict(selection), "atoms": atoms.tolist(),
            }),
        )
    selections_by_key = {request.key: tuple(bound[item] for item in request.selections)
                         for request in requests}
    by_key = {}
    for request in requests:
        selection_receipt = selections_by_key[request.key]
        by_key[request.key] = BoundMeasurement(selection_receipt, _scientific_digest({
            "request": asdict(request.key), "grouping": table.grouping_id,
            "selections": [item.fingerprint for item in selection_receipt],
            "dependency_selections": [[item.fingerprint for item in selections_by_key[dependency]]
                                      for dependency in request.dependencies],
        }), table.topology_id, table.grouping_id)
    return table, by_key
