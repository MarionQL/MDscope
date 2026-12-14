"""Expand the ``analyses`` section into exact canonical measurement requests.

Every run reaches this module through ``config.normalize.analysis_runs``:
checked against its estimator's options in ``config.options``, with family
defaults applied and named selections expanded. The expanders here apply the
estimator defaults and build one canonical request per enabled run. A run
name is part of the measurement key and of its path ``family.estimator.run``;
display and resource settings stay outside the scientific fingerprint.
"""
from __future__ import annotations

from copy import deepcopy
from dataclasses import asdict, dataclass, replace
from hashlib import sha256
import json

import numpy as np
from numpy.typing import NDArray

from ..contracts.measurements import (
    CONTACT_OBSERVABLES, DSSP_STATES, EVENT_ROLES, GROUPED_PERSISTENCE, SINGLE_ROLE_OBSERVABLES, STATE_ROLES,
    FACE_SPACING, SELECTION_CENTER, CoordinateRole, GapPolicy, MeasurementKey, estimator_definition, family_estimators,
    residence_refusal,
)
from ..core.grids import POLICY as GRID_POLICY, aligned, covered_bins, in_plane_rotation
from ..core.periodic import RECONSTRUCTION
from .normalize import analysis_runs, fit_library, parse_path, regular_axis, regular_edges
from .options import ANALYSES, RDF_AUTOMATIC_STOP_A, SHARED_ESTIMATORS, declared


def _validate_path_component(value: str, field: str) -> str:
    value = str(value)
    if not value or value in {".", ".."} or "/" in value or "\\" in value:
        raise ValueError(
            f"{field} must be a non-empty filesystem-safe name without / or \\"
        )
    return value


def pin_dssp_versions(cfg: dict, *, discover: bool = True) -> dict:
    """Return an exact configuration without changing its authored document.

    Only active DSSP runs lacking an explicit version need discovery. The
    executable is queried once, and the exact string enters request identity.
    Execution and saved-only CLI commands use a previously resolved document.
    """
    missing = {run.name for run in analysis_runs(cfg)
               if run.estimator == "dssp" and run.enabled and "backend_version" not in run.options}
    if not missing:
        return cfg
    if not discover:
        raise ValueError("DSSP backend version is not pinned; run mdscope resolve CONFIG "
                         "--output RESOLVED_CONFIG in the measurement environment and use that YAML")
    from ..core.dssp_backend import mkdssp_backend

    _, version = mkdssp_backend()
    resolved = deepcopy(cfg)
    named = resolved["analyses"]["structure"]["dssp"]
    for name in missing:
        named[name] = {**named[name], "backend_version": version}
    return resolved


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


# Family membership comes from the measurement catalog. Estimators reduced from
# one exact geometric search of left × right atoms (analyses/contacts) are
# physical pairs where their evidence carries pair eligibility, and target ×
# partner coordination otherwise; the shared-entity bridge is its own reduction.
CONTACT_ESTIMATORS = frozenset(family_estimators("contacts"))
_BRIDGE = frozenset({"shared_entity_bridge_occupancy"})


def _pairs(family):
    return frozenset(name for name in family
                     if "pair_eligibility" in estimator_definition(name).required_evidence_roles)


PAIR_ESTIMATORS = _pairs(CONTACT_ESTIMATORS)
COORDINATION_ESTIMATORS = CONTACT_ESTIMATORS - PAIR_ESTIMATORS - _BRIDGE
# Chemically qualified triplets (analyses/hydrogen_bonds) feed the same pair
# and partner reductions; only the unique-partner count is a coordination.
HBOND_ESTIMATORS = frozenset(family_estimators("hydrogen_bonds"))
HBOND_PAIR_ESTIMATORS = _pairs(HBOND_ESTIMATORS)
# Selection-wide totals and residue/type participation profiles: a union partner axis.
_PARTICIPATION_ESTIMATORS = frozenset({"hydrogen_bond_count"})
# Estimators grouped by a pair of molecular types.
_TYPE_PAIR_ESTIMATORS = frozenset(
    name for name in CONTACT_ESTIMATORS | HBOND_ESTIMATORS
    if estimator_definition(name).group_axes == ("reference_type", "partner_type"))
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


# A molecular axis is the minimum-image vector between two ordered endpoint
# centers; a reference is an explicit source-frame ``axis``; each request
# measures one declared component. Options: config.options.ANALYSES["geometry"].
_GEOMETRY_OPTIONS = ANALYSES["geometry"].estimators


def _geometry_requests(runs):
    """Expand named source geometry with explicit ordered site expressions."""
    for item in runs:
        estimator, name, run = item.estimator, item.path, item.options
        definition = estimator_definition(estimator)
        options = {key: value for key, value in run.items() if key != "sites"}
        # A vector is two ordered endpoints (tail, head) or one selection's sequence-oriented principal axis.
        per_vector = 2
        if "vector" in _GEOMETRY_OPTIONS[estimator]:
            if options.setdefault("vector", declared("geometry", estimator, "vector")) not in {"endpoints",
                                                                                               "principal"}:
                raise ValueError(f"{name}: vector must be endpoints or principal")
            per_vector = 1 if options["vector"] == "principal" else 2
        expected = (2 * per_vector if estimator == "signed_axis_crossing_angle"
                    else 4 if estimator in {"dihedral_angle", "conformational_categories"}
                    else 1 if estimator == "spatial_span" else 2)
        if estimator == "orientation_relative_to_reference":
            if options.setdefault("reference", declared("geometry", estimator, "reference")) not in {"axis", "sites"}:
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
            resources["budget_bytes"] = options.pop("budget_bytes", declared("geometry", estimator, "budget_bytes"))
            if type(resources["budget_bytes"]) is not int or resources["budget_bytes"] < 256:
                raise ValueError(f"{name}: invalid nearest-distance scratch budget")
        if estimator == "relative_position":
            frame = options.setdefault("frame", declared("geometry", estimator, "frame"))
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
            axis = np.asarray(options.setdefault("axis", declared("geometry", estimator, "axis")), dtype=float)
            if axis.shape != (3,) or not np.isfinite(axis).all() or not np.any(axis):
                raise ValueError(f"{name}: expected a finite nonzero source-frame axis")
        if estimator == "orientation_relative_to_reference":
            if options.setdefault("convention", declared("geometry", estimator, "convention")) not in {"directed",
                                                                                                       "axial"}:
                raise ValueError(f"{name}: invalid orientation convention")
            if options.setdefault("output", declared("geometry", estimator, "output")) not in {"angle", "cosine"}:
                raise ValueError(f"{name}: invalid angular output")
        if type(options.setdefault("planar", declared("geometry", estimator, "planar"))
                if estimator == "projected_endpoint_displacement"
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
        yield _measurement_request(estimator, item.name, selections, options, definition.group_axes,
                                   resources=resources)


# Version of the shared periodic leaflet rule (``analyses.membrane._periodic_bands``).
LEAFLET_GEOMETRY = "periodic-marker-bands/solvent-gap"


def _membrane_requests(runs):
    """Expand named membrane runs under ``analyses.membrane``.

    Area per lipid projects its headgroup ``anchors`` onto whole leaflets
    along ``axis``. Order runs declare their C–H carbon
    sites and an explicit ``leaflets`` cohort policy (``dynamic`` or
    ``fixed``). Surface-distance runs declare the target, the
    ``surface`` (``lower``, ``upper`` or ``midplane``), the ``sign``
    (``axis``, or ``outward`` from the bilayer for a leaflet surface) and
    residue or whole-selection grouping.
    """
    for item in runs:
        estimator, name, run = item.estimator, item.path, item.options
        options = {key: value for key, value in run.items() if key != "budget_bytes"}
        options["axis"] = options.get("axis", declared("membrane", estimator, "axis"))
        if options["axis"] not in {"x", "y", "z"}:
            raise ValueError(f"{name}: axis must be x, y or z")
        if estimator == "area_per_lipid":
            # The projected-leaflet selection role keeps its canonical id, headgroups.
            yield _measurement_request(estimator, item.name, (SelectionInput("headgroups", run["anchors"], "source"),),
                                       {"axis": options["axis"]}, ("leaflet",))
            continue
        options["leaflet_geometry"] = LEAFLET_GEOMETRY
        resources = {"budget_bytes": run.get("budget_bytes", declared("membrane", estimator, "budget_bytes"))}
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
            radius = options.setdefault("radius_A", declared("membrane", estimator, "radius_A"))
            neighbors = options.setdefault("min_neighbors", declared("membrane", estimator, "min_neighbors"))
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
            target_grouping = options.pop("grouping", declared("membrane", estimator, "grouping"))
            if target_grouping not in {"residue", "selection"}:
                raise ValueError(f"{name}: grouping must be residue or selection")
            grouping = ("residue", "surface") if target_grouping == "residue" else ("surface",)
            options["reconstruction"] = RECONSTRUCTION
        if estimator in ("thickness", "signed_surface_distance"):
            options["face_spacing"] = FACE_SPACING  # heights and periods are multiples of the face spacing
        yield _measurement_request(estimator, item.name, selections, options, grouping, resources=resources)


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
    for item in runs:
        estimator, name, spec = item.estimator, item.path, item.options
        if estimator not in supported:
            raise ValueError(f"{name}: unsupported {family} estimator")
        options = {k: v for k, v in spec.items() if k not in {"reference", *roles}}
        if hbonds:
            options.setdefault("cutoff_A", declared(family, estimator, "cutoff_A"))
            angle = options.setdefault("angle_deg", declared(family, estimator, "angle_deg"))
            if type(angle) not in (int, float) or not 0 < angle < 180:
                raise ValueError(f"{name}: angle_deg must be a D–H···A angle in (0, 180) degrees")
        cutoff = options.get("cutoff_A")
        if type(cutoff) not in (int, float) or not 0 < cutoff < np.inf:
            raise ValueError(f"{name}: contact detection requires a positive finite cutoff in Å")
        if type(options.setdefault("inclusive", declared(family, estimator, "inclusive"))) is not bool:
            raise ValueError(f"{name}: inclusive must be boolean")
        # A search's own frame budget, divided among its live allocations (contacts.pairs.budget_shares).
        resources = {"budget_bytes": options.pop("budget_bytes", declared(family, estimator, "budget_bytes"))}
        if type(resources["budget_bytes"]) is not int or resources["budget_bytes"] < 4096:
            raise ValueError(f"{name}: contact scratch budget must be at least 4096 bytes")
        if options.setdefault("chemistry", "hydrogen_bond" if hbonds
                              else declared(family, estimator, "chemistry")) not in (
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
            if not isinstance(spec["reference"], str):
                raise ValueError(f"{name}: a matched local reference is an atom selection")
            selections += (SelectionInput("reference", spec["reference"], "source"),)
        yield _measurement_request(estimator, item.name, selections, options, grouping, resources=resources)


def measurement_path(request) -> str:
    """The path ``family.estimator.run`` of a request: its catalog family, or hydrogen_bonds for the
    H-bond-qualified variant of a shared contact estimator."""
    key = request.key
    family = estimator_definition(key.estimator_id).family
    if key.estimator_id in SHARED_ESTIMATORS and dict(request.criterion_values).get("chemistry") == '"hydrogen_bond"':
        family = "hydrogen_bonds"
    return f"{family}.{key.estimator_id}.{key.run_id}"


def _parent(where, role, path, index, allowed):
    """The exact enabled parent request a run names by its measurement path."""
    family, estimator, _ = parse_path(path, f"{where}.{role}")
    if family == "derived":
        raise ValueError(f"{where}: {role} names {path}, a derived run; derived runs reduce saved frame evidence, "
                         "never another derived run")
    if estimator not in allowed:
        raise ValueError(f"{where}: {role} cannot use {estimator}; supported: {sorted(allowed)}")
    if path in index.disabled:
        raise ValueError(f"{where}: {role} parent {path} is disabled; enable it or remove this run")
    if path not in index.requests:
        from difflib import get_close_matches

        close = get_close_matches(path, list(index.requests), n=1)
        raise ValueError(f"{where}: {role} parent {path} is not configured"
                         + (f" (did you mean {close[0]}?)" if close else ""))
    return index.requests[path]


@dataclass(frozen=True)
class _Index:
    """Configured requests by measurement path, and the paths of disabled runs."""

    requests: dict
    disabled: frozenset


def _group(name, role, spec):
    group = spec.get("group")
    if not isinstance(group, (list, tuple)) or not group or not all(isinstance(x, str) and x for x in group):
        raise ValueError(f"{name}: {role} needs its exact canonical group, a list of identity labels")
    return list(group)


def _derived_requests(runs, index):
    """Expand explicit saved-only derived runs on configured parents (#355, #368).

    Episodes take ``events`` (the path of a residue × residue contact or
    H-bond occupancy run: one persistent physical target–partner pair per
    group), a physical restriction ``horizon_ps`` common to every compared
    system and an optional ``gap_ps`` (default 0). Survival is saved at its
    exact Kaplan–Meier steps; an optional ``duration_step_ps``, which divides
    the horizon, adds a regular evaluation grid. A state-conditioned mean
    pairs an explicit ``state`` (a conformational bin group, DSSP ``codes``
    with a ``label`` at one residue, or ``present`` true/false of an event
    identity) with an ``outcome`` observable group; a correlation pairs
    observables ``x`` and ``y`` with ``method`` pearson (default) or
    spearman. Each names its parent by ``measurement`` path and ``group``,
    the parent's canonical identity, matched exactly at inference.
    """
    observables = CONTACT_OBSERVABLES | set(SINGLE_ROLE_OBSERVABLES)
    for item in runs:
        estimator, name, run = item.estimator, item.path, item.options
        definition = estimator_definition(estimator)
        if estimator in ("restricted_mean_episode_duration", "event_survival_function"):
            survival = estimator == "event_survival_function"
            events = run.get("events")
            _, parent_estimator, _ = parse_path(events, f"{name}.events")
            if parent_estimator in GROUPED_PERSISTENCE:
                raise ValueError(f"{name}: {residence_refusal(parent_estimator, ())}")
            parent = _parent(name, "events", events, index, EVENT_ROLES)
            refusal = residence_refusal(parent.key.estimator_id,
                                        json.loads(dict(parent.criterion_values)["axis_kinds"]))
            if refusal:
                raise ValueError(f"{name}: {refusal}")
            horizon = run.get("horizon_ps")
            if type(horizon) not in (int, float) or not 0 < horizon < np.inf:
                raise ValueError(f"{name}: episodes need an explicit positive finite common horizon_ps")
            criterion = {"gap_ps": GapPolicy(run.get("gap_ps", declared("derived", estimator, "gap_ps"))).gap_ps,
                         "convention": "observed_span", "horizon_ps": float(horizon)}
            if survival and "duration_step_ps" in run:
                step = run["duration_step_ps"]
                if (type(step) not in (int, float) or not 0 < step <= horizon
                        or abs(horizon / step - round(horizon / step)) > 1e-9):
                    raise ValueError(f"{name}: duration_step_ps must be positive and divide horizon_ps")
                criterion["duration_step_ps"] = float(step)
            yield _measurement_request(estimator, item.name, (), criterion, definition.group_axes, (parent.key,))
        elif estimator == "state_conditioned_mean":
            state_spec, outcome_spec = run.get("state"), run.get("outcome")
            state = _parent(name, "state", state_spec["measurement"], index, STATE_ROLES)
            outcome = _parent(name, "outcome", outcome_spec["measurement"], index, observables)
            definition_state = {"group": _group(name, "state", state_spec)}
            extra = set(state_spec) - {"measurement", "group", "codes", "label", "present"}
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
            yield _measurement_request(estimator, item.name, (), criterion, definition.group_axes,
                                       tuple(dict.fromkeys((state.key, outcome.key))))
        else:
            method = run.get("method", declared("derived", estimator, "method"))
            if method not in ("pearson", "spearman"):
                raise ValueError(f"{name}: correlation method must be pearson or spearman")
            x = _parent(name, "x", run["x"]["measurement"], index, observables)
            y = _parent(name, "y", run["y"]["measurement"], index, observables)
            groups = _group(name, "x", run["x"]), _group(name, "y", run["y"])
            if x.key == y.key and groups[0] == groups[1]:
                raise ValueError(f"{name}: a correlation pairs two different observables")
            yield _measurement_request(estimator, item.name, (), {"method": method, "x_group": groups[0],
                                                                   "y_group": groups[1]},
                                       definition.group_axes, tuple(dict.fromkeys((x.key, y.key))))


def _displacement_requests(runs):
    for item in runs:
        estimator, name, run = item.estimator, item.path, item.options
        diffusion = estimator == "diffusion_coefficient"
        axis, grouping = (run.get(key, declared("displacement", estimator, key)) for key in ("axis", "grouping"))
        if axis not in ("x", "y", "z") or grouping not in ("leaflet", "molecular_type"):
            raise ValueError(f"{name}: expected axis x, y or z and leaflet or molecular_type grouping")
        anchors = run.get("anchors")
        if not isinstance(anchors, str) or not anchors.strip():
            raise ValueError(f"{name}: displacement requires a bound anchors selection")
        budget = run.get("budget_bytes", declared("displacement", estimator, "budget_bytes"))
        options = {"axis": axis, "leaflets": "fixed"}
        if diffusion:
            from ..contracts.measurements import diffusion_fit_window

            options["fit_window_ps"] = diffusion_fit_window(run.get("fit_window_ps"))
        groups = ("leaflet",) if grouping == "leaflet" else ("molecular_type", "leaflet")
        yield _measurement_request(estimator, item.name,
                                   (SelectionInput("anchors", anchors, "validated_msd_source", False),),
                                   options, groups, resources={"budget_bytes": budget})


_RANKS = {"density_1d": 1, "density_2d": 2, "density_3d": 3, "rdf": 1}
# One evidence row of a distribution holds its bins × values in at most this many bytes, whatever the budget.
EVIDENCE_ROW_BYTES = 1 << 20


def automatic_grid(request):
    """Whether ``request`` still holds automatic distribution boundaries (``measurement_requests`` without
    ``grids``): it identifies the configured run only and cannot be measured until the study resolves it."""
    return any(name == "grid" for name, _ in request.criterion_values)


def _grid_axes(estimator, name, run, rank):
    """Each grid axis: ``("edges", edges, where)``, ``("regular", spec, where)`` or ``("automatic", width, where)``.

    Explicit boundaries are ``edges_A``, an axis's ``start`` and ``stop``, or
    its (or the shared) ``extent``; any other axis is automatic. A width is the
    axis's own, else the shared ``bins.width``, else the declared default.
    RDF bins have one radial axis whose omitted ``stop`` is automatic.
    """
    edges, bins = run.get("edges_A"), run.get("bins")
    if edges is not None:
        if bins is not None:
            raise ValueError(f"{name}: set bins (regular or automatic boundaries) or edges_A (explicit edges), "
                             "not both")
        if (not isinstance(edges, (tuple, list)) or len(edges) != rank
                or any(not isinstance(axis, (tuple, list)) or len(axis) < 2 for axis in edges)):
            raise ValueError(f"{name}: edges_A needs {rank} ordered arrays of at least two edges")
        return [("edges", list(axis), f"{name}.edges_A") for axis in edges]
    fields = ANALYSES["distributions"].estimators[estimator]["bins"].fields
    bins = {} if bins is None else bins
    width = bins.get("width", fields["width"].default)
    if estimator == "rdf":
        start = bins.get("start", fields["start"].default)
        if "stop" not in bins:
            return [("automatic", (start, width), f"{name}.bins")]
        return [("regular", {"start": start, "stop": bins["stop"], "width": width}, f"{name}.bins")]
    names = (run.get("axis", declared("distributions", estimator, "axis")),) if rank == 1 else "xyz"[:rank]
    extra = sorted(set(bins) - {"width", "extent", *names})
    if extra:
        raise ValueError(f"{name}: bins sets {', '.join(extra)}, but the grid's axes are {', '.join(names)}")
    axes = []
    for axis in names:
        spec, where = bins.get(axis) or {}, f"{name}.bins.{axis}"
        bounded = {"start", "stop"} & set(spec)
        if bounded and bounded != {"start", "stop"}:
            raise ValueError(f"{where} needs both start and stop (or extent, or neither for automatic boundaries)")
        if bounded and "extent" in spec:
            raise ValueError(f"{where}: set start and stop or extent, not both")
        own = spec.get("width", width)
        extent = None if bounded else spec.get("extent", bins.get("extent"))
        if bounded:
            axes.append(("regular", {"start": spec["start"], "stop": spec["stop"], "width": own}, where))
        elif extent is not None:
            axes.append(("regular", {"start": -extent, "stop": extent, "width": own}, where))
        else:
            axes.append(("automatic", own, where))
    return axes


def _decimal(value):
    from decimal import Decimal

    return Decimal(repr(float(value)))


def _rotation(options):
    """The density kernel's in-plane rotation of a grid: ``"any"`` (set each frame), a fixed matrix, or ``None``."""
    return ("any" if options.get("reference") == "domain_pair" else
            in_plane_rotation(options["direction_xy"]) if "direction_xy" in options else None)


def _check_grid(name, estimator, options, axes):
    """Refuse grids no periodic support can resolve, before any trajectory is read.

    A grid rotated in the plane is square unless its direction is a cell
    axis, so it is automatic on both axes or on neither; an automatic RDF
    needs one shell between its start and ``RDF_AUTOMATIC_STOP_A``.
    """
    automatic = [kind == "automatic" for kind, _, _ in axes]
    if not any(automatic):
        return
    if estimator == "rdf":
        start, width = (_decimal(value) for value in axes[0][1])
        if start + width > _decimal(RDF_AUTOMATIC_STOP_A):
            raise ValueError(f"{name}: no {width} Å shell from {start} Å fits below the {RDF_AUTOMATIC_STOP_A:g} Å "
                             "automatic cutoff; set bins.stop, a smaller bins.start or width")
        return
    rotation = _rotation(options)
    if rotation is not None and not aligned(rotation) and not all(automatic):
        raise ValueError(f"{name}: a rotated 2D grid has automatic boundaries on both axes or on neither")


def _boundary(value, width, where, start=0):
    """A resolved boundary, refused unless its float reads back as the same decimal: otherwise the grid would
    not be a whole number of its widths when read again (a width, or an RDF start, written with ~17 significant
    digits). An RDF stop is ``start + k·width``, so its start is named whenever it is not zero."""
    if _decimal(float(value)) != value:
        boundary = (f"{start} Å + {(value - start).normalize():f} Å = {value} Å" if start else f"{value} Å")
        written = "bins.start and bins.width" if start else "bins.width"
        raise ValueError(f"{where}: the automatic boundary {boundary} is not exactly representable, so the grid "
                         f"would not be a whole number of {width} Å widths from {start or 0} Å; write {written} "
                         "with fewer digits")
    return value


def _automatic_axes(name, estimator, rank, options, axes, grids):
    """Replace automatic axes by regular axes rounded inward to the study's periodic support.

    Returns the axes and each automatic axis's limit receipt. A Cartesian axis
    is ``±n·width`` about the origin with the largest ``n`` inside its
    supported half-extent; an RDF stop is the largest ``start + k·width``
    below the supported radius (over the orthorhombic cells for an aqueous
    reference) and at most ``RDF_AUTOMATIC_STOP_A``.
    """
    from decimal import ROUND_FLOOR, Context

    exact = Context(prec=60)
    limits = []
    if estimator == "rdf":
        start, width = (_decimal(value) for value in axes[0][1])
        slab = (("xyz".index(options["axis"]), options["half_width_A"]) if options["reference"] == "aqueous"
                else None)
        limit = grids.radius(slab)
        cap = exact.divide(exact.subtract(_decimal(RDF_AUTOMATIC_STOP_A), start), width)
        below = exact.divide(exact.subtract(_decimal(limit.value), start), width)
        steps = min(cap.to_integral_value(ROUND_FLOOR), below.to_integral_value(ROUND_FLOOR))
        if steps == below:
            steps -= 1  # the search admits radii strictly below its limit
        if steps < 1:
            raise ValueError(f"{name}: no {width} Å shell from {start} Å fits below the {limit.value:.4g} Å radius "
                             f"every periodic cell admits ({limit.replica}); set a smaller bins.start or width")
        stop = _boundary(exact.add(start, exact.multiply(steps, width)), width, axes[0][2], start)
        limits.append(limit.receipt("r"))
        return [("regular", {"start": float(start), "stop": float(stop), "width": float(width)},
                 axes[0][2])], limits
    rotation = _rotation(options)
    source = ("xyz".index(options["axis"]),) if rank == 1 else tuple(range(rank))
    supported = grids.cartesian(source, rank, rotation)
    resolved = []
    for (kind, value, where), limit, axis in zip(axes, supported, ("xyz"[i] for i in source), strict=True):
        if kind != "automatic":
            resolved.append((kind, value, where))
            continue
        width = _decimal(value)
        steps = exact.divide(_decimal(limit.value), width).to_integral_value(ROUND_FLOOR)
        if rotation is not None and not isinstance(rotation, str) and not aligned(rotation):
            # The outermost bins, at the edges the kernel will hold, inside both smallest cell lengths.
            lengths = grids.lengths(source)
            while steps >= 1 and not covered_bins(
                    [np.array([float(-steps * width), float(-steps * width + width),
                               float(steps * width - width), float(steps * width)])] * 2,
                    lengths, rotation).all():
                steps -= 1
        if steps < 1:
            raise ValueError(f"{where}: the supported ±{limit.value:.4g} Å ({limit.constraint} of {limit.replica}) "
                             f"holds no {width} Å bin; set a finer width or explicit boundaries")
        half = _boundary(exact.multiply(steps, width), width, where)
        resolved.append(("regular", {"start": float(-half), "stop": float(half), "width": float(width)}, where))
        limits.append(limit.receipt(axis))
    return resolved, limits


def _grid_spec(axes):
    """The canonical authored grid of a run with automatic boundaries: each automatic axis's width (and RDF
    start and cap), each explicit axis's regular boundaries or edges."""
    spec = []
    for kind, value, where in axes:
        if kind == "automatic":
            start, width = value if isinstance(value, tuple) else (None, value)
            spec.append({"automatic": {"width": float(width), **({} if start is None else {
                "start": float(start), "limit_A": RDF_AUTOMATIC_STOP_A})}})
        elif kind == "regular":
            start, width, count = regular_axis(value, where)
            spec.append({"regular": {"start": float(start), "stop": float(start + count * width),
                                     "width": float(width)}})
        else:
            spec.append({"edges_A": [float(x) for x in value]})
    return {"policy": GRID_POLICY, "axes": spec}


def _distribution_requests(runs, grids=None, records=None):
    """Bind ordered physical grids and explicitly named reference/selection roles.

    A run whose axes are all explicit carries its edges. A run with automatic
    boundaries carries its authored grid (``automatic_grid``) unless ``grids``,
    the study's periodic support (``core.grids.GridSupport``), resolves them:
    then it carries exactly the edges an explicit run of the same grid would,
    so both have one scientific identity, and ``records`` receives the run's
    resolution receipt by path.
    """
    from math import prod

    for item in runs:
        estimator, name, run = item.estimator, item.path, item.options
        rdf = estimator == "rdf"
        rank = _RANKS[estimator]
        budget = run.get("budget_bytes", declared("distributions", estimator, "budget_bytes"))

        def selection(role, required=True):
            expression = run.get(role)
            if not isinstance(expression, str) or not expression.strip():
                raise ValueError(f"{name}: requires a {role} selection")
            return SelectionInput(role, expression, "source", required)

        options = {}
        if rdf:
            mode = run.get("reference")
            if mode not in ("bulk", "aqueous"):
                raise ValueError(f"{name}: RDF reference must be bulk or aqueous")
            options["reference"] = mode
            options["partner_name"] = run.get("partner_name", declared("distributions", estimator, "partner_name"))
            if not isinstance(options["partner_name"], str) or not options["partner_name"].strip():
                raise ValueError(f"{name}: partner_name must be a nonempty scientific label")
            selections = (selection("target"), selection("partner", False))
            grouping = ("reference", "partner")
            allowed = {"target", "partner", "partner_name"}
            if mode == "aqueous":
                width = run.get("half_width_A")
                axis = run.get("axis", declared("distributions", estimator, "axis"))
                if type(width) not in (int, float) or not 0 < width < 1e12 or axis not in ("x", "y", "z"):
                    raise ValueError(f"{name}: aqueous reference needs positive half_width_A and axis x, y or z")
                options.update(half_width_A=float(width), axis=axis)
                selections += (selection("membrane"),)
                allowed |= {"membrane", "half_width_A", "axis"}
        else:
            mode, axis, weighting, group, leaflets = (
                run.get(key, declared("distributions", estimator, key))
                for key in ("reference", "axis", "weighting", "grouping", "leaflets"))
            if (mode not in ("box_center", "membrane", "domain_pair", "selection") or axis not in ("x", "y", "z")
                    or weighting not in ("number", "mass") or group not in ("selection", "molecular_type")
                    or type(leaflets) is not bool
                    or leaflets and (group != "molecular_type" or rank == 3)):
                raise ValueError(f"{name}: unsupported Cartesian density reference, axis, weighting or grouping")
            if rank != 1 and axis != "z":
                raise ValueError(f"{name}: 2D and 3D density grids use ordered x, y and optional z")
            options.update(reference=mode, axis=axis, weighting=weighting)
            if rank == 1 or mode == "membrane":
                options["face_spacing"] = FACE_SPACING  # its period, coverage or midplane is the face spacing
            selections = (selection("population", False),)
            grouping = (group, "leaflet") if leaflets else (group,)
            allowed = {"population", "axis", "weighting", "grouping", "leaflets"}
            if mode == "membrane" and group == "selection":
                selections += (selection("membrane"),)
                allowed.add("membrane")
            if mode == "selection":
                # Translation only: the grid's origin follows the center's compact periodic centroid.
                selections += (selection("center"),)
                options["center_policy"] = SELECTION_CENTER
                allowed.add("center")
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
        unused = set(run) - allowed - {"edges_A", "bins", "reference", "budget_bytes"}
        if unused:
            raise ValueError(f"{name}: {estimator} with reference {mode!r} does not use {sorted(unused)}")
        axes = _grid_axes(estimator, name, run, rank)
        _check_grid(name, estimator, options, axes)
        automatic = any(kind == "automatic" for kind, _, _ in axes)
        limits = None
        if automatic and grids is not None:
            spec = _grid_spec(axes)
            axes, limits = _automatic_axes(name, estimator, rank, options, axes, grids)
        if automatic and grids is None:
            options["grid"] = _grid_spec(axes)
        else:
            counts = [regular_axis(value, where)[2] if kind == "regular" else len(value) - 1
                      for kind, value, where in axes]
            cells = prod(counts)
            roles = 6 if rdf else 3 if rank == 1 else 2
            fewer = ("Its automatic boundaries are never narrowed: set a coarser bins.width, a smaller bins.extent "
                     "or explicit boundaries" if limits is not None else "Use fewer bins")
            shape = " × ".join(map(str, counts))
            if cells * 10 * roles > EVIDENCE_ROW_BYTES:
                raise ValueError(f"{name}: distribution grid exceeds the fixed {EVIDENCE_ROW_BYTES >> 20} MiB limit "
                                 f"of one evidence row ({shape} bins × {roles} values); budget_bytes does not "
                                 f"change it. {fewer}")
            if cells * (10 if rank == 3 else 8) > budget // 4:
                raise ValueError(f"{name}: distribution grid needs more profile scratch ({shape} bins) than a "
                                 f"quarter of budget_bytes ({budget}). {fewer}, or raise budget_bytes")
            edges = [regular_edges(value, where) if kind == "regular" else value for kind, value, where in axes]
            if (any(type(x) not in (int, float) or not -1e12 < x < 1e12 for axis in edges for x in axis)
                    or any(left >= right for axis in edges for left, right in zip(axis, axis[1:]))):
                raise ValueError(f"{name}: edges_A must be finite, strictly increasing Å coordinates")
            if rdf and edges[0][0] < 0:
                raise ValueError(f"{name}: radial edges start at a nonnegative radius")
            options["edges_A"] = [[float(x) for x in axis] for axis in edges]
            if limits is not None and records is not None:
                records[item.path] = {"authored": spec, "edges_A": options["edges_A"],
                                      "widths_A": [float(np.diff(axis)[0]) for axis in options["edges_A"]],
                                      "limits": limits}
        request = _measurement_request(estimator, item.name, selections, options, grouping,
                                       resources={"budget_bytes": budget})
        if limits is not None and records is not None:
            records[item.path]["scientific_id"] = request.key.scientific_id
        yield request


def _structure_requests(runs, index, fits):
    """Expand ``analyses.structure``: SASA before the burial runs naming SASA parents by path.

    An RMSD or RMSF run carries its named fit's sites as its ``fit``
    selection: the alignment's exact expression is part of the scientific
    identity, while the fit's name is not.
    """
    from ..contracts.sasa import ELIGIBLE_ATOMS, sasa_algorithm

    for item in runs:
        estimator, name, spec = item.estimator, item.path, item.options
        if estimator in ("sasa", "sasa_burial"):
            continue
        definition = estimator_definition(estimator)
        criteria = {key: value for key, value in spec.items() if key not in ("selection", "fit")}
        if estimator in {"radius_of_gyration", "shape_anisotropy"}:
            if criteria.setdefault("weights", declared("structure", estimator, "weights")) not in {"mass", "equal"}:
                raise ValueError(f"{name}: gyration weights must be mass or equal")
            if type(criteria.setdefault("periodic", declared("structure", estimator, "periodic"))) is not bool:
                raise ValueError(f"{name}: gyration periodic flag must be boolean")
            if criteria["periodic"]:
                criteria["reconstruction"] = RECONSTRUCTION
        elif estimator == "rmsf" and criteria.setdefault("sites", declared("structure", estimator, "sites")) not in {
                "ca", "selected"}:
            raise ValueError(f"{name}: RMSF sites must be ca or selected")
        elif estimator == "dssp":
            if not isinstance(criteria.get("backend_version"), str):
                raise ValueError(f"{name}: DSSP needs its exact mkdssp backend_version")
            if "state_groups" in criteria:
                states = criteria["state_groups"]
                if not isinstance(states, dict) or not states or any(
                        not isinstance(label, str) or not label.strip() or not isinstance(codes, str)
                        or not codes or set(codes) - set(DSSP_STATES) or len(set(codes)) != len(codes)
                        for label, codes in states.items()):
                    raise ValueError(f"{name}: DSSP state_groups need named groups of distinct codes from {DSSP_STATES}")
                criteria["state_groups"] = {
                    label: "".join(sorted(codes, key=DSSP_STATES.index)) for label, codes in states.items()
                }
            criteria["reconstruction"] = RECONSTRUCTION
        selections = (SelectionInput("measurement", spec["selection"], definition.coordinate_role),)
        if definition.coordinate_role == "fitted":
            selections += (SelectionInput("fit", fits[spec["fit"]]["selection"], "fitted"),)
        grouping = ("chain", "residue") if estimator == "dssp" else definition.group_axes
        yield _measurement_request(estimator, item.name, selections, criteria, grouping)
    surface = {}
    for item in runs:
        if item.estimator != "sasa":
            continue
        name, spec = item.path, item.options
        target = spec["target_selection"]
        occluder = spec.get("occluder_selection") or target
        selectors = (SelectionInput("target", target, "source"),
                     SelectionInput("occluder", occluder, "source"))
        criterion = {**{key: declared("structure", "sasa", key) for key in ("algorithm", "periodic", "probe_radius_A")},
                     **{key: spec[key] for key in (
            "algorithm", "periodic", "probe_radius_A", "element_radii_A",
            "n_points", "n_slices", "atom_sasa_expected_matches",
        ) if spec.get(key) is not None}}
        criterion["algorithm"] = sasa_algorithm(criterion["algorithm"])
        criterion["probe_radius_A"] = float(criterion["probe_radius_A"])
        if "element_radii_A" in criterion:
            criterion["element_radii_A"] = {str(k).upper(): float(v) for k, v in criterion["element_radii_A"].items()}
        grouping = spec.get("grouping") or declared("structure", "sasa", "grouping")
        if grouping not in {"residue", "molecular_type"}:
            raise ValueError(f"{name}: invalid SASA grouping")
        criterion["eligible_atoms"] = spec.get("eligible_atoms") or declared("structure", "sasa", "eligible_atoms")
        if criterion["eligible_atoms"] not in ELIGIBLE_ATOMS:
            raise ValueError(f"{name}: eligible_atoms must be one of {ELIGIBLE_ATOMS}")
        surface[name] = _measurement_request(
            "sasa", item.name, selectors, criterion,
            ("chain", "residue") if grouping == "residue" else ("molecular_type",),
        )
        yield surface[name]
    index = _Index({**index.requests, **surface}, index.disabled)
    for item in runs:
        if item.estimator != "sasa_burial":
            continue
        parents = tuple(_parent(item.path, role, item.options[role], index, {"sasa"})
                        for role in ("isolated", "environment"))
        if parents[0].key == parents[1].key:
            raise ValueError(f"{item.path}: isolated and environment name the same SASA run")
        isolated, environment = parents
        yield _measurement_request("sasa_burial", item.name, environment.selections, {}, environment.grouping,
                                   (isolated.key, environment.key))


# Families expanded before ``derived``, whose runs may name any of their measurements.
_EXPANDERS = {
    "membrane": _membrane_requests, "geometry": _geometry_requests, "displacement": _displacement_requests,
    "distributions": _distribution_requests, "contacts": _contact_requests,
    "hydrogen_bonds": lambda runs: _contact_requests(runs, "hydrogen_bonds"),
}


def measurement_requests(cfg: dict, *, grids=None, records=None) -> tuple[MeasurementRequest, ...]:
    """Expand every enabled run of ``cfg["analyses"]`` into exact canonical requests.

    Runs come from the one normalization path (``config.normalize``);
    families expand in catalog order and ``derived`` last, so a derived run
    can name any configured parent by its path.

    ``grids`` is the study's periodic support (``core.grids.GridSupport``),
    which resolves automatic distribution boundaries to exact edges; without
    it such runs keep their authored grid (``automatic_grid``). ``records``
    receives each resolved run's grid receipt by path.
    """
    from .validation import validate_measurement_requests

    pinned = pin_dssp_versions(cfg)
    runs = analysis_runs(pinned)
    fits = fit_library(pinned)
    enabled = {family: [run for run in runs if run.family == family and run.enabled] for family in ANALYSES}
    index = _Index({}, frozenset(run.path for run in runs if not run.enabled))
    requests = []
    for family in ANALYSES:
        if family == "structure":
            produced = _structure_requests(enabled[family], index, fits)
        elif family == "derived":
            produced = _derived_requests(enabled[family], index)
        elif family == "distributions":
            produced = _distribution_requests(enabled[family], grids, records)
        else:
            produced = _EXPANDERS[family](enabled[family])
        for request in produced:
            requests.append(request)
            index.requests[measurement_path(request)] = request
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
