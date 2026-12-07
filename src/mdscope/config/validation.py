"""Resolved YAML validation, dispatched in the established rule order."""
from __future__ import annotations

import json
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .runs import MeasurementRequest

from .validators.inputs import validate_inputs
from .validators.structure import validate_structure
from .validators.membrane import validate_membrane, validate_lipid_contacts
from .validators.solvation import validate_solvation
from .validators.solvation import validate_hydration
from .validators.mechanisms import validate_mechanisms, validate_potassium_bridge_audit
from .validators.statistics import validate_shared_states
from .validators.plots import validate_plots
from .validators.statistics import validate_statistics
from .validators.statistics import residue_response_settings as residue_response_settings


def validate_config(cfg: dict, base: Path = Path("."), *, check_paths: bool = True) -> None:
    """Validate input paths, analysis selections and inference settings without mutating cfg."""
    validate_potassium_bridge_audit(cfg)
    validate_lipid_contacts(cfg)
    validate_inputs(cfg, base, check_paths=check_paths)
    validate_structure(cfg)
    validate_membrane(cfg)
    validate_solvation(cfg)
    validate_hydration(cfg)
    validate_mechanisms(cfg)
    validate_shared_states(cfg)
    validate_plots(cfg)
    validate_statistics(cfg)
    from .runs import measurement_requests

    measurement_requests(cfg)


def validate_measurement_requests(requests: tuple[MeasurementRequest, ...]) -> None:
    """Reject incompatible scientific roles, scope and dependency identities."""
    from ..contracts.measurements import diffusion_fit_window, estimator_definition
    from .runs import _validate_path_component

    seen = set()
    by_key = {request.key: request for request in requests}
    for request in requests:
        key = request.key
        definition = estimator_definition(key.estimator_id)
        slot = (key.estimator_id, _validate_path_component(key.run_id, "Measurement run ID"))
        if slot in seen:
            raise ValueError(f"Duplicate measurement run {slot}")
        seen.add(slot)
        if request.coordinate_role != definition.coordinate_role:
            raise ValueError(f"{slot}: incompatible coordinate role {request.coordinate_role!r}")
        if (not request.grouping or len(set(request.grouping)) != len(request.grouping)
                or any(axis not in definition.group_axes for axis in request.grouping)):
            raise ValueError(f"{slot}: incompatible grouping {request.grouping}")
        selection_ids = set()
        for selection in request.selections:
            if selection.id in selection_ids:
                raise ValueError(f"{slot}: duplicate selection role {selection.id!r}")
            selection_ids.add(selection.id)
            if selection.coordinate_role != request.coordinate_role:
                raise ValueError(f"{slot}: crossed selection coordinate role {selection.id!r}")
            if not isinstance(selection.expression, str) or not selection.expression.strip():
                raise ValueError(f"{slot}: selection {selection.id!r} requires an atom expression")
        required = {
            "projected_leaflet": {"headgroups"},
            "surface": {"target", "occluder"},
            "matched_surface": {"target", "occluder"},
        }.get(definition.criterion, set())
        if not required <= {item.id for item in request.selections if item.required}:
            raise ValueError(f"{slot}: missing required selection roles {sorted(required)}")
        criterion = dict(request.criterion_values)
        if definition.criterion == "projected_leaflet" and (
            request.grouping != ("leaflet",) or criterion.get("axis") not in {'"x"', '"y"', '"z"'}
        ):
            raise ValueError(f"{slot}: APL requires a source axis and whole-leaflet grouping")
        if definition.family == "displacement":
            fit = definition.id == "diffusion_coefficient"
            keys = {"axis", "leaflets", "fit_window_ps"} if fit else {"axis", "leaflets"}
            if (selection_ids != {"anchors"} or set(criterion) != keys
                    or criterion.get("axis") not in {'"x"', '"y"', '"z"'}
                    or criterion.get("leaflets") != '"fixed"'
                    or request.grouping not in (("leaflet",), ("molecular_type", "leaflet"))):
                raise ValueError(f"{slot}: displacement requires anchors, a lateral axis and fixed leaflet grouping")
            if fit:
                diffusion_fit_window(json.loads(criterion["fit_window_ps"]))
            budget = json.loads(dict(request.resources).get("budget_bytes", "null"))
            if type(budget) is not int or budget < 4096:
                raise ValueError(f"{slot}: displacement budget_bytes must be an integer of at least 4096")
        if len(set(request.dependencies)) != len(request.dependencies) or any(
            dependency not in by_key or dependency == key for dependency in request.dependencies
        ):
            raise ValueError(f"{slot}: invalid measurement dependency")
        if definition.family == "derived" and (
                request.selections or not 1 <= len(request.dependencies) <= 2
                or any(by_key[dependency].coordinate_role == "saved" for dependency in request.dependencies)):
            raise ValueError(f"{slot}: a derived run reduces one or two saved frame-evidence parents")
        if definition.criterion == "matched_surface":
            if (len(request.dependencies) != 2
                    or any(dependency.estimator_id != "sasa" for dependency in request.dependencies)
                    or request.dependencies[1].run_id != key.run_id):
                raise ValueError(f"{slot}: burial requires ordered isolated and environment SASA runs")
        if key.scientific_id != request.scientific_fingerprint():
            raise ValueError(f"{slot}: stale or inconsistent scientific fingerprint")
