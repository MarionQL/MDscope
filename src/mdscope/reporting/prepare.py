"""Plan scalar compositions over exact saved record identities."""

from collections import defaultdict
from hashlib import sha256
from dataclasses import dataclass
from itertools import groupby
from math import isfinite, prod

from ..contracts.measurements import estimator_definition
from ..contracts.outputs import ObservationState
from ..contracts.reporting import FigurePlan, SavedFigurePlan
from ..contracts.statistics import StatisticalRecord


def plan_figures(inventory, systems, compositions, mode):
    """Resolve exact identities using metadata alone."""
    aliases = defaultdict(list)
    for key in inventory:
        measurement, group, _ = key
        if "scalar" not in estimator_definition(measurement.estimator_id).allowed_figure_families:
            raise ValueError("Unsupported saved scalar identity")
        aliases[(measurement.estimator_id, measurement.run_id, *group)].append(key)
    assigned = set()
    ordered = []
    for name, selectors in compositions.items():
        keys = []
        for selector in selectors:
            candidates = [selector] if selector in inventory else aliases.get(selector, [])
            if len(candidates) != 1 or candidates[0] in assigned:
                raise ValueError("Unknown, ambiguous or duplicated scalar composition member")
            assigned.add(candidates[0])
            keys.append(candidates[0])
        ordered.append((name, tuple(keys)))
    ordered.extend((None, (key,)) for key in sorted(inventory.keys() - assigned, key=repr))
    for name, keys in ordered:
        groups = [keys] if mode == "combined" and name else [(key,) for key in keys]
        for members in groups:
            figure_id = (f"combined_{name}" if mode == "combined" and name else
                         "scalar_" + sha256(repr(members[0]).encode()).hexdigest()[:16])
            yield FigurePlan(figure_id, "scalar", members, tuple(systems), ("system", "contrast"),
                             True, None, scalar_composition=name)


def prepare_figure(plan, records):
    """Validate numerical support and order the records from one figure plan."""
    metrics = defaultdict(list)
    extended = isinstance(plan, SavedFigurePlan)
    history = extended and plan.geometry == "history"
    selected_keys = set(plan.record_keys)
    rank = {system: index for index, system in enumerate(plan.system_order)}
    seen = set()
    for row in records:
        if row.circular_period is not None:
            raise ValueError("Circular confidence arcs require a circular publication plan")
        if ((row.value is None) == (row.observation_status == ObservationState.OBSERVED)
                or (row.value is not None and not isfinite(row.value))):
            raise ValueError("Invalid observed scalar value")
        bounds = row.confidence_interval
        if bounds is not None and (len(bounds) != 2 or row.value is None
                                   or not all(map(isfinite, bounds)) or bounds[0] > bounds[1]):
            raise ValueError("Invalid saved confidence interval")
        if (row.uncertainty_status == "supported") != (bounds is not None):
            raise ValueError("Confidence interval disagrees with uncertainty status")
        if bounds is not None:
            if (row.confidence_level is None or not 0 < row.confidence_level < 1
                    or not row.interval_method or type(row.bootstrap_draws) is not int or row.bootstrap_draws < 1
                    or not row.resampling_algorithm):
                raise ValueError("Invalid supported uncertainty metadata")
        elif (row.uncertainty_status != "unsupported" or row.confidence_level is not None
              or row.interval_method is not None or row.bootstrap_draws != 0
              or row.resampling_algorithm is not None):
            raise ValueError("Invalid unavailable uncertainty metadata")
        if (row.record_kind == "replica") != history:
            continue
        definition = estimator_definition(row.measurement.estimator_id)
        if (row.system not in rank or plan.family not in definition.allowed_figure_families
                or row.record_kind not in ({"replica"} if history else {"system", "contrast"})
                or row.screening_status not in (
                    {"not_applicable", "unscreened", "qualified", "screened", "unresolved", "unavailable"}
                    if extended else {"not_applicable", "unscreened"})):
            raise ValueError("Unsupported or unconfigured saved scalar row")
        if row.record_kind == "contrast" and (row.reference_system not in rank
                                               or row.reference_system == row.system):
            raise ValueError("Unknown ordered contrast system")
        key = (row.measurement, row.group, row.metric_coordinate)
        exact = (key, row.record_kind, row.system, row.reference_system, row.replica)
        if key not in selected_keys or exact in seen:
            raise ValueError("Duplicate or unexpected saved scalar identity")
        seen.add(exact)
        metrics[key].append(row)
    rows = []
    for key in plan.record_keys:
        selected = metrics[key]
        estimates = {row.system for row in selected if row.record_kind == "system"}
        if not history and estimates != set(rank):
            raise ValueError(f"Incomplete saved scalar estimates for {key}")
        rows.extend(sorted(selected, key=lambda r: (r.record_kind != "system", rank[r.system],
                                                   rank.get(r.reference_system, -1), r.replica or ())))
    return tuple(rows)


def sequence_facet(measurement, group):
    """Retain each canonical chain and any saved state or partner facet."""
    if estimator_definition(measurement.estimator_id).group_axes[0] == "chain" and len(group) > 1:
        return (group[0], *group[2:])
    return (group[0].split(":", 1)[0], *group[1:])


def plan_saved_figures(inventory, systems, requests):
    """Resolve allowed shapes and exact physical slice coordinates from receipts."""
    indexed = defaultdict(list)
    for key in inventory:
        indexed[key[0]].append(key)
    ids = set()
    for request in requests:
        for plan in _saved_plans(request, indexed[request.measurement], inventory, tuple(systems)):
            if plan.id in ids:
                raise ValueError("Duplicate saved figure composition")
            ids.add(plan.id)
            yield plan


def _saved_plans(request, keys, inventory, systems):
    definition = estimator_definition(request.measurement.estimator_id)

    def make(geometry, members=(), *, axes=(), reason=None, slice_at=None):
        identifier = "saved_" + sha256(repr((request, geometry, axes, slice_at)).encode()).hexdigest()[:16]
        return SavedFigurePlan(identifier, request.family, tuple(members), systems, axes,
                               reason is None, reason, optional_diagnostic="history" if request.history else None,
                               geometry=geometry, slice_at=slice_at, category_order=request.category_order,
                               connectivity=request.connectivity)

    if request.family not in definition.allowed_figure_families:
        yield make("unavailable", reason="Figure family is incompatible with the estimator contract")
        return
    if not keys:
        yield make("unavailable", reason="Exact measurement has no saved numerical records")
        return
    if request.family == "categorical":
        known_groups = {key[1] for key in keys}
        if any(group not in known_groups for group in request.category_order):
            raise ValueError("Category order contains an unknown saved group")
        for coordinate, members in groupby(sorted(keys, key=lambda k: (repr(k[2]), k[1])), key=lambda k: k[2]):
            if any(not isinstance(value, str) for value in coordinate):
                yield make("unavailable", reason="A categorical figure needs discrete saved identities")
                return
            yield make("categories", members, axes=coordinate or ("category",))
        return
    if request.family == "pairwise":
        # A conditional state or a union alone is not a physical pair axis.
        if (definition.group_axes == ("selection", "state")
                or any(len(key[1]) < 2 for key in keys)):
            yield make("unavailable", reason="An atlas requires two exact saved pair identities")
        else:
            axes = definition.group_axes[:2]
            if len(axes) != 2:
                axes = ("First feature", "Second feature")
            yield make("atlas", sorted(keys, key=repr), axes=axes)
        return
    rank = len(definition.intrinsic_axes)
    if request.history != (definition.id == "single_origin_msd"):
        yield make("unavailable", reason="Only explicit saved single-origin histories use replica-time axes")
        return
    if any(not key[2] or any(type(v) not in (int, float) or not isfinite(v) for v in key[2]) for key in keys):
        yield make("unavailable", reason="A profile needs validated numerical coordinates")
        return
    ordered = sorted(keys, key=lambda k: (k[1], k[2]))
    if definition.family == "distributions" and rank in (2, 3):
        coordinates = {k[2] for k in ordered}
        if (any(len(c) != rank for c in coordinates)
                or len(coordinates) != prod(len({c[i] for c in coordinates}) for i in range(rank))
                or len(ordered) != len(coordinates) * len({k[1] for k in ordered})):
            raise ValueError("Spatial maps need a complete matched Cartesian grid")
        if rank == 2 and not request.slices:
            yield make("map", ordered, axes=definition.intrinsic_axes)
        elif rank == 3 and request.slices:
            for axis, at in request.slices:
                index = definition.intrinsic_axes.index(axis)
                members = [k for k in ordered if k[2][index] == at]
                axes = tuple(axis for i, axis in enumerate(definition.intrinsic_axes) if i != index)
                yield make("map", members, axes=axes, slice_at=(index, at),
                           reason=None if members else "Requested slice is not an exact saved coordinate")
        else:
            yield make("unavailable", reason="A 3D map requires explicit orthogonal slices; 2D maps use the full grid")
        return
    if request.slices or any(len(key[2]) != 1 for key in ordered):
        yield make("unavailable", reason="Incompatible ordered profile coordinates")
        return
    if "residue" in definition.group_axes:
        if any(type(k[2][0]) is not int or k[2][0] < 1 for k in ordered):
            raise ValueError("Sequence profiles need explicit positive residue positions")
        if len({(sequence_facet(key[0], key[1]), key[2]) for key in ordered}) != len(ordered):
            raise ValueError("A sequence position has competing saved identities")
        yield make("sequence", ordered, axes=("Sequence position",))
    elif rank == 1:
        axis, = definition.intrinsic_axes
        geometry = "history" if request.history else "step" if axis == "duration_ps" else "ordered"
        yield make(geometry, ordered, axes=(axis,))
    else:
        yield make("unavailable", reason="No canonical ordered axis is declared")


@dataclass(frozen=True)
class PreparedSavedFigure:
    """Validated exact records for one bounded composition."""

    plan: SavedFigurePlan
    rows: tuple[StatisticalRecord, ...]


def prepare_saved_figure(plan, records, *, budget_bytes):
    """Admit one saved figure's axes, windows and rows before rendering."""
    if 1024 * len(plan.record_keys) > budget_bytes:
        raise ValueError("Saved figure exceeds the presentation budget")
    rows = prepare_figure(plan, records)
    if not rows:
        return PreparedSavedFigure(plan, ())
    units = {row.units for row in rows}
    windows = {row.window for row in rows}
    if len(units) != 1 or len(windows) != 1:
        raise ValueError("Saved figure requires compatible units and physical windows")
    return PreparedSavedFigure(plan, rows)
