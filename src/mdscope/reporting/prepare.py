"""Plan scalar compositions over exact saved record identities."""

from collections import defaultdict
from hashlib import sha256
from math import isfinite

from ..contracts.measurements import estimator_definition
from ..contracts.outputs import ObservationState
from ..contracts.reporting import FigurePlan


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
        if row.record_kind == "replica":
            continue
        definition = estimator_definition(row.measurement.estimator_id)
        if (row.system not in rank or plan.family not in definition.allowed_figure_families
                or row.record_kind not in {"system", "contrast"}
                or row.screening_status not in {"not_applicable", "unscreened"}):
            raise ValueError("Unsupported or unconfigured saved scalar row")
        if row.record_kind == "contrast" and (row.reference_system not in rank
                                               or row.reference_system == row.system):
            raise ValueError("Unknown ordered contrast system")
        key = (row.measurement, row.group, row.metric_coordinate)
        exact = (key, row.record_kind, row.system, row.reference_system)
        if key not in plan.record_keys or exact in seen:
            raise ValueError("Duplicate or unexpected saved scalar identity")
        seen.add(exact)
        metrics[key].append(row)
    rows = []
    for key in plan.record_keys:
        selected = metrics[key]
        estimates = {row.system for row in selected if row.record_kind == "system"}
        if estimates != set(rank):
            raise ValueError(f"Incomplete saved scalar estimates for {key}")
        rows.extend(sorted(selected, key=lambda r: (r.record_kind != "system", rank[r.system],
                                                   rank.get(r.reference_system, -1))))
    return tuple(rows)
