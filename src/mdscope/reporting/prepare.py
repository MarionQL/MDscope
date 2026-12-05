"""Plan scalar compositions over exact saved record identities."""

from collections import defaultdict
from hashlib import sha256
from math import isfinite

from ..contracts.measurements import estimator_definition
from ..contracts.outputs import ObservationState
from ..contracts.reporting import FigurePlan


def plan_figures(records, systems, compositions, mode):
    """Yield deterministic scalar plans and their already-calculated rows."""
    metrics = defaultdict(list)
    seen = set()
    for row in records:
        if row.record_kind == "replica":
            continue
        definition = estimator_definition(row.measurement.estimator_id)
        if (row.system not in systems or "scalar" not in definition.allowed_figure_families
                or row.record_kind not in {"system", "contrast"}
                or row.screening_status not in {"not_applicable", "unscreened"}):
            raise ValueError("Unsupported or unconfigured saved scalar row")
        if row.record_kind == "contrast" and (row.reference_system not in systems
                                               or row.reference_system == row.system):
            raise ValueError("Unknown ordered contrast system")
        if ((row.value is None) == (row.observation_status == ObservationState.OBSERVED)
                or (row.value is not None and not isfinite(row.value))):
            raise ValueError("Invalid observed scalar value")
        bounds = row.confidence_interval
        if bounds is not None and (len(bounds) != 2 or row.value is None
                                   or not all(map(isfinite, bounds)) or bounds[0] > bounds[1]):
            raise ValueError("Invalid saved confidence interval")
        key = (row.measurement.estimator_id, row.measurement.run_id, *row.group)
        exact = (key, row.record_kind, row.system, row.reference_system)
        if exact in seen:
            raise ValueError("Duplicate or ambiguous saved scalar identity")
        seen.add(exact)
        metrics[key].append(row)
    if not metrics:
        raise ValueError("No saved scalar estimates for publication")
    assigned = set()
    ordered = []
    for name, keys in compositions.items():
        for key in keys:
            if key not in metrics or key in assigned:
                raise ValueError("Unknown or duplicated scalar composition member")
            assigned.add(key)
        ordered.append((name, keys))
    for key in sorted(metrics.keys() - assigned):
        ordered.append((None, (key,)))
    rank = {system: index for index, system in enumerate(systems)}
    for name, keys in ordered:
        groups = [keys] if mode == "combined" and name else [(key,) for key in keys]
        for members in groups:
            rows = []
            record_keys = []
            for key in members:
                selected = metrics[key]
                identity = {(r.measurement, r.group, r.metric_coordinate, r.units, r.window) for r in selected}
                estimates = {r.system for r in selected if r.record_kind == "system"}
                if len(identity) != 1 or estimates != set(systems):
                    raise ValueError(f"Incomplete or incompatible scalar estimates for {key}")
                record_keys.append((selected[0].measurement, selected[0].group, selected[0].metric_coordinate))
                rows.extend(sorted(selected, key=lambda r: (r.record_kind != "system", rank[r.system],
                                                           rank.get(r.reference_system, -1))))
            figure_id = f"combined_{name}" if mode == "combined" and name else None
            if figure_id is None:
                # Use the exact identity so punctuation and similarly named groups cannot collide.
                figure_id = "scalar_" + sha256(repr(record_keys[0]).encode()).hexdigest()[:16]
            yield FigurePlan(figure_id, "scalar", tuple(record_keys), tuple(systems), ("system", "contrast"),
                             True, None, scalar_composition=name), tuple(rows)
