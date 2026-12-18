"""Plan scalar compositions over exact saved record identities."""

from collections import Counter, defaultdict
from hashlib import sha256
from dataclasses import dataclass, replace
from itertools import groupby, islice
from math import isfinite, prod

import numpy as np

from ..errors import ResourceRefusal, needs
from ..contracts.measurements import estimator_definition
from ..contracts.outputs import ObservationState
from ..contracts.reporting import FigurePlan, SavedFigurePlan, default_composition, require_composition, saved_geometries
from ..contracts.statistics import StatisticalRecord
from .interpretation import Interpretation
from .layout import (ARTIST_BYTES, MAP_CELL_BYTES, category_capacity, DEFAULT_STYLE, LINE_ROWS, MAP_PANELS, admit_page,
                     category_page, line_page, map_page)

# Pure display semantics shared by every composition. Renderers import these;
# nothing here needs a plotting library.
_SCREENED = {"screened", "unresolved", "unavailable"}


def visible(row):
    """A saved estimate is drawn only when it exists and its pair screen admits it."""
    return row.value is not None and row.screening_status not in _SCREENED


def cell_mark(row):
    """The support mark of one matrix or map cell, independent of its color."""
    if row is None:
        return "|"
    if row.observation_status == ObservationState.ABSENT_POPULATION:
        return "+"
    if row.observation_status == ObservationState.INVALID_DENOMINATOR:
        return "v"
    if row.value is None:
        return "x"
    if row.screening_status == "screened":
        return "s"
    if row.screening_status in _SCREENED:
        return "D"
    if row.confidence_interval is None:
        return "o"
    return None


def pages(items, size):
    iterator = iter(items)
    while batch := tuple(islice(iterator, size)):
        yield batch


def contiguous_segments(positions, supported):
    """Split at unavailable values or at a skipped sequence position."""
    indices = np.flatnonzero(supported)
    if not indices.size:
        return ()
    breaks = np.flatnonzero(np.diff(np.asarray(positions)[indices]) != 1) + 1
    return tuple(np.split(indices, breaks))


def sequence_overlays(annotations, chain, points):
    """Use exact supported positions and never shade across a sequence gap."""
    for annotation in annotations:
        if annotation["chain"] != chain:
            continue
        if annotation["kind"] == "line":
            position = annotation["position"]
            if position in points:
                yield annotation, position, position
        else:
            mask = (points >= annotation["start"]) & (points <= annotation["end"])
            for segment in contiguous_segments(points, mask):
                if len(segment) >= 4:
                    yield annotation, points[segment[0]], points[segment[-1]]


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
    # Only batch unassigned groups from the same exact request and panel windows.
    batches = defaultdict(list)
    for key in sorted(inventory.keys() - assigned, key=repr):
        item = inventory[key]
        windows = tuple(sorted(item["windows"].items(), key=lambda pair: repr(pair[0])))
        batches[key[0], key[2], item["units"], windows].append(key)
    for batch in batches.values():
        ordered.extend((None, chunk) for chunk in pages(batch, 3))
    for name, keys in ordered:
        groups = [keys] if mode == "combined" else [(key,) for key in keys]
        for members in groups:
            identity = members[0] if len(members) == 1 else members
            figure_id = (f"combined_{name}" if mode == "combined" and name else
                         "scalar_" + sha256(repr(identity).encode()).hexdigest()[:16])
            yield FigurePlan(figure_id, "scalar", members, tuple(systems), ("system", "contrast"),
                             True, None, scalar_composition=name, composition="scalar_forest")


def prepare_figure(plan, records):
    """Validate numerical support and order the records from one figure plan."""
    metrics = defaultdict(list)
    extended = isinstance(plan, SavedFigurePlan)
    history = extended and plan.geometry == "history"
    selected_keys = set(plan.record_keys)
    rank = {system: index for index, system in enumerate(plan.system_order)}
    seen = set()
    for row in records:
        if row.circular_period is not None and (
                plan.family != "scalar" or row.circular_period != 360.
                or estimator_definition(row.measurement.estimator_id).required_evidence_roles != ("circular_angle",)
                or row.value is not None and not -180 <= row.value < 180):
            raise ValueError("Invalid circular scalar publication record")
        if ((row.value is None) == (row.observation_status == ObservationState.OBSERVED)
                or (row.value is not None and not isfinite(row.value))):
            raise ValueError("Invalid observed scalar value")
        bounds = row.confidence_interval
        if bounds is not None and (len(bounds) != 2 or row.value is None
                                   or not all(map(isfinite, bounds)) or bounds[0] > bounds[1]
                                   or row.circular_period is not None and (
                                       min(bounds) <= -180 or max(bounds) >= 180 or bounds[1] - bounds[0] >= 180)):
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
        if not extended and estimates != set(rank):
            raise ValueError(f"Incomplete saved scalar estimates for {key}")
        rows.extend(sorted(selected, key=lambda r: (r.record_kind != "system", rank[r.system],
                                                   rank.get(r.reference_system, -1), r.replica or ())))
    return tuple(rows)


def competing_residues(first, second, position):
    """Refuse two saved residues on one sequence position: residues are never matched by position."""
    return (f"Sequence position {position} holds different saved residues ({'/'.join(map(str, first))} and "
            f"{'/'.join(map(str, second))}) in the published systems; residues are never matched by position, "
            "so publish systems that share the residue")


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
        # The default composition keeps the established figure identity; a
        # selected alternative is a distinct figure of the same records.
        chosen = ""
        if geometry != "unavailable":
            if geometry not in saved_geometries(definition.id):
                raise ValueError(f"{definition.id} records resolve to undeclared {geometry} results")
            chosen = default_composition("saved", geometry)
            if request.composition is not None:
                if geometry not in require_composition(request.composition, request.family).geometries:
                    raise ValueError(f"{request.measurement.estimator_id}/{request.measurement.run_id} resolves to "
                                     f"saved {geometry} results, which composition {request.composition} cannot draw; "
                                     f"use {default_composition('saved', geometry)} or omit composition")
                chosen = request.composition
        identity = (request, geometry, axes, slice_at)
        if chosen and request.composition not in (None, default_composition("saved", geometry)):
            identity += (chosen,)
        identifier = "saved_" + sha256(repr(identity).encode()).hexdigest()[:16]
        return SavedFigurePlan(identifier, request.family, tuple(members), systems, axes,
                               reason is None, reason, optional_diagnostic="history" if request.history else None,
                               composition=chosen, geometry=geometry, slice_at=slice_at,
                               category_order=request.category_order, connectivity=request.connectivity,
                               pair_order=request.pair_order, pair_sequence=request.pair_sequence,
                               measurement=request.measurement)

    if request.family not in definition.allowed_figure_families:
        yield make("unavailable", reason="Figure family is incompatible with the estimator contract")
        return
    if not keys:
        reason = ("No saved comparable DSSP state occupancy and contrast records"
                  if definition.id == "dssp" else "Exact measurement has no saved numerical records")
        yield make("unavailable", reason=reason)
        return
    if request.family == "categorical":
        known_groups = {key[1] for key in keys}
        if any(group not in known_groups for group in request.category_order):
            raise ValueError("Category order contains an unknown saved group")
        if definition.id == "minimum_distance_proximity":
            if len(known_groups) != len(keys):
                raise ValueError("Minimum-distance categories need one saved coordinate per exact group")
            yield make("categories", sorted(keys, key=lambda key: key[1]), axes=("category",))
            return
        for coordinate, members in groupby(sorted(keys, key=lambda k: (repr(k[2]), k[1])), key=lambda k: k[2]):
            if any(not isinstance(value, str) for value in coordinate):
                yield make("unavailable", reason="A categorical figure needs discrete saved identities")
                return
            yield make("categories", members, axes=coordinate or ("category",))
        return
    if request.family == "pairwise":
        if definition.group_axes == ("selection", "state"):
            yield make("unavailable", reason="A conditional state is not an independent pair axis")
        elif definition.group_axes == ("feature_pair",):
            if any("pair_features" not in inventory[key] for key in keys):
                yield make("unavailable", reason="Regenerate correlation statistics with exact feature endpoint metadata")
            else:
                yield make("atlas", sorted(keys, key=repr), axes=("First feature", "Second feature"))
        elif len(definition.group_axes) < 2 or any(len(key[1]) < 2 for key in keys):
            yield make("unavailable", reason="An atlas requires two exact saved pair identities")
        else:
            yield make("atlas", sorted(keys, key=repr), axes=definition.group_axes[:2])
        return
    rank = len(definition.intrinsic_axes)
    if request.history != (definition.id == "single_origin_msd"):
        yield make("unavailable", reason="Only explicit saved single-origin histories use replica-time axes")
        return
    if any(not key[2] or any(type(v) not in (int, float) or not isfinite(v) for v in key[2]) for key in keys):
        reason = ("A comparable DSSP state profile requires saved per-residue state occupancy and contrasts"
                  if definition.id == "dssp" else "A profile needs validated numerical coordinates")
        yield make("unavailable", reason=reason)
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
        held = {}
        for key in ordered:
            other = held.setdefault((sequence_facet(key[0], key[1]), key[2]), key[1])
            if other != key[1]:
                raise ValueError(competing_residues(other, key[1], key[2][0]))
        yield make("sequence", ordered, axes=("Sequence position",))
    elif rank == 1:
        axis, = definition.intrinsic_axes
        geometry = "history" if request.history else "step" if axis == "duration_ps" else "ordered"
        yield make(geometry, ordered, axes=(axis,))
    else:
        yield make("unavailable", reason="No canonical ordered axis is declared")


@dataclass(frozen=True)
class DisplaySummary:
    units: str
    panels: tuple
    absolute: tuple[float, float]
    contrast: tuple[float, float]
    support: dict
    confidence_levels: tuple[float, ...]
    episode_sample_ps: float | None


def summarize_display(rows, systems):
    """Reduce visible extrema and support without retaining numerical rows."""
    lo = hi = extent = 0.
    panels = set()
    units = ""
    windows = {}
    replica_only = True
    confidence_levels = set()
    episode_samples = set()
    support = {"support": Counter(), "conditional_support": Counter(), "episode_support": Counter()}
    for row in rows:
        # Each system has its own window and each contrast its pair's: one window per panel, one unit overall.
        panel = (row.system, row.reference_system)
        if (units and row.units != units) or windows.setdefault(panel, row.window) != row.window:
            raise ValueError("Saved figure requires compatible units and physical windows")
        units = row.units
        panels.add((row.system, row.reference_system))
        replica_only &= row.record_kind == "replica"
        support["support"][f"{row.observation_status.name.lower()}/{row.screening_status}/{row.uncertainty_status}"] += 1
        for name in ("conditional_support", "episode_support"):
            if item := getattr(row, name):
                support[name][item.status] += 1
        if row.episode_support is not None and len(episode_samples) < 2:
            episode_samples.add(row.episode_support.sampling_interval_ps)
        if row.confidence_interval is not None and len(confidence_levels) < 32:
            confidence_levels.add(row.confidence_level)
        if not visible(row):
            continue
        if row.reference_system is None:
            lo, hi = min(lo, row.value), max(hi, row.value)
        else:
            extent = max(extent, abs(row.value))
    if panels and not replica_only:
        panels.update((system, None) for system in systems)
    rank = {system: index for index, system in enumerate(systems)}
    ordered = tuple(sorted(panels, key=lambda pair: (pair[1] is not None, rank[pair[0]], rank.get(pair[1], -1))))
    extent = extent or 1.
    return DisplaySummary(units, ordered, (lo, hi if hi != lo else lo + 1.), (-extent, extent),
                          {name: dict(counts) for name, counts in support.items() if counts},
                          tuple(sorted(confidence_levels)),
                          next(iter(episode_samples)) if len(episode_samples) == 1 else None)


def saved_row_charge(keys, inventory):
    return sum(8 * inventory[key]["bytes"] + 4096 * inventory[key]["rows"] for key in keys)


def saved_rows(plan, keys, inventory, read, *, budget_bytes):
    """Admit receipt ranges plus object and indexing charges before decoding."""
    charge = saved_row_charge(keys, inventory)
    if charge > budget_bytes:
        raise ResourceRefusal(needs("A saved panel's records", charge, budget_bytes)
                              + "; select a smaller panel or run with more memory")
    return prepare_figure(replace(plan, record_keys=tuple(keys)), read(keys, budget_bytes))


@dataclass(frozen=True)
class OrderedSeries:
    identity: tuple
    coordinates: tuple
    rows: tuple[StatisticalRecord | None, ...]


@dataclass(frozen=True)
class PreparedSavedFigure:
    """Validated and aligned views for a bounded saved composition."""

    plan: SavedFigurePlan
    rows: tuple[StatisticalRecord, ...]
    summary: DisplaySummary
    facets: tuple
    ordered: dict
    scales: tuple = ()  # (absolute, contrast) color bounds of a shared map scale
    limits: tuple = ()
    extent: tuple = ()
    categories: tuple = ()
    category_series: tuple = ()
    map_panels: tuple = ()
    interpretation: Interpretation | None = None


def sequence_annotation_charge(annotations, chain, positions):
    """Bound fragments and drawing objects for one saved sequence panel."""
    count = artists = 0
    for annotation in annotations:
        if annotation["chain"] != chain:
            continue
        fragments = (int(annotation["position"] in positions) if annotation["kind"] == "line"
                     else len(positions) // 4)
        count += fragments
        # A patch or line, text or legend handle, and associated layout objects.
        artists += fragments * (3 + len(annotation["label"]) // 32)
    return count, artists


def panel_series_bound(plan, inventory, systems):
    """All published systems plus the possible saved pair panels, in separate columns."""
    pairs = {(a, b) for key in plan.record_keys for a, b in inventory[key]["windows"]
             if a in systems and b in systems}
    return max(len(systems), len(pairs))


def profile_read_budget(plan, inventory, systems, budget_bytes, annotations=(), style=DEFAULT_STYLE):
    """Admit one entire profile panel and the largest page its composition draws."""
    count = sum(inventory[key]["rows"] for key in plan.record_keys)
    panel_bound = len(systems)**2
    if plan.geometry == "categories":
        # Only recorded pairs can appear, plus slots for all selected systems.
        panel_bound = len(systems) + panel_series_bound(plan, inventory, systems)
    if plan.geometry in {"map", "ordered", "step", "categories"}:
        count = max(count, panel_bound * len(plan.record_keys))
    if plan.geometry == "sequence" and plan.measurement.estimator_id == "dssp":
        # Each run of four supported same-sign contrasts can add one shaded band.
        count += count // 4
    if plan.geometry == "categories":
        count += panel_bound * (len(plan.category_order) + 2)
    elif plan.geometry == "sequence" and annotations:
        contexts = defaultdict(set)
        for key, group, coordinate in plan.record_keys:
            contexts[sequence_facet(key, group)].add(coordinate[0])
        count += 2 * sum(sequence_annotation_charge(annotations, facet[0], positions)[1]
                         for facet, positions in contexts.items())
    per = MAP_CELL_BYTES if plan.geometry == "map" else ARTIST_BYTES
    if count * per > budget_bytes:
        raise ResourceRefusal(needs("A rendered panel's artists", count * per, budget_bytes)
                              + "; narrow the selection or run with more memory")
    n_groups = len({key[1] for key in plan.record_keys})
    if plan.geometry == "map":
        width, height = map_page(min(MAP_PANELS, n_groups * len(systems) ** 2), style)
    elif plan.geometry == "categories":
        series = panel_series_bound(plan, inventory, systems)
        # A selected subset of contrasts may allow more rows on each page.
        # Charge the tallest legal page, including capacity changes at small counts.
        width, height = max((category_page(2, min(category_capacity(n), n_groups + len(plan.category_order)),
                                           style, series=n) for n in range(1, series + 1)), key=lambda size: size[1])
    else:
        series = panel_series_bound(plan, inventory, systems)
        width, height = line_page(min(LINE_ROWS, n_groups), True, style, series=series)
    charge = admit_page(width, height, count, budget_bytes, style, per)
    available = budget_bytes - charge
    rows = saved_row_charge(plan.record_keys, inventory)
    if rows > available:
        raise ResourceRefusal(needs("A saved panel's records", rows, available)
                              + " beside its page; narrow the selection or run with more memory")
    return available


@dataclass(frozen=True)
class CategoryPoint:
    row: StatisticalRecord | None
    reason: str | None


def _category_point(row):
    from .interpretation import unavailable_reason

    if reason := unavailable_reason(row):
        return CategoryPoint(row, reason)
    return CategoryPoint(row, None if visible(row) else row.screening_status)


def prepare_saved_figure(plan, rows, systems, *, common=None):
    """Align a bounded saved projection to its exact physical and biological axes."""
    summary = summarize_display(rows, systems)
    if not rows:
        return PreparedSavedFigure(plan, (), summary, (), {})
    facets = defaultdict(list)
    domains = defaultdict(set)
    if plan.geometry in {"ordered", "step", "sequence", "history"}:
        def facet(group):
            return sequence_facet(plan.measurement, group) if plan.geometry == "sequence" else group

        for _, group, coordinate in plan.record_keys:
            domains[facet(group)].add(coordinate[0])
        for row in rows:
            facets[facet(row.group)].append(row)
    ordered = {}
    if plan.geometry in {"ordered", "step", "history"}:
        for key, group in facets.items():
            by_series = defaultdict(dict)
            for row in group:
                by_series[row.system, row.reference_system, row.replica][row.metric_coordinate[0]] = row
            for pair in summary.panels:
                if plan.geometry != "history":
                    by_series.setdefault((*pair, None), {})
            for identity, records in by_series.items():
                # Replica histories retain their own irregular physical sampling.
                xs = tuple(sorted(records if plan.geometry == "history" else domains[key]))
                ordered.setdefault(key, []).append(OrderedSeries(identity, xs, tuple(records.get(x) for x in xs)))
    axes = ()
    scales = ()
    extent = ()
    categories = ()
    category_series = ()
    map_panels = ()
    if plan.geometry == "map":
        def project(coordinate):
            return tuple(value for index, value in enumerate(coordinate)
                         if plan.slice_at is None or index != plan.slice_at[0])

        points = defaultdict(list)
        for _, group, coordinate in plan.record_keys:
            points[group].append(project(coordinate))
        coordinates = [xy for cells in points.values() for xy in cells]
        extent = tuple(bound for axis in zip(*coordinates, strict=True) for bound in (min(axis), max(axis)))
        indexed = {(row.group, (row.system, row.reference_system), project(row.metric_coordinate)): row
                   for row in rows}
        panels = []
        for group in sorted(points):
            for panel in common.panels:
                cells = [(x, y, indexed.get((group, panel, (x, y)))) for x, y in points[group]]
                values = tuple((x, y, row.value) for x, y, row in cells if row is not None and visible(row))
                marks = tuple((x, y, cell_mark(row)) for x, y, row in cells)
                panels.append((group, panel, values, marks))
        map_panels = tuple(panels)
        scales = (common.absolute, common.contrast)
    elif plan.geometry == "categories":
        groups = tuple(dict.fromkeys(key[1] for key in plan.record_keys))
        categories = (*plan.category_order, *(group for group in groups if group not in plan.category_order))
        labels = [" / ".join(group) for group in categories]
        if len(set(labels)) != len(labels):
            raise ValueError("Ambiguous display label for saved categories")
        indexed = {(row.group, row.system, row.reference_system): row for row in rows}
        def category(group, panel):
            point = _category_point(indexed.get((group, *panel)))
            if point.row and point.row.conditional_support and point.reason and panel[1]:
                reasons = [(systems[system][0], _category_point(indexed.get((group, system, None))).reason)
                           for system in panel]
                detail = "; ".join(f"{label}: {reason}" for label, reason in reasons if reason)
                if detail:
                    return CategoryPoint(point.row, detail)
            return point

        category_series = tuple((panel, tuple(category(group, panel) for group in categories))
                                for panel in summary.panels)
    if plan.geometry != "map":
        for contrast in (False, True):
            points = [value for r in rows if bool(r.reference_system) == contrast and visible(r)
                      for value in (r.value, *(r.confidence_interval or ()))]
            baseline = 1. if not contrast and summary.units.casefold() == "fold" else 0.
            lo = min(points, default=baseline)
            hi = max(points, default=baseline)
            if contrast or plan.geometry == "categories":
                lo, hi = min(lo, baseline), max(hi, baseline)
            padding = max((hi - lo) * .06, .03 * max(abs(lo), abs(hi), 1e-9))
            axes += ((lo - padding, hi + padding),)
    return PreparedSavedFigure(plan, rows, summary, tuple(facets.items()), ordered,
                               scales, axes, extent, categories, category_series, map_panels)
