"""Validate publication sections against the canonical composition authority.

Publication settings select compositions, ordering, annotations, style and
formats of saved results. They never enter a measurement or inference
request, so changing them cannot change a scientific identity.
"""
import re

from ..contracts.measurements import MeasurementKey, estimator_definition

from ..contracts.reporting import (COMPOSITIONS, FAMILY_OPTIONS, OUTPUT_FORMATS, SYSTEM_PALETTE, SystemPresentation,
                                   figure_style, require_composition)


def scalar_publication_plan(cfg, *, section="scalar_publication"):
    """Validate configured system order, scalar membership and output formats."""
    spec = cfg[section]
    systems = {}
    for item in spec["systems"]:
        key = item["system"]
        if not isinstance(key, str) or not key or key in systems:
            raise ValueError("Publication needs unique system names")
        label, color = item.get("label", key), item.get("color")
        if not isinstance(label, str) or not label or not isinstance(color, str) or not re.fullmatch(r"#[0-9a-fA-F]{6}", color):
            raise ValueError("Publication needs a display label and hex color for every system")
        systems[key] = (label, color)
    systems = SystemPresentation(systems, {(system, replica): label for system, replica, label in
                                           spec.get("replica_labels", ()) if system in systems})
    if len(systems) < 2 or len({label for label, _ in systems.values()}) != len(systems):
        raise ValueError("Publication needs at least two systems with distinct display labels")
    formats = tuple(spec.get("formats", ("pdf", "svg")))
    if not formats or len(set(formats)) != len(formats) or set(formats) - set(OUTPUT_FORMATS):
        raise ValueError(f"Choose unique output formats among {', '.join(OUTPUT_FORMATS)}")
    figure_style(spec.get("style"))
    mode = spec.get("mode", "combined")
    if mode not in {"combined", "separate"}:
        raise ValueError("Scalar publication mode must be combined or separate")
    compositions = spec.get("compositions", {})
    if not isinstance(compositions, dict) or any(not isinstance(name, str) or not name.isidentifier()
                                                 for name in compositions):
        raise ValueError("Scalar compositions need safe unique names")
    groups = {}
    for name, selections in compositions.items():
        if not isinstance(selections, list) or not selections:
            raise ValueError("Select at least one scalar identity per composition")
        keys = []
        for key in selections:
            if isinstance(key, dict) and set(key) == {"measurement", "group", "coordinate"}:
                keys.append((MeasurementKey(**key["measurement"]), tuple(key["group"]), tuple(key["coordinate"])))
            elif (isinstance(key, (list, tuple)) and len(key) >= 3
                  and all(isinstance(part, str) and part for part in key)):
                keys.append(tuple(key))
            else:
                raise ValueError("Select an exact scalar identity or an unambiguous estimator, run and group")
        groups[name] = tuple(keys)
    return systems, groups, formats, mode


def saved_presentation_charge(spec, budget_bytes):
    """Admit saved presentation inputs before normalizing plans or annotations."""
    charge = 0

    def visit(value, depth=0):
        nonlocal charge
        if depth > 12:
            raise ValueError("Invalid saved presentation metadata nesting")
        # Owned validation/index objects, receipt copies and text layout input.
        charge += 384 + (32 * len(value) if isinstance(value, str) else 0)
        if charge > budget_bytes:
            raise ValueError("Saved presentation metadata exceeds the budget; reduce annotations or ordering metadata")
        if isinstance(value, dict):
            for key, item in value.items():
                visit(key, depth + 1)
                visit(item, depth + 1)
        elif isinstance(value, (list, tuple)):
            for item in value:
                visit(item, depth + 1)

    for field in ("systems", "formats", "mode", "figures", "annotations", "compositions", "study_label", "style"):
        visit(spec.get(field))
    return charge


def saved_sequence_annotations(spec):
    """Keep one overlay for equivalent validated annotations, in input order."""
    from ..contracts.sequence_annotations import sequence_annotations

    unique = {}
    for annotation in sequence_annotations(spec):
        normalized = {"run": "dssp", "color": "#82949c", **annotation}
        normalized["color"] = normalized["color"].lower()
        unique.setdefault(tuple(sorted(normalized.items())), annotation)
    return tuple(unique.values())


def saved_figure_requests(spec):
    """Resolve exact display selections, including physical coordinates."""
    from math import isfinite

    from ..contracts.reporting import SavedFigureRequest

    requests = []
    for item in spec.get("figures", ()):
        if not isinstance(item, dict):
            raise ValueError("Each saved figure is a mapping with a measurement and a family or composition")
        selected = item.get("composition")
        family = item.get("family")
        if selected is not None:
            chosen = require_composition(selected, family)
            if chosen.section != "saved_publication":
                raise ValueError(f"Composition {selected} belongs to {chosen.section}, not saved_publication")
            family = chosen.family
        if family not in FAMILY_OPTIONS:
            raise ValueError(f"Choose a saved figure family ({', '.join(FAMILY_OPTIONS)}) or a composition "
                             f"({', '.join(name for name, item in COMPOSITIONS.items() if item.section == 'saved_publication')})")
        unknown = set(item) - {"measurement", "family", "composition", *FAMILY_OPTIONS[family]}
        if unknown:
            raise ValueError(f"Saved {family} figures do not use {sorted(unknown)}; they accept "
                             f"{', '.join(('composition', *FAMILY_OPTIONS[family]))}")
        if not isinstance(item.get("measurement"), dict) or set(item["measurement"]) != {
                "estimator_id", "run_id", "scientific_id"}:
            raise ValueError("A saved figure needs an exact measurement: estimator_id, run_id and scientific_id "
                             "(mdscope plan prints them; the CLI resolves estimator_id and run_id from the configuration)")
        key = MeasurementKey(**item["measurement"])
        if any(not isinstance(part, str) or not part for part in (key.estimator_id, key.run_id, key.scientific_id)):
            raise ValueError("A saved figure needs a complete measurement key")
        slices = []
        for position in item.get("slices", ()):
            if (not isinstance(position, dict) or set(position) != {"axis", "at"}
                    or position["axis"] not in ("x", "y", "z")
                    or type(position["at"]) not in (int, float) or not isfinite(position["at"])):
                raise ValueError("A physical slice needs an axis and finite coordinate")
            slices.append((position["axis"], float(position["at"])))
        category_order = item.get("category_order", ())
        if any(not isinstance(group, (list, tuple)) for group in category_order):
            raise ValueError("Category order requires exact group identities")
        categories = tuple(tuple(group) for group in category_order)
        if any(not group or any(not isinstance(member, str) or not member for member in group) for group in categories):
            raise ValueError("Category order requires exact group identities")
        history = item.get("history", False)
        if (type(history) is not bool or len(set(slices)) != len(slices) or len(set(categories)) != len(categories)
                or ((slices or history) and family != "profile") or (categories and family != "categorical")):
            raise ValueError("Incompatible or duplicated saved figure selection")
        connection = item.get("connectivity")
        if connection is not None and family != "pairwise":
            raise ValueError("Connectivity is an optional pairwise composition")
        pair_order, pair_sequence = _pair_order(item.get("pair_order"), family)
        requests.append(SavedFigureRequest(key, family, tuple(slices), history, categories,
                                           _connectivity_selection(connection) if connection is not None else None,
                                           pair_order, pair_sequence, selected))
    if not requests or len(set(requests)) != len(requests):
        raise ValueError("Select unique saved figure compositions")
    return tuple(requests)


def _pair_order(spec, family):
    if spec is None:
        return (), ()
    if family != "pairwise" or not isinstance(spec, list) or len(spec) != 2:
        raise ValueError("Pair order needs two ordered exact saved axes")
    orders, sequences = [], []
    for axis in spec:
        if not isinstance(axis, list) or not axis:
            raise ValueError("Pair order needs two nonempty saved axes")
        names, sequence, last, closed = [], [], {}, set()
        previous = None
        for node in axis:
            if isinstance(node, str):
                name = node
            elif (isinstance(node, dict) and set(node) == {"id", "chain", "position"}
                  and isinstance(node["chain"], str) and node["chain"]
                  and type(node["position"]) is int and node["position"] > 0):
                name, chain, position = node["id"], node["chain"], node["position"]
                if chain in closed or position <= last.get(chain, 0):
                    raise ValueError("Pair sequence axes require separate chains and increasing positions")
                if previous is not None and previous != chain:
                    closed.add(previous)
                last[chain], previous = position, chain
                sequence.append((name, chain, position))
            else:
                raise ValueError("Use an exact pair identity or an identity with explicit chain and position")
            if not isinstance(name, str) or not name:
                raise ValueError("Pair order needs nonempty exact identities")
            names.append(name)
        if len(set(names)) != len(names):
            raise ValueError("Pair order cannot repeat an identity")
        orders.append(tuple(names))
        sequences.append(tuple(sequence))
    return tuple(orders), tuple(sequences)


def _connectivity_selection(spec):
    from math import isfinite

    from ..contracts.reporting import ConnectivitySelection

    if (not isinstance(spec, dict) or set(spec) - {"tracks", "local_separation", "neutral_difference"}
            or type(spec.get("local_separation")) is not int or spec["local_separation"] < 1):
        raise ValueError("Connectivity needs ordered tracks and a positive sequence separation")
    threshold = spec.get("neutral_difference")
    if threshold is not None and (type(threshold) not in (int, float) or not isfinite(threshold) or threshold < 0):
        raise ValueError("Connectivity needs a finite nonnegative neutral difference")
    if not isinstance(spec.get("tracks"), list) or len(spec["tracks"]) != 2:
        raise ValueError("Connectivity requires exactly two ordered tracks")
    tracks = []
    names = set()
    for track in spec["tracks"]:
        if (not isinstance(track, dict) or set(track) != {"label", "nodes"} or not isinstance(track["label"], str)
                or not track["label"] or not isinstance(track["nodes"], list) or not track["nodes"]):
            raise ValueError("Connectivity tracks require a label and ordered exact nodes")
        nodes = []
        for node in track["nodes"]:
            if (not isinstance(node, dict) or set(node) != {"id", "position"} or not isinstance(node["id"], str)
                    or not node["id"] or node["id"] in names or type(node["position"]) is not int
                    or node["position"] < 1 or nodes and node["position"] <= nodes[-1][1]):
                raise ValueError("Connectivity needs unique node identities and increasing sequence positions")
            names.add(node["id"])
            nodes.append((node["id"], node["position"]))
        tracks.append((track["label"], tuple(nodes)))
    if tracks[0][0] == tracks[1][0]:
        raise ValueError("Connectivity track labels must be distinct")
    return ConnectivitySelection(tuple(tracks), spec["local_separation"], threshold)


def system_presentation(cfg):
    """Display label and color of every configured system, and labels of labelled replicas.

    A system without a label shows its name. Systems without a color take
    ``SYSTEM_PALETTE`` colors in configured system order, skipping colors
    other systems set explicitly, so a system keeps its color in every
    publication subset and order.
    Presentation never enters a measurement, evidence or statistics identity.
    """
    explicit = {definition["color"].upper() for definition in cfg["systems"].values() if "color" in definition}
    palette = [color for color in SYSTEM_PALETTE if color.upper() not in explicit] or list(SYSTEM_PALETTE)
    systems, replicas, index = {}, {}, 0
    for system, definition in cfg["systems"].items():
        color = definition.get("color")
        if color is None:
            color, index = palette[index % len(palette)], index + 1
        systems[system] = (definition.get("label", system), color)
        for replica, item in definition["replicas"].items():
            if "label" in item:
                replicas[system, replica] = item["label"]
    return SystemPresentation(systems, replicas)


def publication_config(cfg, requests):
    """The configured publication section in ``publish_project``'s resolved form.

    Systems are published in the section's order (default: every configured
    system) with their display label and color (``system_presentation``). Each
    figure names its measurement by estimator and run; the exact key comes
    from the configured requests, so a stale scientific identity cannot be
    published. Returns ``(publication cfg, budget_bytes or None)``.
    """
    from dataclasses import asdict

    from ..contracts.reporting import PUBLICATION_SECTIONS

    sections = [name for name in PUBLICATION_SECTIONS if name in cfg]
    if len(sections) != 1:
        raise ValueError(f"Add one of {', '.join(PUBLICATION_SECTIONS)} to publish")
    name, = sections
    spec = dict(cfg[name])
    presentation = system_presentation(cfg)
    systems = [{"system": system, "label": presentation[system][0], "color": presentation[system][1]}
               for system in spec.get("systems") or list(cfg["systems"])]
    spec["replica_labels"] = [[*replica, label] for replica, label in presentation.replicas.items()]
    keys = {(request.key.estimator_id, request.key.run_id): request.key for request in requests}
    figures = []
    for index, figure in enumerate(spec.get("figures", ())):
        measurement = figure.get("measurement")
        if not isinstance(measurement, dict) or not {"estimator_id", "run_id"} <= set(measurement) or set(
                measurement) - {"estimator_id", "run_id", "scientific_id"}:
            raise ValueError(f"{name}.figures[{index}].measurement names estimator_id and run_id")
        key = keys.get((measurement["estimator_id"], measurement["run_id"]))
        if key is None:
            raise ValueError(f"{name}.figures[{index}]: {measurement['estimator_id']}/{measurement['run_id']} is "
                             "not a configured run (mdscope plan lists them)")
        if measurement.get("scientific_id", key.scientific_id) != key.scientific_id:
            raise ValueError(f"{name}.figures[{index}]: the scientific_id is stale for the configured run")
        families = estimator_definition(key.estimator_id).allowed_figure_families
        chosen = figure.get("family") or (COMPOSITIONS[figure["composition"]].family
                                          if figure.get("composition") in COMPOSITIONS else None)
        if chosen is not None and chosen not in families:
            offered = [item.id for item in COMPOSITIONS.values()
                       if item.section == name and item.family in families]
            raise ValueError(f"{name}.figures[{index}]: {key.estimator_id} results draw as "
                             f"{', '.join(families)} figures, not {chosen}; choose "
                             f"{', '.join(offered) or 'another publication section'}")
        figures.append({**figure, "measurement": asdict(key)})
    budget = spec.pop("budget_bytes", None)
    spec["systems"] = systems
    if "figures" in spec:
        spec["figures"] = figures
    return {name: spec}, budget
