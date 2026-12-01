"""Presentation-only DSSP annotations on a saved topology sequence axis."""

import re


def sequence_annotations(plots):
    """Validate the opt-in annotation syntax without opening numerical inputs."""
    annotations = plots.get("annotations", {})
    if not isinstance(annotations, dict) or set(annotations) - {"sequence"}:
        raise ValueError("plots.annotations must contain only sequence annotations")
    items = annotations.get("sequence", [])
    if not isinstance(items, list):
        raise ValueError("plots.annotations.sequence must be a list")
    for item in items:
        if not isinstance(item, dict) or item.get("kind") not in ("line", "region"):
            raise ValueError("A sequence annotation requires kind line or region")
        positions = ("position",) if item["kind"] == "line" else ("start", "end")
        if set(item) - {"kind", "chain", "run", "label", "color", *positions}:
            raise ValueError("Unknown sequence annotation field")
        for field in ("chain", "label"):
            if not isinstance(item.get(field), str) or not item[field].strip():
                raise ValueError(f"Sequence annotation requires a nonblank {field}")
        if item.get("run", "dssp") != "dssp":
            raise ValueError("Sequence annotations require the saved DSSP run")
        if any(type(item.get(key)) is not int or item[key] < 1 for key in positions):
            raise ValueError("Sequence annotation positions must be positive integers")
        if item[positions[0]] > item[positions[-1]]:
            raise ValueError("Sequence annotation start exceeds end")
        color = item.get("color", "#82949c")
        if not isinstance(color, str) or not re.fullmatch(r"#[0-9a-fA-F]{6}", color):
            raise ValueError("Sequence annotation color must be #RRGGBB")
    return items
