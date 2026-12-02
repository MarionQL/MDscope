"""Presentation-only DSSP annotations on a saved topology sequence axis."""

import re

ANNOTATION_POSITIONS = {'line': ('position',), 'region': ('start', 'end')}
ANNOTATION_COLOR_PATTERN = r'#[0-9a-fA-F]{6}'


def annotation_schema():
    """Editor syntax for presentation annotations; ordering stays backend-checked."""
    return {'anyOf': [
        {'type': 'object', 'properties': {
            'kind': {'enum': [kind]}, 'chain': {'type': 'string', 'minLength': 1},
            'label': {'type': 'string', 'minLength': 1}, 'run': {'enum': ['dssp']},
            'color': {'type': 'string', 'pattern': '^' + ANNOTATION_COLOR_PATTERN + '$'},
            **{name: {'type': 'integer', 'minimum': 1} for name in positions}},
         'required': ['kind', 'chain', 'label', *positions], 'additionalProperties': False}
        for kind, positions in ANNOTATION_POSITIONS.items()]}


def sequence_annotations(plots):
    """Validate the opt-in annotation syntax without opening numerical inputs."""
    annotations = plots.get("annotations", {})
    if not isinstance(annotations, dict) or set(annotations) - {"sequence"}:
        raise ValueError("plots.annotations must contain only sequence annotations")
    items = annotations.get("sequence", [])
    if not isinstance(items, list):
        raise ValueError("plots.annotations.sequence must be a list")
    for item in items:
        if not isinstance(item, dict) or item.get("kind") not in ANNOTATION_POSITIONS:
            raise ValueError("A sequence annotation requires kind line or region")
        positions = ANNOTATION_POSITIONS[item["kind"]]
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
        if not isinstance(color, str) or not re.fullmatch(ANNOTATION_COLOR_PATTERN, color):
            raise ValueError("Sequence annotation color must be #RRGGBB")
    return items
