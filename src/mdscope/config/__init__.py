"""Load one MDscope YAML document and check it against ``config.options``.

``load_config`` refuses undeclared keys, expands every analysis run into its
canonical request (so a run that cannot be measured fails here, not during
execution) and checks the study's systems, populations and statistics. The
document is returned as written; defaults come from ``config.options`` where
each value is consumed.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml

from ..errors import ConfigError, InputPathError
from .options import PUBLICATION, check_document, unknown
from .runs import _validate_path_component, measurement_requests


class _ConfigLoader(yaml.SafeLoader):
    """Reject repeated explicit keys before standard YAML merge resolution."""

    def __init__(self, stream):
        super().__init__(stream)
        self._checked_mappings = set()

    def flatten_mapping(self, node):
        if node in self._checked_mappings:
            return super().flatten_mapping(node)
        self._checked_mappings.add(node)
        keys = set()
        for key_node, _ in node.value:
            if key_node.tag == "tag:yaml.org,2002:merge":
                key = "<<"
            else:
                key = self.construct_object(key_node)
            try:
                duplicate = key in keys
                keys.add(key)
            except TypeError:
                # Preserve SafeLoader's own unhashable-key diagnostic.
                continue
            if duplicate:
                raise yaml.constructor.ConstructorError(
                    "while constructing a mapping", node.start_mark,
                    f"duplicate key {key!r}", key_node.start_mark,
                )
        super().flatten_mapping(node)


def load_config(path: str | Path, *, check_paths: bool = True) -> dict[str, Any]:
    """Load a user YAML file; any parse or validation failure is a ``ConfigError``."""
    try:
        with open(path) as handle:
            raw = yaml.load(handle, Loader=_ConfigLoader) or {}
    except FileNotFoundError as exc:
        raise InputPathError(f"Configuration file does not exist: {path}") from exc
    except yaml.YAMLError as exc:
        raise ConfigError(f"{path}: invalid YAML: {exc}") from exc
    try:
        resolve_config(raw, base=Path(path).resolve().parent, check_paths=check_paths)
    except ValueError as exc:
        raise ConfigError(f"{path}: {exc}") from exc
    return raw


def resolve_config(raw: dict, *, base: Path = Path("."), check_paths: bool = False):
    """Check an in-memory document and return its canonical measurement requests."""
    check_document(raw)
    _validate_path_component(raw["project"]["name"], "project.name")
    species = set()
    for system, spec in raw.get("systems", {}).items():
        _validate_path_component(system, "System name")
        composition = spec["composition"]
        if (not isinstance(composition, dict) or not composition
                or any(type(count) is not int or count <= 0 for count in composition.values())):
            raise ValueError(f"systems.{system}.composition maps each species to a positive count")
        species |= set(composition)
        for name in ("chemistry", "condition"):
            if not isinstance(spec[name], str) or not spec[name].strip():
                raise ValueError(f"systems.{system}.{name} must be a nonblank identifier")
        if not spec["replicas"]:
            raise ValueError(f"systems.{system}.replicas needs at least one replica")
        for replica, item in spec["replicas"].items():
            _validate_path_component(replica, "Replica name")
            paths = [spec["topology"], item["trajectory"], *([item["msd_trajectory"]] if "msd_trajectory" in item
                                                              else [])]
            for value in paths:
                if not isinstance(value, str) or not value:
                    raise ValueError(f"systems.{system}: input paths must be nonempty strings")
                if check_paths and not (Path(base) / value).exists():
                    raise InputPathError(f"systems.{system}: input does not exist: {value}")
    unknown(raw.get("populations", {}), sorted(species) or ("<a species of systems.*.composition>",),
            "populations")
    contrast = raw.get("statistics", {}).get("contrast")
    if contrast is not None and (not isinstance(contrast, list) or len(contrast) != 2 or len(set(contrast)) != 2
                                 or set(contrast) - set(raw.get("systems", {}))):
        raise ValueError("statistics.contrast names two different configured systems")
    for name in PUBLICATION:
        for system in raw.get(name, {}).get("systems", ()):
            if system not in raw.get("systems", {}):
                raise ValueError(f"{name}.systems names {system!r}, which is not a configured system")
    return measurement_requests(raw)


__all__ = ["load_config", "resolve_config"]
