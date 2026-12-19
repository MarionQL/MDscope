"""Load one MDscope YAML document and check it against ``config.options``.

``load_config`` refuses undeclared keys, expands every analysis run into its
canonical request (so a run that cannot be measured fails here, not during
execution) and checks the study's systems, populations and statistics. The
document preserves authored values, resolving only omitted DSSP backend pins;
other defaults come from ``config.options`` where each value is consumed.
"""
from __future__ import annotations

from pathlib import Path
import re
from typing import Any

import yaml

from ..core.census import REPLICA_SPECIFIC
from ..core.sampling import canonical_request
from ..errors import ConfigError, InputPathError
from .options import NAME_PATTERN, PUBLICATION, check_document, unknown
from .runs import _validate_path_component, measurement_requests, pin_dssp_versions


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


def load_config(path: str | Path, *, check_paths: bool = True, discover_backend: bool = True) -> dict[str, Any]:
    """Load a user YAML file; any parse or validation failure is a ``ConfigError``."""
    try:
        with open(path) as handle:
            raw = yaml.load(handle, Loader=_ConfigLoader) or {}
    except FileNotFoundError as exc:
        raise InputPathError(f"Configuration file does not exist: {path}") from exc
    except yaml.YAMLError as exc:
        raise ConfigError(f"{path}: invalid YAML: {exc}") from exc
    try:
        check_document(raw)
        raw = pin_dssp_versions(raw, discover=discover_backend)
        resolve_config(raw, base=Path(path).resolve().parent, check_paths=check_paths)
    except ValueError as exc:
        raise ConfigError(f"{path}: {exc}") from exc
    return raw


def _check_system(raw, system, spec, base, check_paths):
    """The rules that relate one system's values; with ``check_paths``, its replicas' inputs must exist."""
    _validate_path_component(system, "System name")
    composition = spec.get("composition") or {}
    if any(count != REPLICA_SPECIFIC and (type(count) is not int or count < 0) for count in composition.values()):
        raise ValueError(f"systems.{system}.composition maps configured populations to nonnegative counts or "
                         f"{REPLICA_SPECIFIC}")
    unknown(composition, sorted(raw.get("populations") or {}) or ("<a species of populations>",),
            f"systems.{system}.composition")
    for key in ("label", "color"):
        if key in spec and (not isinstance(spec[key], str) or not spec[key].strip()):
            raise ValueError(f"systems.{system}.{key} must be nonempty text")
    if "color" in spec and not re.fullmatch(r"#[0-9a-fA-F]{6}", spec["color"]):
        raise ValueError(f"systems.{system}.color must be a quoted hex color \"#RRGGBB\", not "
                         f"{spec['color']!r}")
    if not spec["replicas"]:
        raise ValueError(f"systems.{system}.replicas needs at least one replica")
    for replica, item in spec["replicas"].items():
        _validate_path_component(replica, "Replica name")
        where = f"systems.{system}.replicas.{replica}"
        if "topology" not in item and "topology" not in spec:
            raise ValueError(f"{where} needs a topology (or systems.{system}.topology for every replica)")
        if "label" in item and (not isinstance(item["label"], str) or not item["label"].strip()):
            raise ValueError(f"{where}.label must be nonempty text")
        if check_paths:
            _check_input_paths(where, item, spec, base)


def _check_input_paths(where, item, spec, base):
    """Each input file one replica names (its topology, trajectory and fit references) must exist."""
    for key in ("topology", "trajectory"):
        value = item.get(key, spec.get(key) if key == "topology" else None)
        if value is not None and not (Path(base) / value).exists():
            raise InputPathError(f"{where}: {key} does not exist: {value}")
    for name, value in (item.get("fit_references") or {}).items():
        if not (Path(base) / value).exists():
            raise InputPathError(f"{where}: fit_references.{name} does not exist: {value}")


def resolve_config(raw: dict, *, base: Path = Path("."), check_paths: bool = False):
    """Check an in-memory document and return its canonical measurement requests.

    ``check_document`` checks every declared key and value; this adds the
    rules that relate several values. ``check_paths`` also requires every
    configured input file to exist: execution and topology binding need
    them, while planning, saved statistics and publication read none.
    """
    check_document(raw)
    systems = raw.get("systems", {})
    for system, spec in systems.items():
        _check_system(raw, system, spec, base, check_paths)
    for name, fit in (raw.get("fits") or {}).items():
        if check_paths and fit.get("reference") and not (Path(base) / fit["reference"]).exists():
            raise InputPathError(f"fits.{name}.reference does not exist: {fit['reference']}")
    canonical_request(raw.get("frames"))
    statistics = raw.get("statistics", {})
    window = statistics.get("window_ps")
    if window is not None and (len(window) != 2 or not window[0] < window[1]):
        raise ValueError("statistics.window_ps is an increasing [start, stop] in ps")
    named_contrasts(statistics, systems)
    for name in PUBLICATION:
        chosen = raw.get(name, {}).get("systems") or ()
        if len(set(chosen)) != len(chosen):
            raise ValueError(f"{name}.systems repeats a system")
        for system in chosen:
            if system not in systems:
                raise ValueError(f"{name}.systems names {system!r}, which is not a configured system")
    return measurement_requests(raw)


def named_contrasts(statistics, systems):
    """``{name: (reference, target)}`` of ``statistics.contrasts``, in authored order.

    Each name is delimiter-safe and names one ordered pair of two different
    configured systems (target minus reference). Several names may label one
    ordered pair, which is inferred and drawn once; its reversal is a
    distinct contrast. Names label the generation's contrasts; they never
    enter a record or a draw.
    """
    contrasts = (statistics or {}).get("contrasts") or {}
    if not isinstance(contrasts, dict):
        raise ValueError("statistics.contrasts must be a mapping of name → [reference, target]")
    resolved = {}
    for name, pair in contrasts.items():
        where = f"statistics.contrasts.{name}"
        if not isinstance(name, str) or not re.fullmatch(NAME_PATTERN, name):
            raise ValueError(f"statistics.contrasts name {name!r} must use only letters, digits, _ and -")
        if (not isinstance(pair, (list, tuple)) or len(pair) != 2 or not all(isinstance(s, str) for s in pair)
                or pair[0] == pair[1] or set(pair) - set(systems)):
            raise ValueError(f"{where} must name two different configured systems [reference, target]; "
                             f"systems defines {', '.join(map(str, systems))}")
        resolved[name] = tuple(pair)
    return resolved


__all__ = ["load_config", "named_contrasts", "resolve_config"]
