"""One normalization path from the authored ``analyses`` to canonical run options.

Every consumer of a run (loading, request expansion, ``mdscope resolve``)
reads it through ``analysis_runs``, which

1. resolves the named selection library: a ``selections`` value is an
   MDAnalysis expression or the quoted whole-value reference ``"@other"``;
   unknown and cyclic references are refused;
2. applies each family's ``defaults`` to the runs of every estimator that
   declares the key and does not set it (run > family default > estimator
   default); a default no run takes, or that one of its takers refuses, is an
   error, never silently discarded;
3. checks the run against its estimator's declared options
   (``config.options``) and replaces every ``"@name"`` in an atom-selection
   option with its exact expression.

Request expansion (``config.runs``) then applies the estimator defaults and
builds canonical requests, so an alias name never reaches a scientific
identity: renaming a selection without changing its expression changes no
fingerprint. No other templating or inheritance exists.
"""
from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
import re

from .options import (ANALYSES, FAMILY_KEYS, FIT, NAME_PATTERN, RESERVED_RUN_NAMES, Option, check_mapping,
                      check_value, family, run_options, unknown)

_NAME = re.compile(NAME_PATTERN)


def check_name(name, where):
    """Refuse a run, selection or fit name outside the delimiter-safe grammar."""
    if not isinstance(name, str) or not _NAME.fullmatch(name):
        raise ValueError(f"{where} name {name!r} must be quoted text of letters, digits, _ and - only (it is part "
                         "of a measurement path family.estimator.run or an \"@name\" reference)")
    return name


def selection_library(cfg):
    """Named selections resolved to exact expressions, following ``"@name"`` chains."""
    raw = cfg.get("selections") or {}
    if not isinstance(raw, dict):
        raise ValueError("selections must be a mapping of name → atom selection")
    for name, value in raw.items():
        check_name(name, "selections")
        check_value(Option("Atom selection", "selection"), value, f"selections.{name}")
    resolved = {}

    def resolve(name, chain):
        if name in resolved:
            return resolved[name]
        value = raw[name]
        if value.startswith("@"):
            target = value[1:]
            if target in chain:
                cycle = " → ".join(f"@{item}" for item in (*chain[chain.index(target):], target))
                raise ValueError(f"selections reference each other in a cycle: {cycle}")
            if target not in raw:
                _unknown_reference(target, raw, f"selections.{name}")
            value = resolve(target, (*chain, target))
        resolved[name] = value
        return value

    for name in raw:
        resolve(name, (name,))
    return resolved


def _unknown_reference(name, library, where):
    check_name(name, f"{where} reference")
    from difflib import get_close_matches

    close = get_close_matches(name, list(library), n=1)
    raise ValueError(f"{where} references \"@{name}\", which selections does not define"
                     + (f" (did you mean \"@{close[0]}\"?)" if close else ""))


def expand_selection(value, library, where):
    """A literal expression unchanged, or the exact expression a whole-value ``"@name"`` names."""
    if isinstance(value, str) and value.startswith("@"):
        if value[1:] not in library:
            _unknown_reference(value[1:], library, where)
        return library[value[1:]]
    return value


def expand_option(option, value, library, where):
    """Expand ``"@name"`` in an atom-selection option or a list of them."""
    if option.kind == "selection":
        return expand_selection(value, library, where)
    if option.kind == "list" and option.items is not None and option.items.kind == "selection" and isinstance(
            value, (list, tuple)):
        return [expand_selection(item, library, f"{where}[{index}]") for index, item in enumerate(value)]
    return value


def population_anchors(cfg):
    """``populations`` with every ``"@name"`` anchor expanded to its exact expression."""
    library = selection_library(cfg)
    return {species: expand_selection(expression, library, f"populations.{species}")
            for species, expression in (cfg.get("populations") or {}).items()}


def fit_library(cfg):
    """Named alignments: name → ``{"selection": exact expression, "reference": path or None}``.

    A fit selection may be a ``"@name"`` of ``selections``. Which runs use
    each fit is checked by ``analysis_runs``.
    """
    raw = cfg.get("fits") or {}
    if not isinstance(raw, dict):
        raise ValueError("fits must be a mapping of name → {selection, reference}")
    library, fits = selection_library(cfg), {}
    for name, spec in raw.items():
        check_name(name, "fits")
        check_mapping(FIT, spec, f"fits.{name}")
        fits[name] = {"selection": expand_selection(spec["selection"], library, f"fits.{name}.selection"),
                      "reference": spec.get("reference")}
    return fits


def fit_definition(cfg, replica, name):
    """One named fit on one replica ``(system, replica)``, as its receipt records it: exact selection and
    reference by precedence ``replicas.<r>.fit_references`` > ``fits.<name>.reference`` > null (topology)."""
    item = cfg["systems"][replica[0]]["replicas"][replica[1]]
    reference = (item.get("fit_references") or {}).get(name, cfg["fits"][name].get("reference"))
    return {"selection": fit_library(cfg)[name]["selection"], "reference": reference}


def _unknown_fit(name, fits, where):
    from difflib import get_close_matches

    close = get_close_matches(str(name), list(fits), n=1)
    raise ValueError(f"{where} names fit {name!r}, which fits does not define"
                     + (f" (did you mean {close[0]!r}?)" if close else
                        "; define it under fits: {<name>: {selection: …}}"))


@dataclass(frozen=True)
class Run:
    """One configured run: its place in the hierarchy and its normalized options."""

    family: str
    estimator: str
    name: str
    options: dict
    enabled: bool

    @property
    def path(self):
        """The measurement path ``family.estimator.run``."""
        return f"{self.family}.{self.estimator}.{self.name}"


def _family_runs(family_name, spec, library, fits, used_fits, slots):
    """The runs of one configured family, each fit they name recorded in ``used_fits``.

    ``slots`` maps each canonical measurement already taken to its run path.
    Every family default must be taken by at least one run.
    """
    entry, where = family(family_name), f"analyses.{family_name}"
    if not isinstance(spec, dict):
        raise ValueError(f"{where} must be a mapping of estimator → run name → options")
    unknown(spec, (*FAMILY_KEYS, *entry.estimators), where)
    check_value(FAMILY_KEYS["enabled"], spec.get("enabled", True), f"{where}.enabled")
    defaults = spec.get("defaults") or {}
    check_value(FAMILY_KEYS["defaults"], defaults, f"{where}.defaults")
    unknown(defaults, sorted({key for options in entry.estimators.values() for key in options}),
            f"{where}.defaults")
    runs, taken = [], set()
    for estimator, options in entry.estimators.items():
        if estimator not in spec:
            continue
        named, ewhere = spec[estimator], f"{where}.{estimator}"
        if not isinstance(named, dict) or not named:
            raise ValueError(f"{ewhere} must map at least one run name to its options, e.g. "
                             f"{estimator}: {{main: {{…}}}}")
        for name, run in named.items():
            item, inherited = _configured_run(family_name, estimator, options, name, run, defaults,
                                              spec.get("enabled", True), library, fits)
            taken |= inherited
            if "fit" in options:
                used_fits.add(item.options["fit"])
            if (estimator, name) in slots:
                raise ValueError(f"analyses.{slots[estimator, name]} and analyses.{item.path} share the "
                                 f"canonical measurement {estimator}/{name}; rename one run")
            slots[estimator, name] = item.path
            runs.append(item)
    unused = sorted(set(defaults) - taken)
    if unused:
        raise ValueError(f"{where}.defaults sets {', '.join(unused)}, which no configured run of "
                         f"analyses.{family_name} takes (no estimator there declares it, or every run sets "
                         "its own value); remove it")
    return runs


def _configured_run(family_name, estimator, options, name, run, defaults, family_enabled, library, fits):
    """One run with the family defaults it takes applied and its selections expanded; the defaults taken."""
    where = f"analyses.{family_name}"
    ewhere = f"{where}.{estimator}"
    check_name(name, f"{ewhere} run")
    if name in RESERVED_RUN_NAMES:
        raise ValueError(f"{ewhere}.{name}: {name!r} is a family key, not a run name; set "
                         f"{where}.{name} or enabled inside a run")
    rwhere = f"{ewhere}.{name}"
    if not isinstance(run, dict):
        raise ValueError(f"{rwhere} must be a mapping of options ({{}} when every required option "
                         "has a default)")
    inherited = {key: value for key, value in defaults.items() if key in options and key not in run}
    for key, value in inherited.items():
        check_value(options[key], value, f"{where}.defaults.{key} (taken by {rwhere})")
    merged = run_options(family_name, estimator, {**inherited, **run}, rwhere)
    enabled = family_enabled and merged.get("enabled", True)
    merged = {key: expand_option(options[key], value, library, f"{rwhere}.{key}")
              for key, value in merged.items() if key != "enabled"}
    if "fit" in options and merged["fit"] not in fits:
        _unknown_fit(merged["fit"], fits, f"{rwhere}.fit")
    return Run(family_name, estimator, name, merged, enabled), inherited.keys()


def analysis_runs(cfg):
    """Every configured run, in catalog family order, with defaults applied and selections expanded.

    Disabled runs (``enabled: false`` on the run or its family) are checked
    and returned with ``enabled`` false, so references can tell a disabled
    parent from an unknown one.
    """
    analyses = cfg.get("analyses") or {}
    if not isinstance(analyses, dict):
        raise ValueError("analyses must be a mapping of family → estimator → run name → options")
    unknown(analyses, ANALYSES, "analyses")
    library = selection_library(cfg)
    fits, used_fits = fit_library(cfg), set()
    runs, slots = [], {}
    for family_name in ANALYSES:
        if family_name in analyses:
            runs.extend(_family_runs(family_name, analyses[family_name], library, fits, used_fits, slots))
    unused = sorted(set(fits) - used_fits)
    if unused:
        raise ValueError(f"fits defines {', '.join(unused)}, which no rmsd or rmsf run names; remove it or name it "
                         "in a run (fit: <name>)")
    return tuple(runs)


def parse_path(path, where):
    """Split a measurement path ``family.estimator.run``, refusing any other shape."""
    parts = path.split(".") if isinstance(path, str) else ()
    if len(parts) != 3 or not all(parts):
        raise ValueError(f"{where} must be a measurement path family.estimator.run; got {path!r}")
    return tuple(parts)


def regular_axis(axis, where):
    """The exact decimal ``(start, width, count)`` of one regular axis ``{start, stop, width}`` in Å.

    Values are read as the shortest decimals of their numbers, so
    ``stop - start`` must be an exact whole number of widths: 0 to 15 by 0.1
    gives 150 bins, while 0 to 1 by 0.3 is refused rather than rounded.
    """
    try:
        start, stop, width = (Decimal(repr(float(axis[key]))) for key in ("start", "stop", "width"))
    except (KeyError, TypeError, ValueError, InvalidOperation) as exc:
        raise ValueError(f"{where} needs finite start, stop and width in Å") from exc
    if not all(value.is_finite() for value in (start, stop, width)) or width <= 0 or stop <= start:
        raise ValueError(f"{where} needs finite start < stop and a positive width in Å")
    count = (stop - start) / width
    if count != count.to_integral_value():
        raise ValueError(f"{where}: stop - start ({stop - start} Å) is not a whole number of {width} Å widths")
    return start, width, int(count)


def regular_edges(axis, where):
    """Exact edges of one regular axis: edge ``i`` is the decimal ``start + i·width`` converted once to
    float, so the last edge is exactly ``stop`` and the result equals the same edges written in
    ``edges_A``."""
    start, width, count = regular_axis(axis, where)
    return [float(start + index * width) for index in range(count + 1)]
