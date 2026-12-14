"""``mdscope resolve``: the explicit form of a study and its resolution receipt.

Both come from the one normalization path every other command uses
(``config.normalize.analysis_runs``, ``fit_library``, ``population_anchors``
and request expansion in ``config.runs``); nothing here holds a second copy
of a default, schema or selection rule.

The explicit configuration is schema-valid YAML that requests exactly the
same canonical measurements as its source:

- every ``"@name"`` selection reference, in runs, fits and populations, is
  replaced by its exact expression, and the ``selections`` library is
  dropped;
- each family's ``defaults`` are written into the runs that take them, and
  every omitted estimator option with a declared default is stated where
  the run uses it (an option request expansion refuses for this run, such as
  an RDF ``axis`` with a bulk reference, stays omitted);
- disabled families become disabled runs;
- omitted statistics, output and publication settings are stated, and frame
  mode states its integer start and stride;
- omitted DSSP backend versions are pinned to the detected ``mkdssp``.

Paths stay as authored, relative to the configuration's directory.

The receipt records what resolution decided and where each value came from:
the selection library, every measurement's path, scientific identity,
options with their source (run, family default or estimator default),
fit and dependencies, each fit's reference per replica, the backend pins and
the canonical sampling request. It does not hold the topology census, bound
atom identities, physical sampling grids or automatic distribution grid
boundaries: those need the topology and trajectory and are recorded in each
replica's input receipt by ``validate --bind`` and ``execute``.
"""
from __future__ import annotations

import copy
from hashlib import sha256

from .normalize import analysis_runs, fit_definition, fit_library, population_anchors, selection_library
from .options import ANALYSES, PUBLICATION, SCALARS, SECTIONS

RECEIPT_FORMAT = "mdscope-resolution"
RECEIPT_VERSION = 1
# Sections stated even when omitted: they set the study's inference policy and outputs.
STATED_SECTIONS = ("statistics",)


def _stated(options, values):
    """``values`` with every omitted option that has a declared default stated: an explicit null for an option
    whose null means its documented automatic choice."""
    out = dict(values)
    for key, option in options.items():
        if key not in out and (option.default is not None or option.nullable and not option.required):
            out[key] = copy.deepcopy(option.default)
    return out


def _frames(frames):
    from ..core.sampling import canonical_request

    canonical = canonical_request(frames)
    if canonical["unit"] != "frame":
        return dict(frames)   # physical requests stay as authored; the receipt holds their canonical form
    return {key: value for key, value in canonical.items() if value is not None}


def explicit_config(cfg, requests):
    """The explicit, schema-valid form of a loaded configuration (``config.load_config``).

    ``requests`` are the configuration's canonical requests; every stated
    estimator default is admitted only if the explicit form still expands to
    exactly these requests.
    """
    from . import resolve_config

    runs = analysis_runs(cfg)
    explicit = {}
    for key, value in cfg.items():
        if key in ("selections", "analyses"):
            continue
        explicit[key] = copy.deepcopy(value)
    for key, option in SCALARS.items():
        if key not in explicit and option.default is not None:
            explicit[key] = copy.deepcopy(option.default)
    for name, options in SECTIONS.items():
        if name in explicit or name in STATED_SECTIONS:
            explicit[name] = _stated(options, explicit.get(name) or {})
    if "frames" in explicit:
        explicit["frames"] = _frames(explicit["frames"])
    if "populations" in cfg:
        explicit["populations"] = population_anchors(cfg)
    if "fits" in cfg:
        explicit["fits"] = {name: {key: value for key, value in fit.items() if value is not None}
                            for name, fit in fit_library(cfg).items()}
    analyses = {}
    for run in runs:
        options = dict(run.options)
        if not run.enabled:
            options["enabled"] = False
        analyses.setdefault(run.family, {}).setdefault(run.estimator, {})[run.name] = options
    if analyses:
        explicit["analyses"] = analyses

    def same(document):
        try:
            return resolve_config(copy.deepcopy(document)) == requests
        except ValueError:
            return False

    if not same(explicit):
        raise ValueError("The explicit configuration would request different measurements; nothing was written")
    for run in runs:
        options = analyses[run.family][run.estimator][run.name]
        omitted = {key: value for key, value in _stated(ANALYSES[run.family].estimators[run.estimator],
                                                         options).items() if key not in options}
        before = dict(options)
        options.update(copy.deepcopy(omitted))
        if same(explicit):
            continue
        options.clear()
        options.update(before)
        for key, value in omitted.items():
            options[key] = copy.deepcopy(value)
            if not same(explicit):
                del options[key]
        analyses[run.family][run.estimator][run.name] = {key: options[key] for key in
                                                          sorted(options, key=list(_stated(
                                                              ANALYSES[run.family].estimators[run.estimator],
                                                              options)).index)}
    for name, options in PUBLICATION.items():
        if name in explicit:
            explicit[name] = _stated(options, explicit[name])
    order = [*SCALARS, "systems", "populations", "frames", "fits", "analyses", "statistics", "leaflet_cohort",
             "execution", *PUBLICATION]
    return {key: explicit[key] for key in sorted(explicit, key=lambda key: (
        order.index(key) if key in order else len(order), key))}


def _digest(text):
    return sha256(text.encode("utf-8")).hexdigest()


def resolution_receipt(authored, cfg, explicit, requests, *, source, resolved):
    """What resolution decided for ``cfg`` and where each value came from.

    ``authored`` is the configuration as written (before DSSP pins),
    ``explicit`` its explicit form (``explicit_config``); ``source`` and
    ``resolved`` are ``(file name, text)`` of the authored and explicit YAML.
    """
    from importlib.metadata import version

    from ..core.sampling import canonical_request
    from .runs import measurement_path

    paths = {request.key: measurement_path(request) for request in requests}
    by_path = {path: request for request, path in ((request, paths[request.key]) for request in requests)}
    authored_analyses = authored.get("analyses") or {}
    measurements, fits, pins = [], {}, {}
    for run in analysis_runs(cfg):
        family = authored_analyses.get(run.family) or {}
        written = (family.get(run.estimator) or {}).get(run.name) or {}
        defaults = family.get("defaults") or {}
        stated = {key: value for key, value in explicit["analyses"][run.family][run.estimator][run.name].items()
                  if key != "enabled"}
        sources = {key: "run" if key in written else "family default" if key in defaults else "estimator default"
                   for key in stated}
        entry = {"path": run.path, "enabled": run.enabled, "options": stated, "sources": sources}
        request = by_path.get(run.path)
        if request is not None:
            entry.update(scientific_id=request.key.scientific_id, coordinates=request.coordinate_role,
                         depends_on=[paths[key] for key in request.dependencies])
        if "fit" in run.options:
            entry["fit"] = run.options["fit"]
            fits.setdefault(run.options["fit"], []).append(run.path)
        if run.estimator == "dssp" and run.enabled:
            pins[run.path] = {"backend_version": run.options["backend_version"],
                              "source": "authored" if "backend_version" in written else
                              "family default" if "backend_version" in defaults else "detected mkdssp"}
        measurements.append(entry)
    alignments = {}
    for name, fit in fit_library(cfg).items():
        replicas = {}
        for system, spec in cfg["systems"].items():
            for replica, item in spec["replicas"].items():
                reference = fit_definition(cfg, (system, replica), name)["reference"]
                origin = ("replica fit_references" if name in (item.get("fit_references") or {}) else
                          "fits reference" if fit.get("reference") else "topology coordinates")
                replicas[f"{system}/{replica}"] = {"reference": reference, "source": origin}
        alignments[name] = {"selection": fit["selection"], "measurements": fits.get(name, []), "replicas": replicas}
    return {
        "format": RECEIPT_FORMAT, "version": RECEIPT_VERSION, "mdscope": version("mdscope"),
        "source": {"file": source[0], "sha256": _digest(source[1])},
        "resolved": {"file": resolved[0], "sha256": _digest(resolved[1])},
        "selections": selection_library(cfg),
        "measurements": measurements,
        "fits": alignments,
        "backends": {"dssp": pins},
        "sampling": {"request": canonical_request(cfg.get("frames")),
                     "resolution": "per replica on its stored trajectory timestamps at execution; recorded in "
                                   "each replica's inputs.json"},
        "not_resolved_here": {
            "topology census and bound atom identities": "mdscope validate --bind and execute (inputs.json)",
            "physical sampling grids": "execute (inputs.json sampling)",
            "automatic distribution grid boundaries": "execute, over every replica's sampled cells (inputs.json "
                                                      "grids)",
        },
    }
