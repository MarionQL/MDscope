"""The canonical YAML authority: every accepted key, its meaning, default and choices.

One document describes a study: its systems and replicas, the measurements
to compute (``analyses``), saved-only inference (``statistics``) and at most
one publication section. Loading rejects any key these tables do not declare,
request expansion (``config.runs``) checks each named run against the options
of its estimator, and ``mdscope schema``, ``mdscope catalog`` and
docs/CONFIGURATION.md are generated from the same tables. Semantic checks
(selection syntax, partitions, physical ranges) stay with the expander that
uses the value; these tables say which keys exist, what they mean, which
values are offered and what an omitted key means.

Presentation keys (publication ``style``, ``formats``, ordering and
annotations) never enter a measurement or inference request. Execution keys
(``frames`` aside, which selects the scientific sample) and every
``budget_bytes`` bound resources only.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from difflib import get_close_matches

from ..contracts.measurements import DSSP_STATES
from ..contracts.reporting import (COMPOSITIONS, FAMILY_OPTIONS, OUTPUT_FORMATS, SCALAR_CONDITION_COLORS, STYLE_LIMITS,
                                   FigureStyle)


@dataclass(frozen=True)
class Option:
    """One YAML key: its help, value kind, default (``None``: none) and offered choices."""

    help: str
    kind: str = "text"
    default: object = None
    choices: tuple = ()
    required: bool = False


def _required(help, kind="selection", choices=()):
    return Option(help, kind, None, choices, True)


AXIS = ("x", "y", "z")
MiB = 1 << 20

# Top-level sections other than ``systems``, ``analyses`` and publication.
PROJECT = {
    "name": _required("Path-safe project identity recorded in every replica key", "text"),
    "output": Option("Results directory, relative to the YAML file", "path", "mdscope_results"),
}
SYSTEM = {
    "topology": _required("Topology with coordinates (PDB, GRO, PSF+coordinates …), relative to the YAML", "path"),
    "composition": _required("Molecular species and their counts, e.g. {SDC4: 2, POPC: 200}", "mapping"),
    "chemistry": _required("Force field and chemistry identifier shared by the system's replicas", "text"),
    "condition": _required("Experimental condition identifier", "text"),
    "label": Option("Display label in publications (presentation only)", "text"),
    "role": Option("Display condition role (presentation only)", "choice", None, tuple(SCALAR_CONDITION_COLORS)),
    "color": Option("Display color #RRGGBB when no role is given (presentation only)", "text"),
    "replicas": _required("Independent replicas: name → {trajectory, msd_trajectory}", "mapping"),
}
REPLICA = {
    "trajectory": _required("Trajectory file, relative to the YAML", "path"),
    "msd_trajectory": Option("Unwrapped trajectory for displacement runs; defaults to trajectory", "path"),
}
FRAMES = {
    "start": Option("First sampled frame", "integer", 0),
    "stop": Option("Exclusive last frame; null reads to the end", "integer"),
    "stride": Option("Sample every stride-th frame", "integer", 1),
}
EXECUTION = {
    "chunk_frames": Option("Frames per evidence chunk (resources only)", "integer", 100),
    "encoding": Option("Evidence encoding (resources only)", "choice", "npy", ("npy", "parquet-snappy")),
}
FIT = {
    "selection": _required("Atoms each frame is superposed onto before fitted measurements (RMSD, RMSF)"),
    "reference": Option("Coordinates of the fit reference in topology atom order; defaults to the topology", "path"),
}
LEAFLET_COHORT = {
    "frame": Option("Frame whose leaflet membership is held fixed for fixed-cohort runs", "integer", 0),
    "axis": Option("Membrane normal along which membership is resolved", "choice", "z", AXIS),
}
SELECTIONS = {
    "protein": Option("Default SASA target when a run names none"),
}
STATISTICS = {
    "seed": Option("Resampling seed", "integer", 0),
    "draws": Option("Bootstrap draws", "integer", 2000),
    "window_ps": Option("Common physical window [start, stop] in ps; null uses the shared coverage", "list"),
    "block_frames": Option("Block length in frames; null chooses it from the autocorrelation", "integer"),
    "min_effective": Option("Minimum effective samples for an interval", "integer", 20),
    "min_blocks": Option("Minimum blocks for an interval", "integer", 10),
    "contrast": Option("Two system names whose direct contrast is inferred and saved", "list"),
    "budget_bytes": Option("Inference scratch bound per measurement (resources only)", "integer", 64 * MiB),
}
_STYLE = {name: Option(f"Figure {name.replace('_', ' ')} in [{lo}, {hi}]", "number", getattr(FigureStyle(), name))
          for name, (lo, hi) in STYLE_LIMITS.items()}
_COMMON_PUBLICATION = {
    "systems": Option("Ordered system names to publish; defaults to every configured system", "list"),
    "formats": Option("Output formats", "list", ["pdf", "svg"], OUTPUT_FORMATS),
    "style": Option("Common figure aesthetics: " + ", ".join(_STYLE), "mapping"),
    "budget_bytes": Option("Publication read and page bound (resources only)", "integer"),
}
PUBLICATION = {
    "scalar_publication": {
        **_COMMON_PUBLICATION,
        "mode": Option("Combined or one figure per scalar", "choice", "combined", ("combined", "separate")),
        "compositions": Option("Named scalar compositions: name → exact scalar identities", "mapping"),
    },
    "structural_publication": {
        **_COMMON_PUBLICATION,
        "annotations": Option("Sequence annotations: {sequence: [{kind, chain, label, …}]}", "mapping"),
    },
    "saved_publication": {
        **_COMMON_PUBLICATION,
        "figures": _required("Figures: {measurement: {estimator_id, run_id}, composition | family, …}", "list"),
        "annotations": Option("Sequence annotations: {sequence: [{kind, chain, label, …}]}", "mapping"),
        "study_label": Option("One short display line naming the study", "text"),
    },
}
FIGURE = {
    "measurement": _required("The configured measurement {estimator_id, run_id}", "mapping"),
    "composition": Option("Visual composition; defaults to the result shape's default", "choice", None,
                          tuple(name for name, item in COMPOSITIONS.items() if item.section == "saved_publication")),
    "family": Option("Figure family when no composition is named", "choice", None, tuple(FAMILY_OPTIONS)),
    "slices": Option("Physical slices [{axis, at}] of a map", "list"),
    "history": Option("Draw the saved time history of a profile", "boolean", False),
    "category_order": Option("Exact category group order", "list"),
    "pair_order": Option("Two ordered exact pair axes", "list"),
    "connectivity": Option("Pair connectivity tracks {tracks, local_separation, neutral_difference}", "mapping"),
}


@dataclass(frozen=True)
class Owner:
    """One ``analyses`` section: owner-level keys and each estimator's run options.

    ``implicit`` owners name a single estimator; their runs carry no
    ``estimator`` key. Owner-level ``options`` of SASA are defaults inherited
    by its runs; those of membrane configure APL and the runs' default axis.
    """

    help: str
    estimators: dict[str, dict[str, Option]]
    options: dict[str, Option] = field(default_factory=dict)
    implicit: bool = False


_ENABLED = Option("Set false to keep the entry without computing it", "boolean", True)
_BUDGET = Option("Per-run scratch bound in bytes (resources only)", "integer", 64 * MiB)
_SITES = _required("Ordered site selections", "list")
_ENDPOINTS = Option("Site weighting per site: atom, cog or com (torsions: atom)", "list")
_AXIS_VECTOR = Option("Fixed source-frame axis [x, y, z]", "list", [0, 0, 1])
_VECTOR = Option("Molecular vector from two endpoints or one selection's principal axis", "choice", "endpoints",
                 ("endpoints", "principal"))
_MEMBRANE_RUN = {"axis": Option("Membrane normal; defaults to analyses.membrane.axis", "choice", None, AXIS),
                 "budget_bytes": _BUDGET}
_ANCHORS = _required("Membrane anchor atoms (one per lipid)")
_SASA = {
    "target_selection": Option("Atoms whose surface is measured; defaults to selections.protein"),
    "occluder_selection": Option("Atoms that occlude the target; defaults to the target"),
    "algorithm": Option("Surface algorithm", "choice", "shrake_rupley", ("shrake_rupley", "lee_richards")),
    "periodic": Option("Use periodic images", "boolean", False),
    "probe_radius_A": Option("Probe radius in Å", "number", 1.4),
    "element_radii_A": Option("Element radius overrides in Å, e.g. {C: 1.7}", "mapping"),
    "n_points": Option("Shrake–Rupley sphere points; null keeps the backend default", "integer"),
    "n_slices": Option("Lee–Richards slices; null keeps the backend default", "integer"),
    "atom_sasa_expected_matches": Option("Exact number of target atoms the backend must report", "integer"),
    "grouping": Option("Report per residue or per bonded molecular type", "choice", "residue",
                       ("residue", "molecular_type")),
    "eligible_atoms": Option("Atoms required for a complete group", "choice", "all", ("all", "heavy")),
    "reference_run": Option("Isolated SASA run; adds the matched burial (sasa_burial) of this run", "text"),
}
_CONTACT = {
    "left": _required("Reference or target atoms"),
    "right": _required("Partner atoms"),
    "cutoff_A": _required("Contact distance in Å", "number"),
    "inclusive": Option("Count distances equal to the cutoff", "boolean", True),
    "chemistry": Option("Contact chemistry", "choice", "geometric", ("geometric", "salt_bridge")),
    "axis_kinds": Option("Reference and partner axes: residue, molecular_type or union", "list"),
    "axis_groups": Option("Two lists restricting the axes to exact group identities", "list"),
    "exclude_neighbors": Option("Exclude residue pairs closer than this sequence separation", "integer"),
    "budget_bytes": _BUDGET,
}
_HBOND = {
    "left": _required("Donor-side reference atoms"),
    "right": _required("Partner atoms"),
    "hydrogens": _required("Hydrogens, each bonded to its donor"),
    "acceptors": _required("Acceptor atoms"),
    "cutoff_A": Option("Donor–acceptor distance in Å", "number", 3.0),
    "angle_deg": Option("Minimum D–H···A angle in degrees", "number", 150.0),
    "inclusive": Option("Count values equal to a threshold", "boolean", True),
    "axis_kinds": _CONTACT["axis_kinds"],
    "axis_groups": _CONTACT["axis_groups"],
    "exclude_neighbors": _CONTACT["exclude_neighbors"],
    "budget_bytes": _BUDGET,
}
_DISPLACEMENT = {
    "anchors": _required("One anchor atom per molecule"),
    "axis": Option("Membrane normal; displacement is lateral", "choice", "z", AXIS),
    "grouping": Option("Whole leaflets or per molecular type", "choice", "leaflet", ("leaflet", "molecular_type")),
    "budget_bytes": _BUDGET,
}
_DENSITY = {
    "edges_A": _required("Ordered bin edges in Å per grid axis", "list"),
    "population": _required("Atoms whose density is measured"),
    "reference": Option("Grid origin", "choice", "box_center", ("box_center", "membrane", "domain_pair")),
    "membrane": Option("Membrane atoms for a membrane-centered grid"),
    "axis": Option("Grid axis", "choice", "z", AXIS),
    "weighting": Option("Number or mass density", "choice", "number", ("number", "mass")),
    "grouping": Option("One selection or per molecular type", "choice", "selection", ("selection", "molecular_type")),
    "leaflets": Option("Split molecular types by leaflet", "boolean", False),
    "budget_bytes": _BUDGET,
}
_PLANAR = {"domain_pair": Option("Two ordered domain selections defining the 2D frame", "list"),
           "direction_xy": Option("Fixed in-plane direction [x, y]", "list")}
_PARENT = "A configured parent {estimator, run, group}"
_STRUCTURE = _required("Atoms measured")

ANALYSES = {
    "membrane": Owner(
        "Membrane geometry, order and area per lipid", {
            "thickness": {**_MEMBRANE_RUN, "anchors": _ANCHORS},
            "bilayer_normal": {**_MEMBRANE_RUN, "anchors": _ANCHORS,
                               "radius_A": Option("Local plane radius in Å", "number", 15.0),
                               "min_neighbors": Option("Minimum anchors per local plane", "integer", 5)},
            "lipid_order": {**_MEMBRANE_RUN, "carbons": _required("Tail carbons with bonded hydrogens"),
                            "leaflets": _required("Leaflet cohort policy", "choice", ("dynamic", "fixed"))},
            "signed_surface_distance": {
                **_MEMBRANE_RUN, "anchors": _ANCHORS, "target": _required("Atoms whose distance is measured"),
                "surface": _required("Reference surface", "choice", ("lower", "upper", "midplane")),
                "sign": _required("Sign convention", "choice", ("axis", "outward")),
                "grouping": Option("Per residue or the whole selection", "choice", "residue",
                                   ("residue", "selection"))},
        }, {
            "enabled": _ENABLED,
            "axis": Option("Membrane normal for APL and the runs' default", "choice", "z", AXIS),
            "headgroup_selection": Option("Headgroup atoms; requests whole-leaflet area_per_lipid (run default)"),
        }),
    "sasa": Owner("Solvent-accessible surface area per residue or lipid type; burial with reference_run",
                  {"sasa": _SASA}, {"enabled": _ENABLED, **_SASA}, implicit=True),
    "geometry": Owner("Source-frame molecular geometry", {
        "endpoint_distance": {"sites": _SITES, "endpoints": _ENDPOINTS},
        "projected_endpoint_displacement": {"sites": _SITES, "endpoints": _ENDPOINTS, "axis": _AXIS_VECTOR,
                                            "planar": Option("Project onto the plane normal to axis", "boolean",
                                                             False)},
        "relative_position": {"sites": _SITES, "endpoints": _ENDPOINTS,
                              "frame": Option("One to three named orthogonal axes [[name, [x, y, z]], …]", "list")},
        "orientation_relative_to_reference": {
            "sites": _SITES, "endpoints": _ENDPOINTS, "axis": _AXIS_VECTOR, "vector": _VECTOR,
            "convention": Option("Directed or axial angle", "choice", "directed", ("directed", "axial")),
            "output": Option("Angle in degrees or its cosine", "choice", "angle", ("angle", "cosine")),
            "reference": Option("Fixed axis or two reference sites", "choice", "axis", ("axis", "sites"))},
        "signed_axis_crossing_angle": {"sites": _SITES, "endpoints": _ENDPOINTS, "vector": _VECTOR},
        "spatial_span": {"sites": _SITES, "axis": _AXIS_VECTOR},
        "dihedral_angle": {"sites": _SITES, "endpoints": _ENDPOINTS},
        "conformational_categories": {"sites": _SITES, "endpoints": _ENDPOINTS,
                                      "bins": _required("Torsion bins [[name, low, high], …] partitioning "
                                                        "[-180, 180)", "list")},
        "minimum_distance_proximity": {"sites": _SITES, "budget_bytes": Option(
            "Nearest-distance scratch bound in bytes (resources only)", "integer", MiB)},
    }, {"enabled": _ENABLED}),
    "rmsd": Owner("Fitted root-mean-square deviation from the fit reference",
                  {"rmsd": {"selection": _STRUCTURE}}, {"enabled": _ENABLED}, implicit=True),
    "radius_of_gyration": Owner("Radius of gyration", {"radius_of_gyration": {
        "selection": _STRUCTURE, "weights": Option("Atom weights", "choice", "mass", ("mass", "equal")),
        "periodic": Option("Reconstruct molecules across periodic boundaries", "boolean", True)}},
        {"enabled": _ENABLED}, implicit=True),
    "shape_anisotropy": Owner("Relative shape anisotropy of the gyration tensor", {"shape_anisotropy": {
        "selection": _STRUCTURE, "weights": Option("Atom weights", "choice", "mass", ("mass", "equal")),
        "periodic": Option("Reconstruct molecules across periodic boundaries", "boolean", True)}},
        {"enabled": _ENABLED}, implicit=True),
    "rmsf": Owner("Fitted per-residue fluctuation", {"rmsf": {
        "selection": _STRUCTURE,
        "sites": Option("CA atoms or every selected atom per residue", "choice", "ca", ("ca", "selected"))}},
        {"enabled": _ENABLED}, implicit=True),
    "dssp": Owner(f"Per-residue DSSP states ({DSSP_STATES}); saved inference awaits #373", {"dssp": {
        "selection": _STRUCTURE,
        "backend_version": _required("Exact mkdssp version used for assignment", "text")}},
        {"enabled": _ENABLED}, implicit=True),
    "displacement": Owner("Lateral mean-squared displacement and diffusion", {
        "single_origin_msd": _DISPLACEMENT, "multi_origin_msd": _DISPLACEMENT,
        "diffusion_coefficient": {**_DISPLACEMENT, "fit_window_ps": _required("Fit interval [start, stop] in ps",
                                                                               "list")},
    }, {"enabled": _ENABLED}),
    "distributions": Owner("Cartesian densities and radial distributions", {
        "density_1d": _DENSITY, "density_2d": {**_DENSITY, **_PLANAR}, "density_3d": _DENSITY,
        "rdf": {"edges_A": _required("Ordered radial bin edges in Å", "list"),
                "reference": _required("Normalization reference", "choice", ("bulk", "aqueous")),
                "target": _required("Reference atoms"), "partner": _required("Partner atoms"),
                "partner_name": Option("Scientific partner label", "text", "partner"),
                "membrane": Option("Membrane atoms for the aqueous reference"),
                "half_width_A": Option("Aqueous exclusion half-width in Å", "number"),
                "axis": Option("Membrane normal for the aqueous reference", "choice", "z", AXIS),
                "budget_bytes": _BUDGET},
    }, {"enabled": _ENABLED}),
    "contacts": Owner("Geometric contacts, coordination and enrichment", {
        **{name: _CONTACT for name in (
            "contact_count", "atom_pair_contact_count", "contact_neighbors_per_entity", "contact_pair_enrichment",
            "contact_occupancy", "connected_partner_fraction", "residue_occlusion", "coordination_count",
            "normalized_coordination_count", "coordination_occupancy", "shared_entity_bridge_occupancy")},
        "composition_enrichment": {**_CONTACT, "reference": Option("Matched local reference region atoms")},
    }, {"enabled": _ENABLED}),
    "hydrogen_bonds": Owner("Hydrogen bonds and H-bond-qualified partners", {
        name: _HBOND for name in (
            "hydrogen_bond_occupancy", "hydrogen_bond_count", "hbonds_per_reference_entity",
            "hbonded_neighbors_per_entity", "unique_hbonded_partner_count", "shared_entity_bridge_occupancy",
            "connected_partner_fraction")
    }, {"enabled": _ENABLED}),
    "derived": Owner("Saved-only reductions of configured parents", {
        "restricted_mean_episode_duration": {
            "events": _required("A residue × residue occupancy parent {estimator, run}", "parent"),
            "horizon_ps": _required("Common restriction horizon in ps", "number"),
            "gap_ps": Option("Largest merged gap in ps", "number", 0.0)},
        "event_survival_function": {
            "events": _required("A residue × residue occupancy parent {estimator, run}", "parent"),
            "horizon_ps": _required("Common restriction horizon in ps", "number"),
            "gap_ps": Option("Largest merged gap in ps", "number", 0.0),
            "duration_step_ps": Option("Regular evaluation step dividing horizon_ps", "number")},
        "state_conditioned_mean": {
            "state": _required(_PARENT + " with codes and label (DSSP) or present (events)", "parent"),
            "outcome": _required(_PARENT, "parent")},
        "correlations": {"x": _required(_PARENT, "parent"), "y": _required(_PARENT, "parent"),
                         "method": Option("Correlation", "choice", "pearson", ("pearson", "spearman"))},
    }, {"enabled": _ENABLED}),
}
# Each top-level mapping section and the keys it accepts.
SECTIONS = {
    "project": PROJECT, "frames": FRAMES, "execution": EXECUTION, "fit": FIT, "leaflet_cohort": LEAFLET_COHORT,
    "selections": SELECTIONS, "statistics": STATISTICS,
}
# Sections whose keys are user names: systems, populations (species → anchor
# selection) and analyses (owners above).
NAMED_SECTIONS = {
    "systems": "Independent systems: name → topology, composition, chemistry, condition, replicas",
    "populations": "Molecular species → one anchor atom per molecule, e.g. {POPC: 'resname POPC and name P'}",
    "analyses": "Measurements: owner → named runs",
}
TOP_LEVEL = (*SECTIONS, *NAMED_SECTIONS, *PUBLICATION)


def unknown(keys, allowed, where):
    """Refuse keys outside ``allowed`` with the closest declared key as a hint."""
    extra = [key for key in keys if key not in allowed]
    if not extra:
        return
    hints = []
    for key in extra:
        close = get_close_matches(str(key), [str(name) for name in allowed], n=1)
        hints.append(f"{key!r}" + (f" (did you mean {close[0]!r}?)" if close else ""))
    raise ValueError(f"{where} does not use {', '.join(hints)}; it accepts {', '.join(map(str, allowed))}")


def owner(name):
    """The ``analyses`` owner of ``name``, with an actionable refusal."""
    if name not in ANALYSES:
        unknown((name,), ANALYSES, "analyses")
    return ANALYSES[name]


def run_options(owner_name, run_name, run):
    """Check one named run's keys against its estimator; returns the estimator id."""
    entry = owner(owner_name)
    where = f"analyses.{owner_name}.runs.{run_name}"
    if not isinstance(run, dict):
        raise ValueError(f"{where} must be a mapping")
    if entry.implicit:
        estimator, = entry.estimators
    else:
        estimator = run.get("estimator")
        if estimator not in entry.estimators:
            close = get_close_matches(str(estimator), list(entry.estimators), n=1)
            raise ValueError(f"{where}: estimator must be one of {', '.join(entry.estimators)}"
                             + (f" (did you mean {close[0]!r}?)" if close else ""))
    allowed = {**({} if entry.implicit else {"estimator": None}), "enabled": None, **entry.estimators[estimator]}
    unknown(run, allowed, f"{where} ({estimator})")
    missing = [key for key, option in entry.estimators[estimator].items()
               if option.required and key not in run and not (owner_name == "sasa" and key == "target_selection")]
    if missing:
        options = entry.estimators[estimator]
        raise ValueError(f"{where} ({estimator}) needs " + "; ".join(
            f"{key} ({options[key].help}" + (f": {', '.join(options[key].choices)})" if options[key].choices
                                             else ")") for key in missing))
    return estimator


def owner_of(estimator):
    """The analyses owner that configures ``estimator`` (``area_per_lipid``: membrane)."""
    if estimator == "area_per_lipid":
        return "membrane"
    if estimator == "sasa_burial":
        return "sasa"
    return next((name for name, entry in ANALYSES.items() if estimator in entry.estimators), None)


def check_document(raw):
    """Refuse undeclared keys and malformed sections of a whole document."""
    if not isinstance(raw, dict):
        raise ValueError("Configuration YAML must be a mapping")
    unknown(raw, TOP_LEVEL, "The configuration")
    for name, options in SECTIONS.items():
        if name in raw:
            _mapping(raw[name], name)
            unknown(raw[name], options, name)
            missing = [key for key, option in options.items() if option.required and key not in raw[name]]
            if missing:
                raise ValueError(f"{name} needs {', '.join(missing)}")
    if "project" not in raw:
        raise ValueError("The configuration needs project.name")
    for system, spec in _mapping(raw.get("systems", {}), "systems").items():
        where = f"systems.{system}"
        _mapping(spec, where)
        unknown(spec, SYSTEM, where)
        missing = [key for key, option in SYSTEM.items() if option.required and key not in spec]
        if missing:
            raise ValueError(f"{where} needs {', '.join(missing)}")
        for replica, item in _mapping(spec["replicas"], f"{where}.replicas").items():
            _mapping(item, f"{where}.replicas.{replica}")
            unknown(item, REPLICA, f"{where}.replicas.{replica}")
            if "trajectory" not in item:
                raise ValueError(f"{where}.replicas.{replica} needs trajectory")
    for species, expression in _mapping(raw.get("populations", {}), "populations").items():
        if not isinstance(expression, str) or not expression.strip():
            raise ValueError(f"populations.{species} must be an anchor atom selection")
    for name, spec in _mapping(raw.get("analyses", {}), "analyses").items():
        entry = owner(name)
        _mapping(spec, f"analyses.{name}")
        unknown(spec, {**entry.options, "runs": None}, f"analyses.{name}")
    publications = [name for name in PUBLICATION if name in raw]
    if len(publications) > 1:
        raise ValueError(f"Choose at most one of {', '.join(PUBLICATION)} per configuration")
    for name in publications:
        spec = _mapping(raw[name], name)
        unknown(spec, PUBLICATION[name], name)
        unknown(_mapping(spec.get("style", {}), f"{name}.style"), _STYLE, f"{name}.style")
        for index, figure in enumerate(spec.get("figures", ())):
            unknown(_mapping(figure, f"{name}.figures[{index}]"), FIGURE, f"{name}.figures[{index}]")


def _mapping(value, where):
    if not isinstance(value, dict):
        raise ValueError(f"{where} must be a mapping")
    return value


def json_schema():
    """A JSON Schema of the document for editor completion and validation."""

    def leaf(option):
        kinds = {"integer": "integer", "number": "number", "boolean": "boolean", "list": "array",
                 "mapping": "object", "parent": "object"}
        schema = {"description": option.help}
        if option.choices and option.kind == "choice":
            schema["enum"] = list(option.choices)
        elif option.kind in kinds:
            schema["type"] = kinds[option.kind]
        else:
            schema["type"] = "string"
        if option.default is not None:
            schema["default"] = option.default
        return schema

    def mapping(options, extra=None, required=()):
        result = {"type": "object", "additionalProperties": False,
                  "properties": {**{key: leaf(option) for key, option in options.items()}, **(extra or {})}}
        required = [key for key, option in options.items() if option.required and key not in required]
        if required:
            result["required"] = required
        return result

    def runs(name, entry):
        variants = []
        for estimator, options in entry.estimators.items():
            extra = {"enabled": leaf(_ENABLED)}
            if not entry.implicit:
                extra["estimator"] = {"const": estimator}
            variant = mapping(options, extra, ("target_selection",))
            if not entry.implicit:
                variant.setdefault("required", []).insert(0, "estimator")
            variants.append(variant)
        return {"type": "object", "description": "Named runs; each name is part of the measurement key",
                "additionalProperties": variants[0] if len(variants) == 1 else {"oneOf": variants}}

    analyses = {name: {**mapping(entry.options, {"runs": runs(name, entry)}), "description": entry.help}
                for name, entry in ANALYSES.items()}
    publication = {}
    for name, options in PUBLICATION.items():
        extra = {"style": mapping(_STYLE)}
        if "figures" in options:
            extra["figures"] = {"type": "array", "items": mapping(FIGURE)}
        publication[name] = mapping(options, extra)
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema", "title": "MDscope configuration",
        "type": "object", "additionalProperties": False, "required": ["project"],
        "properties": {
            **{name: mapping(options) for name, options in SECTIONS.items()},
            "systems": {"type": "object", "description": NAMED_SECTIONS["systems"], "additionalProperties": mapping(
                SYSTEM, {"replicas": {"type": "object", "additionalProperties": mapping(REPLICA)}})},
            "populations": {"type": "object", "description": NAMED_SECTIONS["populations"],
                            "additionalProperties": {"type": "string"}},
            "analyses": {"type": "object", "description": NAMED_SECTIONS["analyses"], "additionalProperties": False,
                         "properties": analyses},
            **publication,
        },
    }


def setting(cfg, section, key):
    """A section value, or its declared default when omitted."""
    return (cfg.get(section) or {}).get(key, SECTIONS[section][key].default)
