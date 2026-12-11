"""The canonical YAML authority: every accepted key, its meaning, default and choices.

One document describes a study: its systems and replicas, the measurements
to compute (``analyses``), saved-only inference (``statistics``) and at most
one publication section. Loading rejects any key these tables do not declare,
request expansion (``config.runs``) checks each named run against the options
of its estimator, and ``mdscope schema``, ``mdscope catalog`` and
docs/reference/configuration.md are generated from the same tables. Semantic checks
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
from math import isfinite

from ..contracts.measurements import DSSP_STATES
from ..contracts.reporting import (COMPOSITIONS, FAMILY_OPTIONS, OUTPUT_FORMATS, STYLE_LIMITS,
                                   FigureStyle)


@dataclass(frozen=True)
class Option:
    """One YAML key: its meaning, value kind, default (``None``: none) and the values it accepts.

    ``kind`` is ``text``, ``selection`` or ``path`` (a nonblank string),
    ``choice`` (one of ``choices``), ``integer``, ``number`` (finite),
    ``boolean``, ``list`` (each item one of ``choices`` when given, or an
    ``items`` option) or ``mapping`` (``fields`` when its keys are fixed).
    ``nullable`` accepts an explicit null, meaning the documented default
    behaviour. ``minimum``/``maximum`` bound numbers, inclusively unless
    ``exclusive``. Loading (``check_value``) and ``json_schema`` read the same
    declaration.
    """

    help: str
    kind: str = "text"
    default: object = None
    choices: tuple = ()
    required: bool = False
    nullable: bool = False
    minimum: float | None = None
    maximum: float | None = None
    exclusive: bool = False
    fields: dict | None = None
    items: Option | None = None


def _required(help, kind="selection", choices=(), **limits):
    return Option(help, kind, None, choices, True, **limits)


def _count(help, default=None, minimum=1, **extra):
    return Option(help, "integer", default, minimum=minimum, **extra)


def _positive(help, default=None, **extra):
    return Option(help, "number", default, minimum=0, exclusive=True, **extra)


AXIS = ("x", "y", "z")
MiB = 1 << 20

DEFAULT_OUTPUT = "mdscope_results"
# System keys removed by #406, with the migration each refusal names.
REMOVED_SYSTEM_KEYS = {
    "chemistry": "the topology census and input identities record what a replica binds; delete the key",
    "condition": "the system name identifies the group; delete the key",
    "role": "set an optional quoted color \"#RRGGBB\", or omit it for the stable default palette",
}
# Top-level scalar settings.
SCALARS = {"output": Option("Results directory, relative to the YAML file", "path", DEFAULT_OUTPUT)}
# Top-level sections other than ``systems``, ``analyses`` and publication.
SYSTEM = {
    "topology": Option("Topology with coordinates and bonds (TPR, PSF+coordinates, PDB with CONECT …), relative to "
                       "the YAML; the default of every replica without its own topology", "path"),
    "composition": Option("Expected molecule counts of configured populations, asserted against the census each "
                          "topology binds, e.g. {POPC: 200, GM1: 0}; 0 declares an absent population", "mapping"),
    "label": Option("Display label in publications; defaults to the system name (presentation only)", "text"),
    "color": Option("Display color \"#RRGGBB\" (quoted in YAML); defaults to a stable palette color "
                    "(presentation only)", "text"),
    "replicas": _required("Independent replicas: name → {trajectory, topology, msd_trajectory, fit_reference, label}",
                          "mapping"),
}
REPLICA = {
    "trajectory": _required("Trajectory file, relative to the YAML", "path"),
    "topology": Option("This replica's own topology (e.g. a different solvent count); defaults to "
                       "systems.<name>.topology", "path"),
    "msd_trajectory": Option("Unwrapped trajectory for displacement runs; defaults to trajectory", "path"),
    "fit_reference": Option("This replica's fit reference coordinates in its topology's atom order; defaults to "
                            "fit.reference", "path"),
    "label": Option("Display label of replica-level outputs; defaults to the replica name (presentation only)",
                    "text"),
}
FRAMES = {
    "start": _count("First sampled frame", 0, minimum=0),
    "stop": _count("Exclusive last frame, after start; null reads to the end", nullable=True),
    "stride": _count("Sample every stride-th frame", 1),
}
EXECUTION = {
    "chunk_frames": _count("Frames per evidence chunk (resources only)", 100),
    "encoding": Option("Evidence encoding (resources only)", "choice", "npy", ("npy", "parquet-snappy")),
}
FIT = {
    "selection": _required("Atoms each frame is superposed onto before fitted measurements (RMSD, RMSF)"),
    "reference": Option("Coordinates of the fit reference in topology atom order; defaults to the topology", "path"),
}
LEAFLET_COHORT = {
    "frame": _count("Frame whose leaflet membership is held fixed for fixed-cohort runs", 0, minimum=0),
    "axis": Option("Membrane normal along which membership is resolved", "choice", "z", AXIS),
}
SELECTIONS = {
    "protein": Option("Default SASA target when a run names none", "selection"),
}
STATISTICS = {
    "seed": _count("Resampling seed", 0, minimum=0),
    "draws": _count("Bootstrap draws", 2000),
    "window_ps": Option("Common physical window [start, stop] in ps; null uses the shared coverage", "list",
                        nullable=True, items=Option("Time in ps", "number")),
    "block_frames": _count("Block length in frames; null chooses it from the autocorrelation", nullable=True),
    "min_effective": _count("Minimum effective samples for an interval", 20),
    "min_blocks": _count("Minimum blocks for an interval", 10),
    "contrast": Option("Two systems [reference, target] (target minus reference), or null for no contrast", "list",
                       nullable=True, items=Option("A configured system name", "text")),
    "budget_bytes": _count("Inference scratch bound per measurement (resources only)", 64 * MiB, minimum=4096),
}
_STYLE = {name: Option(f"Figure {name.replace('_', ' ')} from {lo:g} to {hi:g}",
                       "integer" if name == "dpi" else "number", getattr(FigureStyle(), name),
                       minimum=lo, maximum=hi)
          for name, (lo, hi) in STYLE_LIMITS.items()}
_COMMON_PUBLICATION = {
    "systems": Option("Ordered system names to publish; defaults to every configured system", "list",
                      items=Option("A configured system name", "text")),
    "formats": Option("Output formats", "list", ["pdf", "svg"], OUTPUT_FORMATS),
    "style": Option("Common figure aesthetics: " + ", ".join(_STYLE), "mapping", fields=_STYLE),
    "budget_bytes": _count("Publication read and page bound (resources only); null uses 128 MiB", nullable=True,
                           minimum=16),
}
_MEASUREMENT = {
    "estimator_id": _required("Configured estimator", "text"),
    "run_id": _required("Configured run name", "text"),
    "scientific_id": Option("Exact identity printed by mdscope plan; refused when stale", "text"),
}
_SLICE = {"axis": _required("Map axis held fixed", "choice", AXIS), "at": _required("Physical coordinate in Å",
                                                                                     "number")}
_CONNECTIVITY = {
    "tracks": _required("Two ordered tracks [{label, nodes: [{id, position}]}]", "list"),
    "local_separation": _required("Smallest sequence separation drawn as a long-range link", "integer", minimum=1),
    "neutral_difference": Option("Contrasts within this magnitude are drawn as neutral", "number", nullable=True,
                                 minimum=0),
}
FIGURE = {
    "measurement": _required("The configured measurement {estimator_id, run_id}", "mapping", fields=_MEASUREMENT),
    "composition": Option("Visual composition; defaults to the result shape's default", "choice", None,
                          tuple(name for name, item in COMPOSITIONS.items() if item.section == "saved_publication")),
    "family": Option("Figure family when no composition is named", "choice", None, tuple(FAMILY_OPTIONS)),
    "slices": Option("Physical slices [{axis, at}] of a map", "list",
                     items=Option("One slice", "mapping", fields=_SLICE)),
    "history": Option("Draw the saved time history of a profile", "boolean", False),
    "category_order": Option("Exact category group order", "list", items=Option("A group identity", "list")),
    "pair_order": Option("Two ordered exact pair axes", "list"),
    "connectivity": Option("Pair connectivity tracks {tracks, local_separation, neutral_difference}", "mapping",
                           fields=_CONNECTIVITY),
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
        "figures": _required("Figures: {measurement: {estimator_id, run_id}, composition | family, …}", "list",
                             items=Option("One figure", "mapping", fields=FIGURE)),
        "annotations": Option("Sequence annotations: {sequence: [{kind, chain, label, …}]}", "mapping"),
        "study_label": Option("One short display line naming the study", "text"),
    },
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
_BUDGET = _count("Per-run scratch bound in bytes (resources only)", 64 * MiB, minimum=4096)
_SITES = _required("Ordered site selections", "list", items=Option("Site selection", "selection"))
_ENDPOINTS = Option("Site weighting per site: atom, cog or com (torsions: atom); defaults to cog, or atom for "
                    "torsions", "list", choices=("atom", "cog", "com"))
_AXIS_VECTOR = Option("Fixed source-frame axis [x, y, z]", "list", [0, 0, 1], items=Option("Component", "number"))
_VECTOR = Option("Molecular vector from two endpoints or one selection's principal axis", "choice", "endpoints",
                 ("endpoints", "principal"))
_MEMBRANE_RUN = {"axis": Option("Membrane normal; defaults to analyses.membrane.axis", "choice", None, AXIS),
                 "budget_bytes": _BUDGET}
_ANCHORS = _required("Membrane anchor atoms (one per lipid)")
_SASA = {
    "target_selection": Option("Atoms whose surface is measured; defaults to the owner's target_selection, "
                               "then selections.protein", "selection"),
    "occluder_selection": Option("Atoms that occlude the target; defaults to the target", "selection"),
    "algorithm": Option("Surface algorithm", "choice", "shrake_rupley", ("shrake_rupley", "lee_richards")),
    "periodic": Option("Use periodic images", "boolean", False),
    "probe_radius_A": Option("Probe radius in Å", "number", 1.4, minimum=0),
    "element_radii_A": Option("Element radius overrides in Å, e.g. {C: 1.7}", "mapping"),
    "n_points": _count("Shrake–Rupley sphere points; null keeps the backend default", nullable=True),
    "n_slices": _count("Lee–Richards slices; null keeps the backend default", nullable=True),
    "atom_sasa_expected_matches": _count("Exact number of target atoms the backend must report", nullable=True,
                                         minimum=0),
    "grouping": Option("Report per residue or per bonded molecular type", "choice", "residue",
                       ("residue", "molecular_type")),
    "eligible_atoms": Option("Atoms required for a complete group", "choice", "all", ("all", "heavy")),
    "reference_run": Option("Isolated SASA run; adds the matched burial (sasa_burial) of this run", "text"),
}
_AXIS_KINDS = Option("Reference and partner axes: residue, molecular_type or union; the default depends on the "
                     "estimator", "list", choices=("residue", "molecular_type", "union"))
_AXIS_GROUPS = Option("Two lists restricting the axes to exact group identities", "list")
_EXCLUDE = _count("Exclude residue pairs closer than this sequence separation (pair counts default to 0)",
                  nullable=True, minimum=0)
_CONTACT = {
    "left": _required("Reference or target atoms"),
    "right": _required("Partner atoms"),
    "cutoff_A": _required("Contact distance in Å", "number", minimum=0, exclusive=True),
    "inclusive": Option("Count distances equal to the cutoff", "boolean", True),
    "chemistry": Option("Contact chemistry", "choice", "geometric", ("geometric", "salt_bridge")),
    "axis_kinds": _AXIS_KINDS,
    "axis_groups": _AXIS_GROUPS,
    "exclude_neighbors": _EXCLUDE,
    "budget_bytes": _BUDGET,
}
_HBOND = {
    "left": _required("Donor-side reference atoms"),
    "right": _required("Partner atoms"),
    "hydrogens": _required("Hydrogens, each bonded to its donor"),
    "acceptors": _required("Acceptor atoms"),
    "cutoff_A": _positive("Donor–acceptor distance in Å", 3.0),
    "angle_deg": Option("Minimum D–H···A angle in degrees", "number", 150.0, minimum=0, maximum=180,
                        exclusive=True),
    "inclusive": Option("Count values equal to a threshold", "boolean", True),
    "axis_kinds": _AXIS_KINDS,
    "axis_groups": _AXIS_GROUPS,
    "exclude_neighbors": _EXCLUDE,
    "budget_bytes": _BUDGET,
}
_DISPLACEMENT = {
    "anchors": _required("One anchor atom per molecule"),
    "axis": Option("Membrane normal; displacement is lateral", "choice", "z", AXIS),
    "grouping": Option("Whole leaflets or per molecular type", "choice", "leaflet", ("leaflet", "molecular_type")),
    "budget_bytes": _BUDGET,
}
_EDGES = _required("Ordered bin edges in Å per grid axis", "list", items=Option("Edges of one axis", "list"))
_DENSITY = {
    "edges_A": _EDGES,
    "population": _required("Atoms whose density is measured"),
    "reference": Option("Grid origin", "choice", "box_center", ("box_center", "membrane", "domain_pair")),
    "membrane": Option("Membrane atoms for a membrane-centered grid", "selection"),
    "axis": Option("Grid axis", "choice", "z", AXIS),
    "weighting": Option("Number or mass density", "choice", "number", ("number", "mass")),
    "grouping": Option("One selection or per molecular type", "choice", "selection", ("selection", "molecular_type")),
    "leaflets": Option("Split molecular types by leaflet", "boolean", False),
    "budget_bytes": _BUDGET,
}
_PLANAR = {"domain_pair": Option("Two ordered domain selections defining the 2D frame", "list",
                                 items=Option("Domain selection", "selection")),
           "direction_xy": Option("Fixed in-plane direction [x, y]", "list", items=Option("Component", "number"))}
_STRUCTURE = _required("Atoms measured")
_EVENTS = {"estimator": _required("Parent estimator", "text"), "run": _required("Parent run name", "text")}
_OBSERVABLE = {**_EVENTS, "group": _required("The parent's exact canonical group identity", "list",
                                            items=Option("Identity label", "text"))}
_STATE = {**_OBSERVABLE,
          "codes": Option(f"DSSP state codes from {DSSP_STATES} (DSSP parents)", "text"),
          "label": Option("Display name of the DSSP state (DSSP parents)", "text"),
          "present": Option("Condition on presence (true) or absence (false) of an event (event parents)",
                            "boolean")}


def _parent(help, fields):
    return _required(help, "mapping", fields=fields)


_HORIZON = _required("Common restriction horizon in ps", "number", minimum=0, exclusive=True)
_GAP = Option("Largest merged gap in ps", "number", 0.0, minimum=0)
_EVENT_PARENT = _parent("A residue × residue occupancy parent {estimator, run}", _EVENTS)

ANALYSES = {
    "membrane": Owner(
        "Membrane geometry, order and area per lipid", {
            "thickness": {**_MEMBRANE_RUN, "anchors": _ANCHORS},
            "bilayer_normal": {**_MEMBRANE_RUN, "anchors": _ANCHORS,
                               "radius_A": _positive("Local plane radius in Å", 15.0),
                               "min_neighbors": _count("Minimum anchors per local plane", 5, minimum=3)},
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
            "headgroup_selection": Option("Headgroup atoms; requests whole-leaflet area_per_lipid (run default)",
                                          "selection"),
        }),
    "sasa": Owner("Solvent-accessible surface area per residue or lipid type; burial with reference_run",
                  {"sasa": _SASA}, {"enabled": _ENABLED, **_SASA}, implicit=True),
    "geometry": Owner("Source-frame molecular geometry", {
        "endpoint_distance": {"sites": _SITES, "endpoints": _ENDPOINTS},
        "projected_endpoint_displacement": {"sites": _SITES, "endpoints": _ENDPOINTS, "axis": _AXIS_VECTOR,
                                            "planar": Option("Project onto the plane normal to axis", "boolean",
                                                             False)},
        "relative_position": {"sites": _SITES, "endpoints": _ENDPOINTS,
                              "frame": Option("One to three named orthogonal axes [[name, [x, y, z]], …]", "list",
                                              [["x", [1, 0, 0]], ["y", [0, 1, 0]], ["z", [0, 0, 1]]])},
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
        "minimum_distance_proximity": {"sites": _SITES, "budget_bytes": _count(
            "Nearest-distance scratch bound in bytes (resources only)", MiB, minimum=256)},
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
    "dssp": Owner(f"Per-residue DSSP occupancy from full assignments ({DSSP_STATES})", {"dssp": {
        "selection": _STRUCTURE,
        "backend_version": Option("Exact mkdssp version; omit to detect and pin with mdscope resolve", "text"),
        "state_groups": Option("Occupancy labels mapped to distinct DSSP codes, e.g. {helix: HGI}; "
                               "omission reports every full state", "mapping")}},
        {"enabled": _ENABLED}, implicit=True),
    "displacement": Owner("Lateral mean-squared displacement and diffusion", {
        "single_origin_msd": _DISPLACEMENT, "multi_origin_msd": _DISPLACEMENT,
        "diffusion_coefficient": {**_DISPLACEMENT, "fit_window_ps": _required(
            "Fit interval [start, stop] in ps", "list", items=Option("Time in ps", "number"))},
    }, {"enabled": _ENABLED}),
    "distributions": Owner("Cartesian densities and radial distributions", {
        "density_1d": _DENSITY, "density_2d": {**_DENSITY, **_PLANAR}, "density_3d": _DENSITY,
        "rdf": {"edges_A": _EDGES,
                "reference": _required("Normalization reference", "choice", ("bulk", "aqueous")),
                "target": _required("Reference atoms"), "partner": _required("Partner atoms"),
                "partner_name": Option("Scientific partner label", "text", "partner"),
                "membrane": Option("Membrane atoms for the aqueous reference", "selection"),
                "half_width_A": _positive("Aqueous exclusion half-width in Å"),
                "axis": Option("Membrane normal for the aqueous reference", "choice", "z", AXIS),
                "budget_bytes": _BUDGET},
    }, {"enabled": _ENABLED}),
    "contacts": Owner("Geometric contacts, coordination and enrichment", {
        **{name: _CONTACT for name in (
            "contact_count", "atom_pair_contact_count", "contact_neighbors_per_entity", "contact_pair_enrichment",
            "contact_occupancy", "connected_partner_fraction", "residue_occlusion", "coordination_count",
            "normalized_coordination_count", "coordination_occupancy", "shared_entity_bridge_occupancy")},
        "composition_enrichment": {**_CONTACT, "reference": Option("Matched local reference region atoms",
                                                                   "selection")},
    }, {"enabled": _ENABLED}),
    "hydrogen_bonds": Owner("Hydrogen bonds and H-bond-qualified partners", {
        name: _HBOND for name in (
            "hydrogen_bond_occupancy", "hydrogen_bond_count", "hbonds_per_reference_entity",
            "hbonded_neighbors_per_entity", "unique_hbonded_partner_count", "shared_entity_bridge_occupancy",
            "connected_partner_fraction")
    }, {"enabled": _ENABLED}),
    "derived": Owner("Saved-only reductions of configured parents", {
        "restricted_mean_episode_duration": {"events": _EVENT_PARENT, "horizon_ps": _HORIZON, "gap_ps": _GAP},
        "event_survival_function": {
            "events": _EVENT_PARENT, "horizon_ps": _HORIZON, "gap_ps": _GAP,
            "duration_step_ps": _positive("Regular evaluation step dividing horizon_ps")},
        "state_conditioned_mean": {
            "state": _parent("A configured parent {estimator, run, group} with codes and label (DSSP) or present "
                             "(events)", _STATE),
            "outcome": _parent("A configured observable {estimator, run, group}", _OBSERVABLE)},
        "correlations": {"x": _parent("A configured observable {estimator, run, group}", _OBSERVABLE),
                         "y": _parent("A configured observable {estimator, run, group}", _OBSERVABLE),
                         "method": Option("Correlation", "choice", "pearson", ("pearson", "spearman"))},
    }, {"enabled": _ENABLED}),
}
# Each top-level mapping section and the keys it accepts.
SECTIONS = {
    "frames": FRAMES, "execution": EXECUTION, "fit": FIT, "leaflet_cohort": LEAFLET_COHORT,
    "selections": SELECTIONS, "statistics": STATISTICS,
}
# Sections whose keys are user names: systems, populations (species → anchor
# selection) and analyses (owners above).
NAMED_SECTIONS = {
    "systems": "Independent systems: name → topology, replicas and optional composition, label and color",
    "populations": "Molecular species → one anchor atom per molecule, e.g. {POPC: 'resname POPC and name P'}",
    "analyses": "Measurements: owner → named runs",
}
TOP_LEVEL = (*SCALARS, *SECTIONS, *NAMED_SECTIONS, *PUBLICATION)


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


def describe(option):
    """What ``option`` accepts, in words, for diagnostics and the reference."""
    if option.kind == "choice":
        text = "one of " + ", ".join(map(str, option.choices))
    elif option.kind == "list" and option.choices:
        text = "a list of " + ", ".join(map(str, option.choices))
    else:
        text = {"integer": "an integer", "number": "a finite number", "boolean": "true or false",
                "list": "a list", "mapping": "a mapping"}.get(option.kind, "a nonblank string")
    if option.minimum is not None or option.maximum is not None:
        low = "" if option.minimum is None else f"{'>' if option.exclusive else '≥'} {option.minimum:g}"
        high = "" if option.maximum is None else f"{'<' if option.exclusive else '≤'} {option.maximum:g}"
        text += " " + " and ".join(part for part in (low, high) if part)
    return text + (" or null" if option.nullable else "")


def check_value(option, value, where):
    """Refuse a value outside ``option``'s declared kind, choices, range or nested fields."""
    if value is None:
        if option.nullable:
            return
        valid = False
    elif option.kind in ("text", "selection", "path"):
        valid = isinstance(value, str) and bool(value.strip())
    elif option.kind == "choice":
        valid = isinstance(value, str) and value in option.choices
    elif option.kind == "integer":
        valid = type(value) is int
    elif option.kind == "number":
        valid = type(value) in (int, float) and isfinite(value)
    elif option.kind == "boolean":
        valid = type(value) is bool
    elif option.kind == "list":
        valid = isinstance(value, (list, tuple)) and (not option.choices or all(
            isinstance(item, str) and item in option.choices for item in value))
    else:
        valid = isinstance(value, dict)
    if valid and option.kind in ("integer", "number"):
        low, high = option.minimum, option.maximum
        valid = ((low is None or (value > low if option.exclusive else value >= low))
                 and (high is None or (value < high if option.exclusive else value <= high)))
    if not valid:
        raise ValueError(f"{where} must be {describe(option)}; got {value!r}")
    if option.items is not None:
        for index, item in enumerate(value):
            check_value(option.items, item, f"{where}[{index}]")
    if option.fields is not None:
        check_mapping(option.fields, value, where)


def check_mapping(options, value, where, *, exempt=()):
    """Refuse undeclared or missing keys and check each declared value."""
    _mapping(value, where)
    unknown(value, options, where)
    missing = [key for key, option in options.items() if option.required and key not in value and key not in exempt]
    if missing:
        raise ValueError(f"{where} needs " + "; ".join(
            f"{key} ({options[key].help}: {describe(options[key])})" for key in missing))
    for key, item in value.items():
        check_value(options[key], item, f"{where}.{key}")
    return value


def owner(name):
    """The ``analyses`` owner of ``name``, with an actionable refusal."""
    if name not in ANALYSES:
        unknown((name,), ANALYSES, "analyses")
    return ANALYSES[name]


def run_options(owner_name, run_name, run, *, inherited=False):
    """Check one named run against its estimator's declared options; returns the estimator id.

    ``inherited`` (SASA) exempts ``target_selection``, which an owner-level
    key or ``selections.protein`` may supply; the expander refuses a run
    left without any.
    """
    entry = owner(owner_name)
    where = f"analyses.{owner_name}.runs.{run_name}"
    if not isinstance(run, dict):
        raise ValueError(f"{where} must be a mapping, or false to reserve the name")
    if entry.implicit:
        estimator, = entry.estimators
    else:
        estimator = run.get("estimator")
        if estimator not in entry.estimators:
            close = get_close_matches(str(estimator), list(entry.estimators), n=1)
            raise ValueError(f"{where}: estimator must be one of {', '.join(entry.estimators)}"
                             + (f" (did you mean {close[0]!r}?)" if close else ""))
    options = {**({} if entry.implicit else {"estimator": Option("Estimator", "choice", None, (estimator,))}),
               "enabled": _ENABLED, **entry.estimators[estimator]}
    check_mapping(options, run, f"{where} ({estimator})", exempt=("target_selection",) if inherited else ())
    return estimator


def declared(owner_name, estimator, key):
    """The declared default of one run option: request expansion's only source of defaults."""
    return ANALYSES[owner_name].estimators[estimator][key].default


def owner_of(estimator):
    """The analyses owner that configures ``estimator`` (``area_per_lipid``: membrane)."""
    if estimator == "area_per_lipid":
        return "membrane"
    if estimator == "sasa_burial":
        return "sasa"
    return next((name for name, entry in ANALYSES.items() if estimator in entry.estimators), None)


def check_document(raw):
    """Check every declared key, value, choice and range of a whole document.

    Cross-field rules (which systems a contrast names, replica topology
    resolution, selection syntax, physical partitions) stay with the code
    that interprets them: ``config.resolve_config`` and the request
    expanders of ``config.runs``.
    """
    if not isinstance(raw, dict):
        raise ValueError("Configuration YAML must be a mapping")
    if "project" in raw:
        raise ValueError("project was removed (#406): systems are identified by their names alone; move "
                         "project.output to the top-level output key and delete project")
    unknown(raw, TOP_LEVEL, "The configuration")
    for name, option in SCALARS.items():
        if name in raw:
            check_value(option, raw[name], name)
    for name, options in SECTIONS.items():
        if name in raw:
            check_mapping(options, raw[name], name)
    for system, spec in _mapping(raw.get("systems", {}), "systems").items():
        where = f"systems.{system}"
        for key, reason in REMOVED_SYSTEM_KEYS.items():
            if isinstance(spec, dict) and key in spec:
                raise ValueError(f"{where}.{key} was removed (#406): {reason}")
        check_mapping(SYSTEM, spec, where)
        for replica, item in spec["replicas"].items():
            check_mapping(REPLICA, item, f"{where}.replicas.{replica}")
    for species, expression in _mapping(raw.get("populations", {}), "populations").items():
        check_value(Option("Anchor atom selection", "selection"), expression, f"populations.{species}")
    for name, spec in _mapping(raw.get("analyses", {}), "analyses").items():
        entry = owner(name)
        check_mapping({**entry.options, "runs": Option("Named runs", "mapping")}, spec, f"analyses.{name}")
    publications = [name for name in PUBLICATION if name in raw]
    if len(publications) > 1:
        raise ValueError(f"Choose at most one of {', '.join(PUBLICATION)} per configuration")
    for name in publications:
        check_mapping(PUBLICATION[name], raw[name], name)


def _mapping(value, where):
    if not isinstance(value, dict):
        raise ValueError(f"{where} must be a mapping")
    return value


def json_schema():
    """A JSON Schema of the document for editor completion and validation.

    It is generated from the same declarations ``check_document`` and
    ``run_options`` enforce: kinds, choices, nullability, ranges, nested
    fields and required keys. Cross-field rules are documented in
    docs/reference/configuration.md and checked when the document is loaded.
    """
    kinds = {"integer": "integer", "number": "number", "boolean": "boolean", "list": "array", "mapping": "object"}

    def leaf(option):
        schema = {"description": option.help}
        if option.kind == "choice":
            schema["enum"] = list(option.choices) + ([None] if option.nullable else [])
        else:
            kind = kinds.get(option.kind, "string")
            schema["type"] = [kind, "null"] if option.nullable else kind
            if kind == "string":
                schema["pattern"] = r"\S"
            if kind == "array" and option.choices:
                schema["items"] = {"enum": list(option.choices)}
            if option.items is not None:
                schema["items"] = leaf(option.items)
            if option.fields is not None:
                schema.update({key: value for key, value in mapping(option.fields).items() if key != "type"})
            bounds = (("exclusiveMinimum", "exclusiveMaximum") if option.exclusive else ("minimum", "maximum"))
            for name, value in zip(bounds, (option.minimum, option.maximum)):
                if value is not None:
                    schema[name] = value
        if option.default is not None:
            schema["default"] = option.default
        return schema

    def mapping(options, extra=None, exempt=()):
        result = {"type": "object", "additionalProperties": False,
                  "properties": {**{key: leaf(option) for key, option in options.items()}, **(extra or {})}}
        required = [key for key, option in options.items() if option.required and key not in exempt]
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
        reserved = {"const": False, "description": "Reserve the run name without configuring it"}
        return {"type": "object", "minProperties": 1,
                "description": "Named runs; each name is part of the measurement key",
                "additionalProperties": {"oneOf": [*variants, reserved]}}

    analyses = {name: {**mapping(entry.options, {"runs": runs(name, entry)}), "description": entry.help}
                for name, entry in ANALYSES.items()}
    replica = mapping(REPLICA)
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema", "title": "MDscope configuration",
        "type": "object", "additionalProperties": False,
        "properties": {
            **{name: leaf(option) for name, option in SCALARS.items()},
            **{name: mapping(options) for name, options in SECTIONS.items()},
            "systems": {"type": "object", "description": NAMED_SECTIONS["systems"], "additionalProperties": mapping(
                SYSTEM, {"replicas": {"type": "object", "minProperties": 1, "additionalProperties": replica}})},
            "populations": {"type": "object", "description": NAMED_SECTIONS["populations"],
                            "additionalProperties": {"type": "string", "pattern": r"\S"}},
            "analyses": {"type": "object", "description": NAMED_SECTIONS["analyses"], "additionalProperties": False,
                         "properties": analyses},
            **{name: mapping(options) for name, options in PUBLICATION.items()},
        },
    }


def setting(cfg, section, key):
    """A section value, or its declared default when omitted or null."""
    value = (cfg.get(section) or {}).get(key)
    return SECTIONS[section][key].default if value is None else value
