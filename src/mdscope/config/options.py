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
(``frames`` aside, which selects the scientific sample), ``memory`` and every
``budget_bytes`` bound resources only.
"""
from __future__ import annotations

import re

from dataclasses import dataclass
from difflib import get_close_matches
from math import isfinite

from ..contracts.measurements import DSSP_STATES, family_estimators
from ..contracts.reporting import (COMPOSITIONS, FAMILY_OPTIONS, OUTPUT_FORMATS, STYLE_LIMITS,
                                   FigureStyle)


@dataclass(frozen=True)
class Option:
    """One YAML key: its meaning, value kind, default (``None``: none) and the values it accepts.

    ``kind`` is ``text``, ``selection`` or ``path`` (a nonblank string),
    ``measurement`` (a measurement path ``family.estimator.run``),
    ``choice`` (one of ``choices``), ``integer``, ``number`` (finite),
    ``boolean``, ``size`` (a byte count or a size such as ``32GiB``),
    ``list`` (each item one of ``choices`` when given, or an ``items``
    option) or ``mapping`` (``fields`` when its keys are fixed).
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
# Names of runs, named selections and fits: delimiter-safe in a measurement
# path family.estimator.run and in a "@name" reference.
NAME_PATTERN = r"^[A-Za-z0-9_-]+$"
RESERVED_RUN_NAMES = ("enabled", "defaults")
RUN_NAME_SCHEMA = {"pattern": NAME_PATTERN, "not": {"enum": list(RESERVED_RUN_NAMES)}}
# A measurement path family.estimator.run of three such names.
MEASUREMENT_PATTERN = r"^[A-Za-z0-9_-]+\.[A-Za-z0-9_-]+\.[A-Za-z0-9_-]+$"
MiB = 1 << 20

DEFAULT_OUTPUT = "mdscope_results"
# System keys removed by #406, with the migration each refusal names.
REMOVED_SYSTEM_KEYS = {
    "chemistry": "the topology census and input identities record what a replica binds; delete the key",
    "condition": "the system name identifies the group; delete the key",
    "role": "set an optional quoted color \"#RRGGBB\", or omit it for the stable default palette",
}
# Top-level scalar settings.
SCALARS = {
    "output": Option("Results directory, relative to the YAML file", "path", DEFAULT_OUTPUT),
    "memory": Option("Memory MDscope may use, e.g. 32GiB (resources only); omitted, the smallest limit detected "
                     "when the work runs (cgroup, Slurm job, process limits, available memory); a value above a "
                     "detected cgroup, Slurm or process limit is reduced to it", "size", nullable=True),
}
# Top-level sections other than ``systems``, ``analyses`` and publication.
SYSTEM = {
    "topology": Option("Topology with coordinates and bonds (TPR, PSF+coordinates, PDB with CONECT …), relative to "
                       "the YAML; the default of every replica without its own topology", "path"),
    "composition": Option("Expected molecule counts of configured populations, asserted against the census each "
                          "topology binds, e.g. {POPC: 200, GM1: 0}; 0 declares an absent population, and "
                          "replica_specific a population (solvent, ions) whose count may differ between the "
                          "system's replicas", "mapping"),
    "label": Option("Display label in publications; defaults to the system name (presentation only)", "text"),
    "color": Option("Display color \"#RRGGBB\" (quoted in YAML); defaults to a stable palette color "
                    "(presentation only)", "text"),
    "replicas": _required("Independent replicas: name → {trajectory, topology, fit_references, label}",
                          "mapping"),
}
REPLICA = {
    "trajectory": _required("Trajectory file, relative to the YAML", "path"),
    "topology": Option("This replica's own topology (e.g. a different solvent count); defaults to "
                       "systems.<name>.topology", "path"),
    "fit_references": Option("This replica's reference coordinates per named fit, fit name → file in its "
                             "topology's atom order; each overrides fits.<name>.reference for this replica",
                             "mapping"),
    "label": Option("Display label of replica-level outputs; defaults to the replica name (presentation only)",
                    "text"),
}
FRAMES = {
    "unit": Option("Unit of start, stop and stride: frame (source-frame indices) or physical time (ps, ns) on "
                   "the trajectory's stored timestamps", "choice", "frame", ("frame", "ps", "ns")),
    "start": Option("First sampled frame index, or the time of the first stored frame sampled (at or after "
                    "it); omitted: the first frame", "number", minimum=0, nullable=True),
    "stop": Option("Exclusive end: frame index or time, after start; null reads to the end", "number",
                   nullable=True),
    "stride": Option("Frames between samples, or the sampling interval in time (a whole number of stored "
                     "intervals); omitted: every stored frame", "number", minimum=0, exclusive=True, nullable=True),
}
EXECUTION = {
    "chunk_frames": _count("Frames per evidence chunk (resources only)", 100),
    "encoding": Option("Evidence encoding (resources only)", "choice", "npy", ("npy", "parquet-snappy")),
}
FIT = {
    "selection": _required("Fit sites: atoms each frame is superposed onto the reference by (unweighted least "
                           "squares) before the RMSD and RMSF runs naming this fit are measured"),
    "reference": Option("Reference coordinates in topology atom order; defaults to each replica's topology "
                        "coordinates (replicas.<name>.fit_references overrides it per replica)", "path"),
}
# Top-level and replica keys removed by #406, with the migration each refusal names.
REMOVED_KEYS = {
    "project": "systems are identified by their names alone; move project.output to the top-level output key and "
               "delete project",
    "fit": "define named alignments under fits: {<name>: {selection, reference}} and name one in every rmsd and "
           "rmsf run (fit: <name>)",
    **{name: "use one publication section; it selects baseline figures automatically and takes per-measurement "
             "overrides under publication.figures: {<family.estimator.run>: {composition, …}}"
       for name in ("scalar_publication", "structural_publication", "saved_publication")},
}
REMOVED_STATISTICS_KEYS = {
    "contrast": "name every direct contrast under statistics.contrasts: {<name>: [reference, target]}",
}
REMOVED_REPLICA_KEYS = {
    "fit_reference": "set fit_references: {<fit name>: <path>} for each named fit this replica overrides",
}
LEAFLET_COHORT = {
    "frame": _count("Frame whose leaflet membership is held fixed for fixed-cohort runs; the cohort is every "
                    "configured population's anchors, so each must lie in one of two leaflet bands", 0, minimum=0),
    "axis": Option("Membrane normal along which membership is resolved", "choice", "z", AXIS),
}
STATISTICS = {
    "seed": _count("Resampling seed", 0, minimum=0),
    "draws": _count("Bootstrap draws", 2000),
    "window_ps": Option("Physical window [start, stop] in ps; null uses each system's own shared coverage", "list",
                        nullable=True, items=Option("Time in ps", "number")),
    "block_frames": _count("Block length in frames; null chooses it from the autocorrelation", nullable=True),
    "min_effective": _count("Minimum effective samples for an interval", 20),
    "min_blocks": _count("Minimum blocks for an interval", 10),
    "contrasts": Option("Named direct contrasts: name → [reference, target], two configured systems (target minus "
                        "reference); null or omitted for none", "mapping", nullable=True),
    "budget_bytes": _count("Inference scratch bound per measurement (resources only)", 64 * MiB, minimum=4096),
}
_STYLE = {name: Option(f"Figure {name.replace('_', ' ')} from {lo:g} to {hi:g}",
                       "integer" if name == "dpi" else "number", getattr(FigureStyle(), name),
                       minimum=lo, maximum=hi)
          for name, (lo, hi) in STYLE_LIMITS.items()}
_SLICE = {"axis": _required("Map axis held fixed", "choice", AXIS), "at": _required("Physical coordinate in Å",
                                                                                     "number")}
_CONNECTIVITY = {
    "tracks": _required("Two ordered tracks [{label, nodes: [{id, position}]}]", "list"),
    "local_separation": _required("Smallest sequence separation drawn as a long-range link", "integer", minimum=1),
    "neutral_difference": Option("Contrasts within this magnitude are drawn as neutral", "number", nullable=True,
                                 minimum=0),
}
FIGURE = {
    "enabled": Option("Draw this figure; false omits the measurement's baseline figure", "boolean", True),
    "scientific_id": Option("The measurement's exact identity printed by mdscope plan; refused when stale", "text"),
    "composition": Option("Visual composition; defaults to the baseline composition of the saved result shape",
                          "choice", None, tuple(COMPOSITIONS)),
    "family": Option("Figure family when no composition is named", "choice", None,
                     ("scalar", *FAMILY_OPTIONS)),
    "slices": Option("Physical slices [{axis, at}] of a map", "list",
                     items=Option("One slice", "mapping", fields=_SLICE)),
    "history": Option("Draw the saved time history of a profile (supplementary; never a baseline figure)", "boolean",
                      False),
    "category_order": Option("Exact category group order", "list", items=Option("A group identity", "list")),
    "pair_order": Option("Two ordered exact pair axes", "list"),
    "connectivity": Option("Pair connectivity tracks {tracks, local_separation, neutral_difference}", "mapping",
                           fields=_CONNECTIVITY),
}
PUBLICATION = {
    "publication": {
        "systems": Option("Ordered system names to publish; defaults to every configured system", "list",
                          items=Option("A configured system name", "text")),
        "contrasts": Option("Named contrasts of the statistics generation to draw; each needs both its systems "
                            "published; omitted draws every saved contrast between published systems", "list",
                            nullable=True, items=Option("A statistics.contrasts name", "text")),
        "formats": Option("Output formats", "list", ["pdf", "svg"], OUTPUT_FORMATS),
        "style": Option("Common figure aesthetics: " + ", ".join(_STYLE), "mapping", fields=_STYLE),
        "budget_bytes": _count("Publication read and page bound (resources only); null uses 128 MiB", nullable=True,
                               minimum=16),
        "baseline": Option("Draw every configured measurement's baseline figure from its saved result shape; false "
                           "draws only the measurements named under figures", "boolean", True),
        "figures": Option("Per-measurement overrides: family.estimator.run → {enabled, composition | family, "
                          "slices, history, category_order, pair_order, connectivity}, or a list of them for "
                          "several distinct figures of one measurement", "mapping"),
        "mode": Option("Scalar forests: one combined page per named composition, or one figure per scalar",
                       "choice", "combined", ("combined", "separate")),
        "compositions": Option("Named scalar forest compositions: name → exact scalar identities", "mapping"),
        "annotations": Option("Sequence annotations: {sequence: [{kind, chain, label, …}]}", "mapping"),
        "study_label": Option("One short display line naming the study", "text"),
    },
}


@dataclass(frozen=True)
class Family:
    """One scientific family of ``analyses``: each estimator's run options.

    Families and their estimators are those of the measurement catalog
    (``contracts.measurements``); ``hydrogen_bonds`` also offers the two
    contact estimators whose partners are qualified by hydrogen bonds
    (``SHARED_ESTIMATORS``). A family mapping holds ``enabled``, optional
    ``defaults`` and ``estimator → run name → options``.
    """

    help: str
    estimators: dict[str, dict[str, Option]]


_ENABLED = Option("Set false to keep the entry without computing it", "boolean", True)
# Accepted so that existing configurations still load; frame producers size their work from memory (#411).
_UNUSED_BUDGET = _count("Unused: frame measurements size their work from the top-level memory allowance; delete "
                        "this key", minimum=256)
_SITES = _required("Ordered site selections", "list", items=Option("Site selection", "selection"))
_ENDPOINTS = Option("Site weighting per site: atom, cog or com (torsions: atom); defaults to cog, or atom for "
                    "torsions", "list", choices=("atom", "cog", "com"))
_AXIS_VECTOR = Option("Fixed source-frame axis [x, y, z]", "list", [0, 0, 1], items=Option("Component", "number"))
_VECTOR = Option("Molecular vector from two endpoints or one selection's principal axis", "choice", "endpoints",
                 ("endpoints", "principal"))
_MEMBRANE_AXIS = Option("Membrane normal", "choice", "z", AXIS)
_MEMBRANE_RUN = {"axis": _MEMBRANE_AXIS, "budget_bytes": _UNUSED_BUDGET}
_ANCHORS = _required("Membrane anchor atoms (one per lipid)")
_SASA = {
    "target_selection": _required("Atoms whose surface is measured"),
    "occluder_selection": Option("Atoms that occlude the target; defaults to the target", "selection"),
    "algorithm": Option("Surface algorithm", "choice", "shrake_rupley", ("shrake_rupley", "lee_richards")),
    "probe_radius_A": Option("Probe radius in Å", "number", 1.4, minimum=0),
    "element_radii_A": Option("Element radius overrides in Å, e.g. {C: 1.7}", "mapping"),
    "n_points": _count("Shrake–Rupley sphere points; null keeps the backend default", nullable=True),
    "n_slices": _count("Lee–Richards slices; null keeps the backend default", nullable=True),
    "atom_sasa_expected_matches": _count("Exact number of target atoms the backend must report", nullable=True,
                                         minimum=0),
    "grouping": Option("Report per residue or per bonded molecular type", "choice", "residue",
                       ("residue", "molecular_type")),
    "eligible_atoms": Option("Atoms required for a complete group", "choice", "all", ("all", "heavy")),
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
    "budget_bytes": _UNUSED_BUDGET,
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
    "budget_bytes": _UNUSED_BUDGET,
}
_DISPLACEMENT = {
    "anchors": _required("One anchor atom per molecule"),
    "axis": Option("Membrane normal; displacement is lateral", "choice", "z", AXIS),
    "grouping": Option("Whole leaflets or per molecular type", "choice", "leaflet", ("leaflet", "molecular_type")),
    "reference_frame": Option("Lateral frame displacement is measured in: laboratory (the trajectory's own "
                              "coordinates) or membrane (after removing, over every interval, the equal-weight mean "
                              "displacement of every bound lipid marker of the configured populations)", "choice",
                              "laboratory", ("laboratory", "membrane")),
    "budget_bytes": _count("MSD inference scratch bound in bytes (resources only); recording the source rows "
                           "sizes itself from the top-level memory allowance", 64 * MiB, minimum=4096),
}
# One regular axis {start, stop, width} in Å: stop - start is an exact whole
# number of widths (``config.normalize.regular_edges``).
_EDGES = Option("Explicit ordered bin edges in Å per grid axis (also nonuniform); exclusive with bins", "list",
                items=Option("Edges of one axis", "list"))
_EXTENT = _positive("Symmetric boundaries from -extent to +extent in Å around the grid origin")
# Automatic boundaries (``config.runs``, ``core.grids``): an axis without start and stop or extent is
# resolved, once for every replica of every system, to the widest multiple of its width around the origin
# that every sampled periodic cell supports. Its width is the axis's own, else the shared bins.width, else
# the estimator's declared default below.
CARTESIAN_AXIS = {"start": Option("First edge in Å, with stop (a custom regular axis)", "number"),
                  "stop": Option("Last edge in Å, with start", "number"),
                  "extent": _EXTENT, "width": _positive("This axis's bin width in Å (default: the shared width)")}
# The radius an automatic RDF cutoff never exceeds; below it, the cutoff is the largest multiple of the
# width that every sampled periodic cell admits (``core.grids``).
RDF_AUTOMATIC_STOP_A = 15.0


def _cartesian_bins(width):
    return Option(f"Regular bins in Å: shared {{width, extent}} and per-axis {{start, stop | extent, width}} for "
                  "the grid's axes (the density axis in 1D, x and y in 2D, x, y and z in 3D); an axis without "
                  f"start and stop or extent gets automatic boundaries; width {width:g} Å unless set; omitted "
                  "(with no edges_A): every axis automatic; exclusive with edges_A", "mapping",
                  fields={"width": _positive(f"Bin width in Å shared by the axes (default {width:g})", width),
                          "extent": _EXTENT,
                          **{axis: Option(f"The {axis} axis: start and stop, or extent; width", "mapping",
                                          fields=CARTESIAN_AXIS) for axis in AXIS}})


def _density(width):
    return {
        "edges_A": _EDGES,
        "bins": _cartesian_bins(width),
        "population": _required("Atoms whose density is measured"),
        "reference": Option("Grid origin: the box center, the membrane midplane, the midpoint of two domains (2D) "
                            "or the periodic geometric center of the center selection", "choice", "box_center",
                            ("box_center", "membrane", "domain_pair", "selection")),
        "membrane": Option("Membrane atoms for a membrane-centered grid", "selection"),
        "center": Option("Atoms whose periodic geometric center is the grid origin in every frame (reference: "
                         "selection); it translates the grid, never rotates it", "selection"),
        "axis": Option("Grid axis", "choice", "z", AXIS),
        "weighting": Option("Number or mass density", "choice", "number", ("number", "mass")),
        "grouping": Option("One selection or per molecular type", "choice", "selection",
                           ("selection", "molecular_type")),
        "leaflets": Option("Split molecular types by leaflet", "boolean", False),
        "budget_bytes": _UNUSED_BUDGET,
    }


_PLANAR = {"domain_pair": Option("Two ordered domain selections defining the 2D frame", "list",
                                 items=Option("Domain selection", "selection")),
           "direction_xy": Option("Fixed in-plane direction [x, y]", "list", items=Option("Component", "number"))}
_STRUCTURE = _required("Atoms measured")
_FIT_NAME = _required("Named alignment (a name under fits) each frame is superposed with before this run is "
                      "measured; it may differ from the measured atoms", "text")
_PATH = "a configured measurement path family.estimator.run"
_EVENTS = _required(f"Residue × residue occupancy parent: {_PATH}", "measurement")
_OBSERVABLE = {"measurement": _required(f"Parent: {_PATH}", "measurement"),
               "group": _required("The parent's exact canonical group identity", "list",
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
_GYRATION = {"selection": _STRUCTURE, "weights": Option("Atom weights", "choice", "mass", ("mass", "equal"))}
_LOCAL_REFERENCE = "composition_enrichment"
# Contact estimators also configured under hydrogen_bonds, where hydrogen-bond
# triplets qualify the partners: one estimator contract, two chemistries.
SHARED_ESTIMATORS = ("connected_partner_fraction", "shared_entity_bridge_occupancy")

ANALYSES = {
    "membrane": Family("Membrane geometry, order and area per lipid", {
        "area_per_lipid": {"anchors": _required("Headgroup anchor atoms (one per lipid) whose projected leaflet "
                                                "area is measured"), "axis": _MEMBRANE_AXIS},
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
            "grouping": Option("Per residue or the whole selection", "choice", "residue", ("residue", "selection"))},
    }),
    "geometry": Family("Source-frame molecular geometry", {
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
        "minimum_distance_proximity": {"sites": _SITES, "budget_bytes": _UNUSED_BUDGET},
    }),
    "structure": Family("Protein structure, fluctuation, secondary structure and surface area", {
        "rmsd": {"selection": _STRUCTURE, "fit": _FIT_NAME},
        "rmsf": {"selection": _STRUCTURE, "fit": _FIT_NAME,
                 "sites": Option("CA atoms or every selected atom per residue", "choice", "ca", ("ca", "selected"))},
        "radius_of_gyration": _GYRATION,
        "shape_anisotropy": _GYRATION,
        "dssp": {"selection": _STRUCTURE,
                 "backend_version": Option("Exact mkdssp version; omit to detect and pin with mdscope resolve",
                                           "text"),
                 "state_groups": Option("Occupancy labels mapped to distinct DSSP codes, e.g. {helix: HGI}; "
                                        f"omission reports every full state of {DSSP_STATES}", "mapping")},
        "sasa": _SASA,
        "sasa_burial": {
            "isolated": _required("The isolated-target SASA run: a path structure.sasa.<run>", "measurement"),
            "environment": _required("The SASA run of the same target in its environment: a path "
                                     "structure.sasa.<run>", "measurement")},
    }),
    "displacement": Family("Lateral mean-squared displacement and diffusion", {
        "single_origin_msd": _DISPLACEMENT, "multi_origin_msd": _DISPLACEMENT,
        "diffusion_coefficient": {**_DISPLACEMENT, "fit_window_ps": _required(
            "Fit interval [start, stop] in ps", "list", items=Option("Time in ps", "number"))},
    }),
    "distributions": Family("Cartesian densities and radial distributions", {
        "density_1d": _density(1.0), "density_2d": {**_density(2.0), **_PLANAR}, "density_3d": _density(2.0),
        "rdf": {"edges_A": _EDGES,
                "bins": Option(f"Regular radial bins in Å {{start, stop, width}}; an omitted stop is automatic: "
                               f"the largest multiple of width up to {RDF_AUTOMATIC_STOP_A:g} Å that every sampled "
                               "periodic cell admits (aqueous: every sampled orthorhombic cell); omitted (with no edges_A): 0.1 Å bins from 0 with an "
                               "automatic stop; exclusive with edges_A", "mapping",
                               fields={"start": Option("First edge in Å (default 0)", "number", 0.0, minimum=0),
                                       "stop": Option("Last edge in Å; omitted: automatic", "number"),
                                       "width": _positive("Bin width in Å (default 0.1)", 0.1)}),
                "reference": _required("Normalization reference", "choice", ("bulk", "aqueous")),
                "target": _required("Reference atoms"), "partner": _required("Partner atoms"),
                "partner_name": Option("Scientific partner label", "text", "partner"),
                "membrane": Option("Membrane atoms for the aqueous reference", "selection"),
                "half_width_A": _positive("Aqueous exclusion half-width in Å"),
                "axis": Option("Membrane normal for the aqueous reference", "choice", "z", AXIS),
                "budget_bytes": _UNUSED_BUDGET},
    }),
    "contacts": Family("Geometric contacts, coordination and enrichment", {
        **{name: _CONTACT for name in family_estimators("contacts") if name != _LOCAL_REFERENCE},
        _LOCAL_REFERENCE: {**_CONTACT, "reference": Option("Matched local reference region atoms",
                                                                   "selection")},
    }),
    "hydrogen_bonds": Family("Hydrogen bonds and H-bond-qualified partners", {
        name: _HBOND for name in (*family_estimators("hydrogen_bonds"), *SHARED_ESTIMATORS)
    }),
    "derived": Family("Saved-only reductions of configured parents", {
        "restricted_mean_episode_duration": {"events": _EVENTS, "horizon_ps": _HORIZON, "gap_ps": _GAP},
        "event_survival_function": {
            "events": _EVENTS, "horizon_ps": _HORIZON, "gap_ps": _GAP,
            "duration_step_ps": _positive("Regular evaluation step dividing horizon_ps")},
        "state_conditioned_mean": {
            "state": _parent("A configured parent {measurement, group} with codes and label (DSSP) or present "
                             "(events)", _STATE),
            "outcome": _parent("A configured observable {measurement, group}", _OBSERVABLE)},
        "correlations": {"x": _parent("A configured observable {measurement, group}", _OBSERVABLE),
                         "y": _parent("A configured observable {measurement, group}", _OBSERVABLE),
                         "method": Option("Correlation", "choice", "pearson", ("pearson", "spearman"))},
    }),
}
# Keys of a family mapping besides its estimators.
FAMILY_KEYS = {
    "enabled": _ENABLED,
    "defaults": Option("Shared run options of this family: run > family default > estimator default; each key "
                       "must be an option some configured run of the family takes from it", "mapping"),
}


def _check_catalog():
    """Refuse an authority whose families drift from the measurement catalog."""
    from ..contracts.measurements import estimator_definitions

    catalog = {}
    for definition in estimator_definitions():
        catalog.setdefault(definition.family, set()).add(definition.id)
    for family, entry in ANALYSES.items():
        expected = catalog.get(family, set()) | (set(SHARED_ESTIMATORS) if family == "hydrogen_bonds" else set())
        if set(entry.estimators) != expected:
            raise RuntimeError(f"analyses.{family} declares {sorted(entry.estimators)}, but the measurement catalog "
                               f"has {sorted(expected)}")
    if set(catalog) != set(ANALYSES):
        raise RuntimeError("The analyses families differ from the measurement catalog families")


_check_catalog()
# Each top-level mapping section and the keys it accepts.
SECTIONS = {
    "frames": FRAMES, "execution": EXECUTION, "leaflet_cohort": LEAFLET_COHORT,
    "statistics": STATISTICS,
}
# Sections whose keys are user names: systems, populations (species → anchor
# selection), selections (name → atom selection) and analyses (families above).
NAMED_SECTIONS = {
    "systems": "Independent systems: name → topology, replicas and optional composition, label and color",
    "populations": "Molecular species → one anchor atom per molecule, e.g. {POPC: 'resname POPC and name P'}",
    "selections": "Named atom selections: name → MDAnalysis expression, or \"@other\" for another name; any atom "
                  "selection option, fit or population anchor may be the quoted reference \"@name\"",
    "fits": "Named structural alignments: name → {selection, reference}; every rmsd and rmsf run names one with "
            "fit: <name>, and a study without them needs none",
    "analyses": "Measurements: family → estimator → run name → options",
}
TOP_LEVEL = (*SCALARS, *SECTIONS, *NAMED_SECTIONS, *PUBLICATION)


# Keys no longer accepted anywhere, each with its migration. They are refused with this remedy, never ignored.
RETIRED_KEYS = {
    "msd_trajectory": "displacement is reconstructed from the replica's own trajectory over every stored frame, so a "
                      "separately unwrapped trajectory is neither needed nor read; delete the key",
    "periodic": "periodic images are derived from the trajectory: a frame that records a cell is measured with "
                "its molecules reconstructed and its neighborhoods taken as minimum images in that cell, and one "
                "without a cell as an isolated configuration; delete the key",
}


def unknown(keys, allowed, where):
    """Refuse keys outside ``allowed`` with the closest declared key as a hint, and retired keys with their migration."""
    extra = [key for key in keys if key not in allowed]
    if not extra:
        return
    retired = [key for key in extra if key in RETIRED_KEYS]
    if retired:
        raise ValueError(f"{where}: {retired[0]} is no longer accepted; {RETIRED_KEYS[retired[0]]}")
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
                "list": "a list", "mapping": "a mapping", "size": "a byte count or a size such as 32GiB",
                "measurement": "a measurement path family.estimator.run"}.get(option.kind, "a nonblank string")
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
    elif option.kind == "measurement":
        valid = isinstance(value, str) and re.fullmatch(MEASUREMENT_PATTERN, value) is not None
    elif option.kind == "choice":
        valid = isinstance(value, str) and value in option.choices
    elif option.kind == "integer":
        valid = type(value) is int
    elif option.kind == "number":
        valid = type(value) in (int, float) and isfinite(value)
    elif option.kind == "boolean":
        valid = type(value) is bool
    elif option.kind == "size":
        from ..core.resources import parse_size

        try:
            valid = bool(parse_size(value))
        except ValueError:
            valid = False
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


def family(name):
    """The ``analyses`` family ``name``, with an actionable refusal."""
    if name not in ANALYSES:
        unknown((name,), ANALYSES, "analyses")
    return ANALYSES[name]


def run_options(family_name, estimator, run, where):
    """Check one named run, family defaults applied, against its estimator's declared options."""
    if not isinstance(run, dict):
        raise ValueError(f"{where} must be a mapping of options ({{}} when every required option has a default)")
    return check_mapping({"enabled": _ENABLED, **family(family_name).estimators[estimator]}, run,
                         f"{where} ({estimator})")


def declared(family_name, estimator, key):
    """The declared default of one run option: request expansion's only source of estimator defaults."""
    return ANALYSES[family_name].estimators[estimator][key].default


def families_of(estimator):
    """The families configuring ``estimator``: its catalog family, and hydrogen_bonds for a shared estimator."""
    return [name for name, entry in ANALYSES.items() if estimator in entry.estimators]


def check_document(raw):
    """Check every declared key, value, choice and range of a whole document.

    Cross-field rules (which systems a contrast names, replica topology
    resolution, selection syntax, physical partitions) stay with the code
    that interprets them: ``config.resolve_config`` and the request
    expanders of ``config.runs``.
    """
    if not isinstance(raw, dict):
        raise ValueError("Configuration YAML must be a mapping")
    for key, reason in REMOVED_KEYS.items():
        if key in raw:
            raise ValueError(f"{key} was removed (#406): {reason}")
    unknown(raw, TOP_LEVEL, "The configuration")
    for name, option in SCALARS.items():
        if name in raw:
            check_value(option, raw[name], name)
    for key, reason in REMOVED_STATISTICS_KEYS.items():
        if isinstance(raw.get("statistics"), dict) and key in raw["statistics"]:
            raise ValueError(f"statistics.{key} was replaced: {reason}")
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
            for key, reason in REMOVED_REPLICA_KEYS.items():
                if isinstance(item, dict) and key in item:
                    raise ValueError(f"{where}.replicas.{replica}.{key} was removed (#406): {reason}")
            check_mapping(REPLICA, item, f"{where}.replicas.{replica}")
    for species, expression in _mapping(raw.get("populations", {}), "populations").items():
        check_value(Option("Anchor atom selection", "selection"), expression, f"populations.{species}")
    from .normalize import analysis_runs, fit_library, population_anchors

    population_anchors(raw)
    fits = fit_library(raw)
    for system, spec in raw.get("systems", {}).items():
        for replica, item in spec["replicas"].items():
            where = f"systems.{system}.replicas.{replica}.fit_references"
            for name, path in (item.get("fit_references") or {}).items():
                if name not in fits:
                    unknown((name,), sorted(fits) or ("<a name of fits>",), where)
                check_value(Option("Reference coordinates", "path"), path, f"{where}.{name}")
    analysis_runs(raw)
    if "publication" in raw:
        check_mapping(PUBLICATION["publication"], raw["publication"], "publication")
        for path, overrides in (raw["publication"].get("figures") or {}).items():
            where = f"publication.figures.{path}"
            check_value(Option("A measurement path", "measurement"), path, f"publication.figures key {path!r}")
            if not isinstance(overrides, list):
                overrides = [overrides]
            elif not overrides:
                raise ValueError(f"{where} lists no figures; give one override mapping or several")
            for index, override in enumerate(overrides):
                check_mapping(FIGURE, override, where if len(overrides) == 1 else f"{where}[{index}]")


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
        elif option.kind == "size":
            schema["type"] = ["integer", "string", "null"] if option.nullable else ["integer", "string"]
            schema["pattern"] = r"^\s*\d+(\.\d+)?\s*[KMGTkmgt]?i?[Bb]?\s*$"
            schema["minimum"] = 1
        else:
            kind = kinds.get(option.kind, "string")
            schema["type"] = [kind, "null"] if option.nullable else kind
            if kind == "string":
                schema["pattern"] = MEASUREMENT_PATTERN if option.kind == "measurement" else r"\S"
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

    def runs(entry, options):
        # Required options may come from the family defaults, so a run schema requires none.
        run = mapping(options, {"enabled": leaf(_ENABLED)}, tuple(options))
        if {"bins", "edges_A"} <= set(options):
            run["not"] = {"required": ["bins", "edges_A"]}
        return {"type": "object", "minProperties": 1, "description": "Named runs; each name is part of the "
                "measurement path family.estimator.run", "propertyNames": RUN_NAME_SCHEMA,
                "additionalProperties": run}

    def defaults(entry):
        shared = {}
        for options in entry.estimators.values():
            for key, option in options.items():
                variants = shared.setdefault(key, [])
                if leaf(option) not in variants:
                    variants.append(leaf(option))
        return {"type": "object", "additionalProperties": False, "description": FAMILY_KEYS["defaults"].help,
                "properties": {key: items[0] if len(items) == 1 else {"anyOf": items}
                               for key, items in shared.items()}}

    analyses = {name: {"type": "object", "additionalProperties": False, "description": entry.help, "properties": {
        "enabled": leaf(_ENABLED), "defaults": defaults(entry),
        **{estimator: runs(entry, options) for estimator, options in entry.estimators.items()}}}
        for name, entry in ANALYSES.items()}
    publication = mapping(PUBLICATION["publication"])
    figure = mapping(FIGURE)
    publication["properties"]["figures"].update(
        propertyNames={"pattern": MEASUREMENT_PATTERN},
        additionalProperties={"anyOf": [figure, {"type": "array", "minItems": 1, "items": figure}]})
    sections = {name: mapping(options) for name, options in SECTIONS.items()}
    sections["statistics"]["properties"]["contrasts"].update(
        propertyNames={"pattern": NAME_PATTERN},
        additionalProperties={"type": "array", "minItems": 2, "maxItems": 2, "uniqueItems": True,
                              "items": {"type": "string", "pattern": r"\S"}})
    replica = mapping(REPLICA)
    replica["properties"]["fit_references"].update(
        propertyNames={"pattern": NAME_PATTERN}, additionalProperties={"type": "string", "pattern": r"\S"})
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema", "title": "MDscope configuration",
        "type": "object", "additionalProperties": False,
        "properties": {
            **{name: leaf(option) for name, option in SCALARS.items()},
            **sections,
            "frames": {**mapping(FRAMES), "if": {"properties": {"unit": {"enum": ["ps", "ns"]}}, "required": ["unit"]},
                       "else": {"description": "Frame indices are integers",
                                "properties": {key: {"type": ["integer", "null"]} for key in ("start", "stop", "stride")}}},
            "systems": {"type": "object", "description": NAMED_SECTIONS["systems"], "additionalProperties": mapping(
                SYSTEM, {"replicas": {"type": "object", "minProperties": 1, "additionalProperties": replica}})},
            "populations": {"type": "object", "description": NAMED_SECTIONS["populations"],
                            "additionalProperties": {"type": "string", "pattern": r"\S"}},
            "selections": {"type": "object", "description": NAMED_SECTIONS["selections"],
                           "propertyNames": {"pattern": NAME_PATTERN},
                           "additionalProperties": {"type": "string", "pattern": r"\S"}},
            "fits": {"type": "object", "description": NAMED_SECTIONS["fits"], "propertyNames": {"pattern": NAME_PATTERN},
                     "additionalProperties": mapping(FIT)},
            "analyses": {"type": "object", "description": NAMED_SECTIONS["analyses"], "additionalProperties": False,
                         "properties": analyses},
            "publication": publication,
        },
    }


def setting(cfg, section, key):
    """A section value, or its declared default when omitted or null."""
    value = (cfg.get(section) or {}).get(key)
    return SECTIONS[section][key].default if value is None else value
