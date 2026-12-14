"""Supported figure compositions and presentation settings of saved results.

This module is the single authority for what MDscope can draw. It imports no
plotting code, so configuration validation, ``mdscope catalog``, the
generated reference and publication dispatch all read the same mappings
without loading Matplotlib or any numerical file.

Four things are kept apart:

* the measurement and its scientific result shape: an exact
  ``MeasurementKey`` and the saved geometry its records resolve to
  (``categories``, ``ordered``, ``map``, ``atlas`` …), decided by the
  estimator contract and the saved receipts, never by presentation;
* the compatible visual composition (``COMPOSITIONS``), which draws one
  geometry of prepared data and is selected by the user;
* presentation settings (``FigureStyle``): fonts, line widths, markers,
  page size and resolution;
* output formats.

None of them enters a measurement request, an inference request or a
saved statistical record.
"""

from __future__ import annotations

from dataclasses import dataclass, field, fields
from math import isfinite
from typing import Literal, TYPE_CHECKING

if TYPE_CHECKING:
    from .measurements import MeasurementKey
    from .outputs import GroupKey


# The renderer route of each composition: the scalar forest, the structural sequence panels, or the saved
# record planner (categories, profiles, maps and atlases). Routes are internal; one publication section draws all.
ROUTES = ("scalar", "structural", "saved")
OUTPUT_FORMATS = ("pdf", "svg", "png")


@dataclass(frozen=True)
class Composition:
    """One supported way to draw a saved result shape.

    ``family`` is the estimator figure family it serves
    (``EstimatorDefinition.allowed_figure_families``); ``geometries`` are the
    saved result shapes it draws. A ``default`` composition is used when a
    figure request names none. A non-empty ``estimators`` restricts it to
    those estimators; otherwise it draws every estimator of its family.
    """

    id: str
    route: Literal["scalar", "structural", "saved"]
    family: Literal["scalar", "categorical", "profile", "pairwise"]
    geometries: tuple[str, ...]
    summary: str
    default: bool = False
    estimators: tuple[str, ...] = ()


COMPOSITIONS = {composition.id: composition for composition in (
    Composition("scalar_forest", "scalar", "scalar", ("scalar",),
                "Per-system estimates with intervals above direct-contrast forests; named groups share a page.",
                True),
    Composition("structural_profile", "structural", "profile", ("structural",),
                "Chain-aware RMSF, SASA and burial sequence panels or per-type points, with contrasts.", True,
                ("rmsf", "sasa", "sasa_burial")),
    Composition("category_estimates", "saved", "categorical", ("categories",),
                "System estimates and direct contrasts side by side for each exact saved group.", True),
    Composition("category_contrasts", "saved", "categorical", ("categories",),
                "Direct contrasts only, as a compact forest of the same saved groups."),
    Composition("ordered_profile", "saved", "profile", ("ordered", "step", "history"),
                "Curves along one physical axis (lag, radius, duration, elapsed time) with interval bands.", True),
    Composition("sequence_profile", "saved", "profile", ("sequence",),
                "Per-chain residue profiles with sequence annotations and direct contrasts.", True),
    Composition("spatial_map", "saved", "profile", ("map",),
                "Shared-scale maps of 2D grids or exact orthogonal slices of 3D grids.", True),
    Composition("pair_atlas", "saved", "pairwise", ("atlas",),
                "Rectangular pair atlas in bounded tiles, with an optional ordered connectivity view.", True),
)}

# Request options each saved family reads besides measurement, family and composition.
FAMILY_OPTIONS = {
    "categorical": ("category_order",),
    "profile": ("slices", "history"),
    "pairwise": ("pair_order", "connectivity"),
}


def require_composition(identifier, family=None):
    """Return a supported composition, refusing unknown or incompatible choices."""
    if identifier not in COMPOSITIONS:
        raise ValueError(f"Unknown figure composition {identifier!r}; choose one of {sorted(COMPOSITIONS)} "
                         "(mdscope catalog lists them)")
    selected = COMPOSITIONS[identifier]
    if family is not None and selected.family != family:
        raise ValueError(f"Composition {identifier!r} draws {selected.family} results, not {family}")
    return selected


def default_composition(route, geometry):
    """The default composition of one saved result shape on one renderer route."""
    for candidate in COMPOSITIONS.values():
        if candidate.route == route and candidate.default and geometry in candidate.geometries:
            return candidate.id
    raise ValueError(f"No composition draws {geometry!r} results")


def compatible_compositions(families):
    """Compositions able to draw an estimator's allowed figure families."""
    return tuple(item for item in COMPOSITIONS.values() if item.family in families)


def saved_geometries(estimator_id):
    """Saved result shapes an estimator's records can resolve to, from its contract alone.

    ``reporting.prepare`` resolves each figure from the saved receipts and
    refuses a shape outside this set, so ``mdscope catalog`` and validation
    advertise exactly the compositions publication can draw.
    """
    from .measurements import estimator_definition

    definition = estimator_definition(estimator_id)
    families, axes, rank = definition.allowed_figure_families, definition.group_axes, len(definition.intrinsic_axes)
    shapes = set()
    if "scalar" in families:
        shapes.add("scalar")
    if any(estimator_id in item.estimators for item in COMPOSITIONS.values() if "structural" in item.geometries):
        shapes.add("structural")
    if "categorical" in families:
        shapes.add("categories")
    if "pairwise" in families and axes != ("selection", "state") and (axes == ("feature_pair",) or len(axes) >= 2):
        shapes.add("atlas")
    if "profile" in families:
        if estimator_id == "single_origin_msd":
            shapes.add("history")
        elif definition.family == "distributions" and rank in (2, 3):
            shapes.add("map")
        elif "residue" in axes:
            shapes.add("sequence")
        elif rank == 1:
            shapes.add("step" if definition.intrinsic_axes == ("duration_ps",) else "ordered")
    return frozenset(shapes)


def draws(composition, estimator_id):
    """Whether a composition can draw saved records of one estimator."""
    from .measurements import estimator_definition

    item = COMPOSITIONS[composition] if isinstance(composition, str) else composition
    return (item.family in estimator_definition(estimator_id).allowed_figure_families
            and (not item.estimators or estimator_id in item.estimators)
            and bool(saved_geometries(estimator_id) & set(item.geometries)))


def route_draws(route, estimator_id):
    """Compositions of one renderer route that can draw an estimator."""
    return tuple(item.id for item in COMPOSITIONS.values()
                 if item.route == route and draws(item, estimator_id))


@dataclass(frozen=True)
class FigureStyle:
    """Validated presentation settings shared by page admission and drawing.

    Defaults reproduce the accepted figures exactly. ``font_size`` is the base
    text size and ``small_font_size`` the legend, key and annotation size, in
    points. ``line_scale`` and ``marker_scale`` multiply every drawn line
    width and marker area. ``size_scale`` multiplies every page dimension and
    ``dpi`` sets raster resolution; both enter the presentation byte budget.
    """

    dpi: int = 160
    font_size: float = 10.
    small_font_size: float = 8.
    line_scale: float = 1.
    marker_scale: float = 1.
    size_scale: float = 1.

    def rc(self):
        """Scoped Matplotlib settings; never mutate global defaults."""
        return {"svg.hashsalt": "mdscope", "font.family": "sans-serif", "font.size": self.font_size,
                "lines.linewidth": 1.5 * self.line_scale, "lines.markersize": 6. * self.marker_scale ** .5}


# Each override's inclusive range; any other key is refused.
STYLE_LIMITS = {"dpi": (72, 600), "font_size": (5., 24.), "small_font_size": (4., 20.),
                "line_scale": (.25, 4.), "marker_scale": (.25, 6.), "size_scale": (.5, 3.)}


def figure_style(spec=None):
    """Validate the limited presentation overrides of one publication."""
    if spec is None:
        return FigureStyle()
    if not isinstance(spec, dict):
        raise ValueError("style must be a mapping of presentation overrides")
    unknown = set(spec) - set(STYLE_LIMITS)
    if unknown:
        raise ValueError(f"Unknown style option(s) {sorted(unknown)}; choose from {sorted(STYLE_LIMITS)}")
    values = {}
    for item in fields(FigureStyle):
        if item.name not in spec:
            continue
        value, (low, high) = spec[item.name], STYLE_LIMITS[item.name]
        integer = item.name == "dpi"
        if (type(value) is bool or type(value) not in ((int,) if integer else (int, float))
                or not isfinite(value) or not low <= value <= high):
            kind = "an integer" if integer else "a number"
            raise ValueError(f"style.{item.name} must be {kind} from {low:g} to {high:g}; got {value!r}")
        values[item.name] = value if integer else float(value)
    return FigureStyle(**values)


@dataclass(frozen=True)
class FigurePlan:
    """Exact saved record keys and publication choices, without inference settings."""

    id: str
    family: Literal["scalar", "categorical", "profile", "pairwise"]
    record_keys: tuple[tuple[MeasurementKey, GroupKey, tuple[float | str, ...]], ...]
    system_order: tuple[tuple[str, str], ...]
    axes: tuple[str, ...]
    eligible: bool
    eligibility_reason: str | None
    scalar_composition: str | None = None
    optional_diagnostic: str | None = None
    composition: str = ""


# Default system colors, assigned in configured system order to systems without an explicit color. The
# first two are the colors earlier examples gave their two systems; the rest follow Paul Tol's muted
# scheme, distinguishable under common color-vision deficiencies. Beyond eight systems colors repeat, and
# explicit colors or labels distinguish them.
SYSTEM_PALETTE = ("#006971", "#AA4B26", "#332288", "#CC6677", "#117733", "#882255", "#88CCEE", "#999933")
NEUTRAL_INTERVAL_COLOR = "#9EAFB6"


@dataclass(frozen=True)
class ConnectivitySelection:
    """Exact ordered sequence tracks and descriptive connection settings."""

    tracks: tuple[tuple[str, tuple[tuple[str, int], ...]], ...]
    local_separation: int
    neutral_difference: float | None = None


@dataclass(frozen=True)
class SavedFigureRequest:
    """Presentation choices for one exact saved measurement."""

    measurement: MeasurementKey
    family: Literal["categorical", "profile", "pairwise"]
    slices: tuple[tuple[str, float], ...] = ()
    history: bool = False
    category_order: tuple[GroupKey, ...] = ()
    connectivity: ConnectivitySelection | None = None
    pair_order: tuple[tuple[str, ...], ...] = ()
    pair_sequence: tuple[tuple[tuple[str, str, int], ...], ...] = ()
    # Outside the repr hashed into figure IDs: a default composition keeps the
    # established ID and a selected alternative extends it (reporting/prepare.py).
    composition: str | None = field(default=None, repr=False)


@dataclass(frozen=True)
class SavedFigurePlan(FigurePlan):
    """Metadata-only plan for a saved non-scalar composition."""

    geometry: str = ""
    slice_at: tuple[int, float] | None = None
    category_order: tuple[GroupKey, ...] = ()
    connectivity: ConnectivitySelection | None = None
    pair_order: tuple[tuple[str, ...], ...] = ()
    pair_sequence: tuple[tuple[tuple[str, str, int], ...], ...] = ()
    measurement: MeasurementKey | None = None


def replica_label(systems, replica):
    """Display label of a replica key: its configured label, else the replica name."""
    return getattr(systems, "replicas", {}).get(tuple(replica), replica[1])


class SystemPresentation(dict):
    """System name → ``(label, color)``, with replica labels for replica-level series (presentation only)."""

    def __init__(self, systems, replicas=None):
        super().__init__(systems)
        self.replicas = dict(replicas or {})
