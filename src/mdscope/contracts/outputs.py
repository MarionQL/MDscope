"""Dependency-free evidence contracts: observation states, frame grids and bindings.

Producers, persistence, inference and reporting consume these types.
Numerical validation imports array tools only when called.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import IntEnum
import json
from typing import Protocol, TYPE_CHECKING


# Imports used for numerical validation are local so schema-only callers stay light.
if TYPE_CHECKING:
    from numpy.typing import NDArray

    from .measurements import EstimatorDefinition, MeasurementKey


# (system, replica): the configured system name and the replica name within it.
ReplicaKey = tuple[str, str]
# Persisted evidence manifest format. Version 2 keys replicas by (system, replica)
# (#406); generations of other versions are refused, never reinterpreted.
EVIDENCE_VERSION = 2
GroupKey = tuple[str, ...]
EvidenceRole = str


def valid_replica(replica) -> bool:
    """A ``ReplicaKey``: two nonblank strings, system then replica."""
    return (isinstance(replica, tuple) and len(replica) == 2
            and all(isinstance(part, str) and part.strip() for part in replica))


class ObservationState(IntEnum):
    """Logical status independent of numerical values and sparse presence."""

    OBSERVED = 0
    ABSENT_POPULATION = 1
    MISSING_OBSERVATION = 2
    INVALID_DENOMINATOR = 3


@dataclass(frozen=True)
class FrameRange:
    """Half-open interval of original sample ordinals."""

    start: int
    stop: int

    def __post_init__(self):
        if type(self.start) is not int or type(self.stop) is not int or not 0 <= self.start < self.stop:
            raise ValueError("Invalid sample ordinal range")


@dataclass(frozen=True)
class PhysicalWindow:
    """Inclusive physical-time interval in ps."""

    start_ps: float
    stop_ps: float

    def __post_init__(self):
        from math import isfinite

        if not all(map(isfinite, (self.start_ps, self.stop_ps))) or self.start_ps > self.stop_ps:
            raise ValueError("Invalid physical time window")


class EvidenceRequest(Protocol):
    """Read-only portion of a configured measurement needed by evidence I/O."""

    @property
    def key(self) -> MeasurementKey: ...

    @property
    def grouping(self) -> tuple[str, ...]: ...

    @property
    def dependencies(self) -> tuple[MeasurementKey, ...]: ...

    def scientific_fingerprint(self) -> str: ...


RMSD_CORRESPONDENCE_PREFIX = "rmsd-fit-and-measurement:"


@dataclass(frozen=True)
class EvidenceBinding:
    """Exact configured request and topology-bound scientific membership receipt."""

    key: MeasurementKey
    topology_id: str
    grouping_id: str
    bound_scientific_id: str
    bonded_population_bound: bool
    grouping_axes: tuple[str, ...]
    marker_population: tuple[tuple[str, int], ...] = ()
    eligible_population: tuple[tuple[str, int], ...] = ()
    # Fitted measurements: the canonical, topology-independent identity of the
    # fit sites and their reference coordinates ("" when it is undefined).
    # RMSD tags a combined fit and measurement-site correspondence.
    fit_correspondence: str = ""
    # Replica-local profile membership. Kept apart from system composition.
    profile_population: tuple[tuple[str, int, float], ...] = ()
    radial_population: tuple[int, int, int] = ()  # target, partner, overlap
    displacement_cohorts: tuple[tuple[GroupKey, tuple[int, ...]], ...] = ()
    displacement_source_id: str = ""

    @property
    def requires_bonded_population(self) -> bool:
        """APL and #353 membrane runs count physical lipids; SASA depends on the declared grouping."""
        return self.key.estimator_id in _MEMBRANE_POPULATIONS or (
            self.key.estimator_id in {"single_origin_msd", "multi_origin_msd", "diffusion_coefficient"}
        ) or (
            self.key.estimator_id in {"sasa", "sasa_burial", "density_1d", "density_2d", "density_3d"}
            and "molecular_type" in self.grouping_axes
        )

    @classmethod
    def from_resolved(cls, request, table, receipts):
        """Bind a #349 configured request to the matching preflight receipt."""
        receipt = receipts[request.key]
        if ((receipt.topology_id, receipt.grouping_id) != (table.topology_id, table.grouping_id)
                or tuple(selection.selection for selection in receipt.selections) != request.selections
                or any(selection.topology_id != table.topology_id for selection in receipt.selections)):
            raise ValueError("Incompatible resolved measurement receipt")
        from collections import Counter

        def census(indices):
            return tuple(sorted(Counter(str(table.molecule_type[i]) for i in indices).items()))

        # Every binding of a bonded population records the bound system
        # composition, so inference can hold replicas to their declared system.
        from .measurements import estimator_definition

        profile = estimator_definition(request.key.estimator_id).family == "distributions"
        if profile:
            return _profile_binding(cls, request, table, receipt, census)
        if request.key.estimator_id in _MEMBRANE_GEOMETRY and table.bonded_population_bound:
            _check_membrane_binding_budget(request, table, receipt.selections[0].atom_indices)
        membrane = request.key.estimator_id in _MEMBRANE_GEOMETRY or request.coordinate_role == "validated_msd_source"
        markers = table.anchor_indices if membrane else set(table.anchor_indices.tolist())
        eligible = ()
        if request.key.estimator_id in _ANCHORED_POPULATIONS and table.bonded_population_bound:
            # Comparable anchors: the configured one-per-lipid marker subset, by species.
            if membrane:
                import numpy as np

                eligible = census(np.intersect1d(markers, receipt.selections[0].atom_indices, assume_unique=True))
            else:
                eligible = census(markers.intersection(receipt.selections[0].atom_indices.tolist()))
        elif request.coordinate_role == "validated_msd_source":
            selected = dict(census(receipt.selections[0].atom_indices))
            if request.grouping == ("molecular_type", "leaflet"):
                declared = table.absent_species if selected else (*table.absent_species, *dict(census(markers)))
                for species in declared:
                    selected.setdefault(species, 0)
            eligible = tuple(sorted(selected.items()))
        elif request.key.estimator_id == "lipid_order":
            # The tail mapping: each species' per-molecule carbon-site names with their molecule counts.
            eligible = _surface_population(table, receipt.selections[0].atom_indices, ("molecular_type",))
        elif request.key.estimator_id in {"sasa", "sasa_burial"}:
            eligible = _surface_population(table, receipt.selections[0].atom_indices, request.grouping)
        return cls(request.key, table.topology_id, table.grouping_id, receipt.fingerprint,
                   table.bonded_population_bound, request.grouping,
                   census(markers) if table.bonded_population_bound else (), eligible)


# Estimators whose evidence counts bound one-per-lipid markers, and those whose
# first selection is the comparable anchor subset of those markers.
def _membrane():
    from .measurements import family_estimators
    return frozenset(family_estimators("membrane"))


_MEMBRANE_POPULATIONS = _membrane()
_ANCHORED_POPULATIONS = _MEMBRANE_POPULATIONS - {"lipid_order"}
_MEMBRANE_GEOMETRY = _MEMBRANE_POPULATIONS - {"area_per_lipid"}


def _profile_binding(cls, request, table, receipt, census):
    """Attest selected populations without making solvent counts a system-wide identity."""
    from collections import Counter
    from math import isfinite
    import numpy as np

    atoms = receipt.selections[0].atom_indices
    radial = request.key.estimator_id == "rdf"
    molecular = "molecular_type" in request.grouping
    partners = receipt.selections[1].atom_indices if radial else ()
    budget = json.loads(dict(request.resources)["budget_bytes"])
    species_bytes = sum(256 + 8 * len(name) for name in table.absent_species) if molecular else 0
    marker_bytes = (224 + 2 * table.molecule_type.dtype.itemsize) * len(table.anchor_indices)
    need = 4096 + species_bytes + marker_bytes + (64 if radial else 96) * (len(atoms) + len(partners))
    if need > budget * 3 // 4:
        raise ValueError(f"{request.key.run_id}: distribution binding exceeds construction budget. "
                         "Raise budget_bytes or narrow the selections")
    populations, counts = (), ()
    if radial:
        counts = (len(atoms), len(partners), len(np.intersect1d(atoms, partners, assume_unique=True)))
        if counts[0] * counts[1] > 2 ** 53:
            raise ValueError("RDF pair population exceeds the exact retained integer range. Narrow the selections")
    else:
        mass = dict(request.criterion_values)["weighting"] == '"mass"'
        if molecular and (not len(table.anchor_indices)
                          or np.setdiff1d(atoms, table.anchor_indices, assume_unique=True).size):
            raise ValueError("Molecular density requires selected sites to be bound one-per-lipid markers")
        sizes = Counter({name: 0 for name in table.absent_species}) if molecular else Counter({"population": 0})
        weights = Counter()
        for index in atoms:
            species = str(table.molecule_type[index]) if molecular else "population"
            sizes[species] += 1
            if mass:
                weight = float(table.atom_mass[index])
                if not isfinite(weight) or weight <= 0:
                    raise ValueError("Mass density requires positive finite topology masses for every selected site")
                weights[species] += weight
        populations = tuple((name, n, float(weights[name])) for name, n in sorted(sizes.items()))
    return cls(request.key, table.topology_id, table.grouping_id, receipt.fingerprint,
               table.bonded_population_bound, request.grouping,
               census(table.anchor_indices) if table.bonded_population_bound else (),
               profile_population=populations, radial_population=counts)


def _check_membrane_binding_budget(request, table, selected):
    """Charge the new binding census and tail-mapping scratch before building them."""
    species_width = table.molecule_type.dtype.itemsize
    marker_bytes = (64 + 2 * species_width) * len(table.anchor_indices)
    if request.key.estimator_id == "lipid_order":
        selected_bytes = (288 + 2 * species_width + 4 * table.atom_name.dtype.itemsize) * len(selected)
        absent_bytes = sum(256 + 4 * len(name) for name in table.absent_species)
    else:
        selected_bytes = 40 * len(selected)
        absent_bytes = 0
    budget = json.loads(dict(request.resources)["budget_bytes"])
    needed = 2048 + marker_bytes + selected_bytes + absent_bytes
    if needed > budget * 3 // 4:
        raise ValueError(f"{request.key.estimator_id}/{request.key.run_id}: membrane binding construction needs "
                         f"{needed} bytes; three quarters of budget_bytes ({budget}) is available. "
                         "Raise budget_bytes or narrow the selection")


def _surface_population(table, target, grouping):
    """Topology-independent target chemistry of each surface group and its eligible count.

    A residue entry is ``chain:RESNAME:resid=atom,...`` (its canonical
    residue key) with its target atom count; a bonded lipid entry is ``species=atom,...`` with the number
    of target molecules carrying that per-molecule atom set. Declared absent
    species have an empty atom set and zero molecules.
    """
    import numpy as np

    lipid = tuple(grouping) == ("molecular_type",)
    owners = (table.molecule_id if lipid else table.residue_index)[target]
    entries = {}
    for owner in np.unique(owners):
        atoms = target[owners == owner]
        names = ",".join(sorted(map(str, table.atom_name[atoms])))
        first = atoms[0]
        name = f"{(table.molecule_type if lipid else table.residue_key)[first]}={names}"
        entries[name] = entries.get(name, 0) + (1 if lipid else len(atoms))
    if lipid:
        entries.update((f"{species}=", 0) for species in table.absent_species)
    return tuple(sorted(entries.items()))


@dataclass(frozen=True, eq=False)
class FrameGrid:
    """Ordered source ordinals and physical times for one replica and phase."""

    replica: ReplicaKey
    ordinals: NDArray
    source_indices: NDArray
    time_ps: NDArray
    valid: NDArray
    source_id: str
    coordinate_role: str
    box_provenance: str
    fit_reference_id: str | None = None


@dataclass(frozen=True, eq=False)
class FrameContribution:
    """Transient role payload for a single sample on its owning frame grid."""

    binding: EvidenceBinding
    ordinal: int
    role: EvidenceRole
    groups: tuple[GroupKey, ...]
    values: NDArray
    state: NDArray
    eligible: NDArray


@dataclass(frozen=True, eq=False)
class EvidenceBatch:
    """Time-first typed role data with explicit support for every cell.

    Sparse rows address local coordinates. Omission means zero only with
    producer attestation and an observed, eligible cell on a valid frame.
    """

    binding: EvidenceBinding
    grid: FrameGrid
    role: EvidenceRole
    unit: str
    groups: tuple[GroupKey, ...]
    values: NDArray
    state: NDArray
    eligible: NDArray
    sparse_indices: NDArray | None = None
    omitted_zero: bool = False
    intrinsic_axes: tuple[tuple[float | str, ...], ...] = ()


@dataclass(frozen=True)
class EvidencePart:
    """Physical and logical receipts for one bounded grid or role stripe."""

    path: str
    encoding: str
    frames: FrameRange
    window: PhysicalWindow
    nbytes: int
    sha256: str
    logical_sha256: str
    decoded_bytes: int
    role: EvidenceRole | None = None
    group: GroupKey | None = None


@dataclass(frozen=True)
class EvidenceStream:
    """Exact role/group schema and layout-independent data digest."""

    role: EvidenceRole
    group: GroupKey
    unit: str
    dtype: str
    intrinsic_axes: tuple[tuple[float | str, ...], ...]
    sha256: str


@dataclass(frozen=True)
class EvidenceManifest:
    """Complete immutable generation; staging and checkpoints remain separate."""

    version: int
    complete: bool
    binding: EvidenceBinding
    replica: ReplicaKey
    frames: FrameRange
    window: PhysicalWindow
    source_id: str
    coordinate_role: str
    box_provenance: str
    fit_reference_id: str | None
    dependencies: tuple[tuple[MeasurementKey, str], ...]
    grid_sha256: str
    streams: tuple[EvidenceStream, ...]
    parts: tuple[EvidencePart, ...]
    scientific_id: str
    physical_id: str


DISPLACEMENT_COMPONENTS = ("lateral_first", "lateral_second", "period_first", "period_second")


def displacement_axes(atoms):
    return (tuple(map(str, atoms)) or ("absent",), DISPLACEMENT_COMPONENTS)


def displacement_groups(binding):
    """Validate the immutable atom identities and complete two-leaflet inventory."""
    cohorts = binding.displacement_cohorts
    groups = dict(cohorts)
    axes = binding.grouping_axes
    if (not groups or len(groups) != len(cohorts) or not isinstance(binding.displacement_source_id, str)
            or not binding.displacement_source_id.strip()
            or axes not in (("leaflet",), ("molecular_type", "leaflet"))):
        raise ValueError("Invalid fixed displacement cohort inventory")
    used = set()
    composition = dict(binding.marker_population)
    populations = {}
    for group, atoms in cohorts:
        if (len(group) != len(axes) or group[-1] not in ("lower", "upper")
                or any(type(label) is not str or not label for label in group)
                or any(type(atom) is not int or atom < 0 for atom in atoms)
                or any(a >= b for a, b in zip(atoms, atoms[1:])) or not used.isdisjoint(atoms)):
            raise ValueError("Invalid or repeated fixed displacement cohort members")
        used.update(atoms)
        populations[group[:-1]] = populations.get(group[:-1], 0) + len(atoms)
    selected = dict(binding.eligible_population)
    if (len(selected) != len(binding.eligible_population)
            or any(type(n) is not int or not 0 <= n <= composition.get(name, 0) for name, n in selected.items())):
        raise ValueError("Invalid bound displacement population")
    expected = {(name,): count for name, count in selected.items()} if len(axes) == 2 else {(): sum(selected.values())}
    if populations != expected:
        raise ValueError("Fixed displacement cohorts disagree with their bound population")
    for prefix in populations:
        if any((*prefix, side) not in groups for side in ("lower", "upper")):
            raise ValueError("Incomplete or oversized fixed displacement cohort")
    return groups


def validate_profile_streams(request, streams, *, budget_bytes=None):
    """Refuse a saved or staged profile with incompatible bins, units or identity."""
    from .measurements import estimator_definition, profile_axes, profile_criteria_bytes

    if estimator_definition(request.key.estimator_id).family != "distributions":
        return
    if budget_bytes is not None and profile_criteria_bytes(request.criterion_values) >= budget_bytes:
        raise ValueError("Distribution criterion metadata exceeds byte budget. Raise the budget or use fewer bins")
    options = {key: json.loads(value) for key, value in request.criterion_values}
    axes = profile_axes(options["edges_A"])
    if any(stream.intrinsic_axes != axes for stream in streams):
        raise ValueError("Evidence grid differs from the configured physical bin edges")
    if request.key.estimator_id == "rdf":
        if any(stream.group != (options["reference"], options["partner_name"]) for stream in streams):
            raise ValueError("RDF evidence reference or partner differs from the configured identity")
    else:
        area = len(axes) == 2
        units = {"bin_weight": "Da" if options["weighting"] == "mass" else "sites",
                 "bin_measure": "nm²" if area else "nm³", "bin_cross_section": "nm²"}
        if any(stream.unit != units[stream.role] for stream in streams):
            raise ValueError("Density evidence units differ from the configured weighting or dimension")
        if request.grouping == ("selection",) and any(stream.group != ("population",) for stream in streams):
            raise ValueError("Density evidence population differs from the configured selection")
        if "leaflet" in request.grouping and any(stream.group[-1] not in {"lower", "upper"} for stream in streams):
            raise ValueError("Density evidence has an unknown leaflet identity")


def density_profile_groups(binding):
    """The required Cartesian groups, including explicitly absent species."""
    if binding.grouping_axes == ("selection",):
        return {("population",)}
    suffixes = (("lower",), ("upper",)) if "leaflet" in binding.grouping_axes else ((),)
    return {(name, *suffix) for name, _, _ in binding.profile_population for suffix in suffixes}


def validate_profile_group(binding, group):
    """Resolve a known distribution group and its replica-local bound population."""
    from math import isfinite

    if binding.key.estimator_id == "rdf":
        counts = binding.radial_population
        if (len(counts) != 3 or any(type(n) is not int or n < 0 for n in counts)
                or not counts[0] or counts[2] > min(counts[:2]) or counts[0] * counts[1] > 2 ** 53
                or binding.profile_population or binding.grouping_axes != ("reference", "partner")
                or group[0] not in {"bulk", "aqueous"} or group[0] == "aqueous" and counts[2]):
            raise ValueError("Invalid bound RDF population or reference")
        return counts
    axes = binding.grouping_axes
    if (axes not in (("selection",), ("molecular_type",), ("molecular_type", "leaflet"))
            or axes == ("selection",) and group != ("population",)
            or "leaflet" in axes and (group[1] not in {"lower", "upper"}
                                     or binding.key.estimator_id == "density_3d")):
        raise ValueError("Invalid bound density grouping or leaflet identity")
    populations = binding.profile_population
    if (not populations or binding.radial_population
            or len({name for name, _, _ in populations}) != len(populations)
            or any(not isinstance(name, str) or not name or type(count) is not int or count < 0
                   or type(mass) is not float or not isfinite(mass) or mass < 0
                   or count == 0 and mass != 0 for name, count, mass in populations)):
        raise ValueError("Invalid bound density population")
    for name, count, mass in populations:
        if name == group[0]:
            return count, mass
    raise ValueError(f"Unknown density population {group[0]!r}")


def _validate_bin_axis(labels, *, radial):
    """Check the physical geometry metadata even when every bin is unavailable."""
    from math import isfinite

    previous = None
    for label in labels:
        try:
            first, last = map(float.fromhex, label.split(":"))
        except (ValueError, AttributeError, OverflowError) as exc:
            raise ValueError("Invalid physical bin edge metadata") from exc
        if (not isfinite(first) or not isfinite(last) or first >= last
                or radial and first < 0 or previous is not None and first != previous):
            raise ValueError("Physical evidence bins must have contiguous increasing finite edges")
        previous = last


def validate_evidence_batch(batch: EvidenceBatch, definition: EstimatorDefinition) -> None:
    """Reject inconsistent identity, time, shapes, masks or scientific payload.

    Role units, value types and domains come from the estimator's declared
    frame contract (``EstimatorDefinition.evidence_role``), never from the
    estimate's published units. Undeclared roles are rejected as unsupported.
    """
    import numpy as np

    grid = batch.grid
    if batch.binding.key.estimator_id != definition.id or grid.coordinate_role != definition.coordinate_role:
        raise ValueError("Incompatible evidence definition or coordinate role")
    if batch.binding.requires_bonded_population and not batch.binding.bonded_population_bound:
        raise ValueError("Evidence requires a bound bonded population")
    contract = definition.evidence_role(batch.role)
    if (not batch.groups or len(set(batch.groups)) != len(batch.groups)
            or any(len(group) != len(batch.binding.grouping_axes)
                   or any(not isinstance(x, str) or not x for x in group) for group in batch.groups)
            or any(axis not in definition.group_axes for axis in batch.binding.grouping_axes)):
        raise ValueError("Invalid evidence scientific grouping")
    if definition.id in _MEMBRANE_GEOMETRY:
        _validate_membrane_groups(batch, definition)
        if batch.sparse_indices is not None:
            raise ValueError("Membrane geometry and order require dense evidence stripes")
    if not valid_replica(grid.replica):
        raise ValueError("Invalid replica identity")
    n = grid.ordinals.size
    for array, dtype in ((grid.ordinals, "int64"), (grid.source_indices, "int64"),
                         (grid.time_ps, "float64"), (grid.valid, "bool")):
        if array.dtype != dtype or array.shape != (n,) or not n:
            raise ValueError("Invalid frame grid shape or dtype")
    if (grid.ordinals[0] < 0 or np.any(np.diff(grid.ordinals) != 1)
            or grid.source_indices[0] < 0 or np.any(grid.source_indices[1:] <= grid.source_indices[:-1])
            or not np.isfinite(grid.time_ps).all() or np.any(grid.time_ps[1:] <= grid.time_ps[:-1])):
        raise ValueError("Invalid ordinal, source index or time order")
    if not grid.source_id or not grid.box_provenance or (grid.coordinate_role == "fitted" and not grid.fit_reference_id):
        raise ValueError("Missing frame source, fit or box provenance")
    shape = (n, len(batch.groups), *(len(axis) for axis in batch.intrinsic_axes))
    if (batch.state.dtype != "uint8" or batch.eligible.dtype != "bool"
            or batch.state.shape != shape or batch.eligible.shape != shape
            or (len(batch.intrinsic_axes) > len(definition.intrinsic_axes) if contract.intrinsic_rank is None
                else len(batch.intrinsic_axes) != contract.intrinsic_rank)
            or any(not axis or len(set(axis)) != len(axis) for axis in batch.intrinsic_axes)):
        raise ValueError("Invalid evidence axis or mask shape")
    if definition.family == "distributions" and (
        len(batch.intrinsic_axes) != len(definition.intrinsic_axes) or batch.sparse_indices is not None
    ):
        raise ValueError("Distribution evidence requires dense ordered physical bin axes")
    if definition.family == "distributions":
        for axis in batch.intrinsic_axes:
            _validate_bin_axis(axis, radial=definition.id == "rdf")
    if batch.role == "aligned_positional_evidence" and batch.intrinsic_axes[1] != ("x", "y", "z"):
        raise ValueError("Aligned coordinates require ordered x, y, z axes")
    observed = batch.state == ObservationState.OBSERVED
    valid = grid.valid.reshape((n,) + (1,) * (len(shape) - 1))
    if (np.any(batch.state > max(ObservationState))
            or np.any(observed & (~batch.eligible | ~valid))
            or np.any(~valid & (batch.state != ObservationState.MISSING_OBSERVATION))
            or np.any((batch.state == ObservationState.ABSENT_POPULATION) & batch.eligible)):
        raise ValueError("Invalid validity, eligibility or observation state")
    if definition.family == "distributions":
        for column, group in enumerate(batch.groups):
            population = validate_profile_group(batch.binding, group)
            size = population[1] if definition.id == "rdf" else population[0]
            if size and np.any(batch.state[:, column] == ObservationState.ABSENT_POPULATION):
                raise ValueError(f"Nonempty distribution population {group!r} cannot be absent")
            if not size and np.any(observed[:, column]):
                raise ValueError(f"Observed bins for an absent distribution population {group!r}")
    if definition.family == "displacement":
        _validate_displacement_batch(batch, valid)
    kind = batch.values.dtype.kind
    units = (contract.unit,) if isinstance(contract.unit, str) else contract.unit
    if (batch.unit not in units or kind not in contract.kinds or batch.values.dtype.itemsize > 8
            or (kind == "f" and batch.values.dtype.itemsize < 4)):
        raise ValueError(f"Evidence role {batch.role!r} requires {contract.kinds!r} values "
                         f"in {contract.unit!r} units")
    if batch.sparse_indices is None:
        if batch.omitted_zero or batch.values.shape != shape:
            raise ValueError("Invalid dense evidence shape or zero attestation")
        values = batch.values[observed]
    else:
        index = batch.sparse_indices
        if (index.dtype != "int64" or index.shape != (batch.values.size, len(shape))
                or batch.values.ndim != 1 or np.any(index < 0) or np.any(index >= shape)):
            raise ValueError("Invalid sparse coordinate shape or bounds")
        coords = tuple(index.T)
        if len(np.unique(np.ravel_multi_index(coords, shape))) != len(index):
            raise ValueError("Duplicate sparse coordinates")
        if not observed[coords].all() or (not batch.omitted_zero and observed.sum() != len(index)):
            raise ValueError("Sparse rows require observed eligibility and attested omitted zeros")
        if batch.omitted_zero and not contract.omitted_zero:
            raise ValueError("Omitted zero is unsupported for this evidence role")
        values = batch.values
    if not values.size:
        return
    if np.ma.is_masked(values) or not np.isfinite(values).all():
        raise ValueError("Nonfinite observed evidence")
    domain = contract.domain
    if ((domain == "nonnegative" and np.any(values < 0)) or (domain == "positive" and np.any(values <= 0))
            or (domain == "binary" and np.any((values != 0) & (values != 1)))
            or (domain == "true" and not np.all(values))
            or (domain == "code" and np.any((values < 0) | (values >= len(contract.codes))))):
        raise ValueError(f"Evidence role {batch.role!r} requires {contract.domain} observed values")
    if contract.maximum is not None and np.any(
            values > contract.maximum * (1 + 1024 * np.finfo(np.float64).eps)):
        raise ValueError(f"Evidence role {batch.role!r} requires observed values at most {contract.maximum}")
    if batch.role == "bin_weight" and batch.unit == "sites" and np.any(values != np.floor(values)):
        raise ValueError("Number-density bin weights must count whole selected sites")
    if contract.population:
        _require_population(batch, contract.population, observed)


def _validate_displacement_batch(batch, valid):
    import numpy as np

    if len(batch.groups) != 1 or batch.sparse_indices is not None or batch.grid.box_provenance != "trajectory":
        raise ValueError("Displacement requires one dense source cohort with periodic provenance")
    group, = batch.groups
    atoms = dict(batch.binding.displacement_cohorts).get(group)
    if atoms is None or batch.intrinsic_axes != displacement_axes(atoms):
        raise ValueError("Displacement axes differ from the fixed cohort identities")
    if batch.values.shape != batch.state.shape:
        raise ValueError("Invalid displacement evidence shape")
    state = batch.state
    if np.any(state != state[:, :, :1, :1]):
        raise ValueError("Displacement requires uniform fixed-cohort support in each frame")
    supported = state[:, 0, 0, 0]
    if not atoms:
        if np.any(valid[:, 0, 0, 0] & (supported != ObservationState.ABSENT_POPULATION)):
            raise ValueError("Empty displacement cohorts must be absent on valid source frames")
        return
    if np.any(supported == ObservationState.ABSENT_POPULATION):
        raise ValueError("Nonempty displacement cohort cannot be absent")
    if np.any(supported == ObservationState.INVALID_DENOMINATOR):
        raise ValueError("Source positions have no denominator state")
    rows = batch.values[supported == ObservationState.OBSERVED, 0]
    periods = rows[..., 2:]
    if np.any(periods <= 0) or np.any(periods != periods[:, :1]) or np.any(rows[..., :2] >= periods):
        raise ValueError("Displacement positions and lateral periods disagree")


# Group labels of scientific axes with a closed vocabulary.
_AXIS_LABELS = {"leaflet": {"lower", "upper"}, "surface": {"lower", "upper", "midplane"}, "bilayer": {"bilayer"}}


def _validate_membrane_groups(batch, definition):
    """Membrane group identities apply to every stripe, regardless of its observation states."""
    axes = batch.binding.grouping_axes
    if axes != definition.group_axes and not (
        definition.id == "signed_surface_distance" and axes == ("surface",)
    ):
        raise ValueError("Invalid membrane evidence grouping axes")
    for group in batch.groups:
        for axis, label in zip(axes, group):
            if axis in _AXIS_LABELS and label not in _AXIS_LABELS[axis]:
                raise ValueError(f"Evidence group {group!r} has no {axis} {label!r}")
    if "molecular_type" in axes:
        column = axes.index("molecular_type")
        missing = sorted({group[column] for group in batch.groups} - _tail_population(batch.binding).keys())
        if missing:
            raise ValueError(f"Evidence groups of {missing} are not in the bound population")


def _tail_population(binding):
    """Count eligible molecules and carbon sites per species from the bound tail mapping."""
    species = {}
    for entry, count in binding.eligible_population:
        name, _, sites = entry.partition("=")
        molecules, total = species.get(name, (0, 0))
        species[name] = molecules + count, total + count * (len(sites.split(",")) if sites else 0)
    return species


def population_limits(binding, population, groups):
    """Per-group upper bounds for canonical membrane population roles."""
    if population == "anchors":
        return [sum(count for _, count in binding.eligible_population)] * len(groups)
    species = _tail_population(binding)
    column = binding.grouping_axes.index("molecular_type")
    chosen = int(population == "type_sites")
    return [species[group[column]][chosen] for group in groups]


def _require_population(batch, population, observed):
    """Bound each group's observed values by its eligible population in the binding."""
    import numpy as np

    bounds = population_limits(batch.binding, population, batch.groups)
    exceeds = sum(np.count_nonzero(batch.values[observed[:, i], i] > limit)
                  for i, limit in enumerate(bounds))
    if exceeds:
        raise ValueError(f"Contradictory evidence: {batch.role} exceeds its bound eligible population "
                         f"in {exceeds} observed cells")
