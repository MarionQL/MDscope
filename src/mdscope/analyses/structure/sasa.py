"""Residue and bonded-lipid accessibility on the canonical source stream."""

import json

import numpy as np

from ...contracts.outputs import EvidenceBatch, ObservationState
from ...core.molecules import residue_keys
from ...core.periodic import PeriodicCell
from ..contacts.pairs import CANDIDATE_BYTES, _guard, contact_pairs

# Validated van der Waals radii from the historical surface model, in Å.
ELEMENT_RADII_A = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "P": 1.80,
                   "S": 1.80, "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98}
# One frame's search, per target and occluder site: the gathered coordinates, the contact search's
# per-site census and grid, and, without a periodic search, one target's displacements over every
# occluder with their minimum-image temporaries and masks (about 150 B measured, triclinic).
OCCLUDER_BYTES = 384


def _neighborhoods(positions, targets, cell, reach, scratch_bytes, limit_bytes):
    """Yield ``(row, candidates)`` for every target row in order: other sites that may lie within ``reach`` Å.

    Candidates come from the exact periodic contact search, in increasing
    site order. Without a cell, or with ``reach`` (plus the search's guard)
    at half the narrowest cell width, every other site is a candidate.
    """
    everyone = np.arange(len(positions))
    if cell is None or reach + _guard(cell, reach) >= cell.width / 2:
        for row, target in enumerate(targets):
            yield row, everyone[everyone != target]
        return
    row = 0
    for li, ri, _ in contact_pairs(cell, positions, targets, everyone, cutoff=reach, scratch_bytes=scratch_bytes,
                                   limit_bytes=limit_bytes, remedy="Run with more memory or narrow the occluders"):
        if not len(li):
            continue
        order = np.lexsort((ri, li))
        li, ri = li[order], ri[order]
        stop = int(li[-1]) + 1
        bounds = np.searchsorted(li, np.arange(row, stop + 1))
        for offset, current in enumerate(range(row, stop)):
            yield current, ri[bounds[offset]:bounds[offset + 1]]
        row = stop
    for current in range(row, len(targets)):
        yield current, everyone[:0]


def surface_areas(positions, radii, targets, parameters, cell=None, *, scratch_bytes=1 << 24, limit_bytes=None):
    """FreeSASA target areas in Å² with a complete overlap neighborhood.

    A target's neighborhood is every other site whose probe-inflated sphere
    overlaps its own, at its minimum image in a periodic ``cell``. Periodic
    cells must have sufficient height to admit at most one contributing
    image of each occluder. Disjoint inflated spheres are evaluated exactly.

    Scaling: candidates are found once per frame by the periodic contact
    search (``contacts.pairs.contact_pairs``, in chunks within
    ``scratch_bytes``; ``limit_bytes`` bounds one oversized target), so the
    distance work grows with the overlapping pairs, not targets × occluders.
    Each target then makes one FreeSASA call over its overlap neighborhood,
    centred on the target, exactly as a scan of every occluder would.
    """
    import freesasa

    if not len(targets):
        return np.empty(0)
    probe = parameters.probeRadius()
    inflated = radii + probe
    reach = inflated[targets].max() + inflated.max()
    if cell is not None:
        height = 1 / np.linalg.norm(cell.inverse, axis=0)
        if reach >= .5 * min(height):
            return None
    out = np.empty(len(targets))
    for row, candidates in _neighborhoods(positions, targets, cell, reach, scratch_bytes, limit_bytes):
        target = targets[row]
        local = positions[candidates] - positions[target]
        if cell is not None:
            local = cell.minimum_image(local)
        distances = np.linalg.norm(local, axis=1)
        overlap = distances < inflated[candidates] + inflated[target]
        if not overlap.any():
            out[row] = 4 * np.pi * inflated[target] ** 2
        elif np.any(distances[overlap] == 0):
            return None
        else:
            # The target at the origin, then its overlapping sites in increasing order.
            coordinates = np.vstack([np.zeros(3), local[overlap]])
            result = freesasa.calcCoord(coordinates.ravel().tolist(),
                                        np.r_[radii[target], radii[candidates[overlap]]].tolist(), parameters)
            out[row] = result.atomArea(0)
    return out


class SASA:
    """Accumulate per-residue sums or equal-molecule lipid-type areas."""

    coordinate_role = "source"

    def __init__(self, request, binding, bound, table, allowance):
        try:
            import freesasa
        except ImportError as exc:
            raise ValueError("SASA requires the FreeSASA backend. Install mdscope[sasa].") from exc
        self.keys = (request.key,)
        self.binding = binding
        self.target, self.occluders = (selection.atom_indices for selection in bound.selections)
        self.target_local = np.searchsorted(self.occluders, self.target)
        if np.setdiff1d(self.target, self.occluders).size:
            raise ValueError("Every SASA target atom must also be an occluder site")
        # The occluder radii are kept for the stream; one frame's scan is one indivisible batch.
        label = f"{request.key.run_id}: SASA"
        remedy = "Run with more memory or narrow the occluder selection."
        allowance.reserve(f"{label} radii of {len(self.occluders)} occluders",
                          8 * len(self.occluders) + 8 * len(self.target), remedy)
        self.site_bytes = OCCLUDER_BYTES * (len(self.occluders) + len(self.target))
        allowance.require_batch(f"{label} scan of one frame over {len(self.occluders)} occluders",
                                self.site_bytes + CANDIDATE_BYTES, remedy)
        self.allowance = allowance
        options = {key: json.loads(value) for key, value in request.criterion_values}
        model = {**ELEMENT_RADII_A, **options.get("element_radii_A", {})}
        self.radii = np.array([model.get(_element(table.atom_element[i], table.atom_name[i]), np.nan)
                               for i in self.occluders])
        if not np.isfinite(self.radii).all() or np.any(self.radii <= 0):
            raise ValueError("SASA needs known positive radii for every occluder element")
        probe = options["probe_radius_A"]
        if not np.isfinite(probe) or probe < 0:
            raise ValueError("SASA requires a finite nonnegative probe radius")
        self.parameters = freesasa.Parameters()
        self.parameters.setAlgorithm(freesasa.ShrakeRupley if options["algorithm"] == "shrake_rupley"
                                     else freesasa.LeeRichards)
        self.parameters.setNThreads(1)
        self.parameters.setProbeRadius(probe)
        if "n_points" in options:
            self.parameters.setNPoints(options["n_points"])
        if "n_slices" in options:
            self.parameters.setNSlices(options["n_slices"])
        self.groups, self.members = _surface_groups(table, self.target, request.grouping, options["eligible_atoms"])
        # Declared lipid types without an eligible target molecule are absent populations.
        self.absent = np.array([not molecules for molecules in self.members], dtype=bool)
        self.rows = []
        # One retained float per group per frame and its flushed copy (#411).
        self.frame_bytes = 64 + 40 * len(self.groups)

    def update(self, frame):
        """Reduce supported surface areas for each exact biological group."""
        row = [None] * len(self.groups)
        if frame.valid:
            # Every neighborhood is the minimum image around its target atom in the recorded cell: molecules
            # need no reconstruction, and occluders across a periodic face occlude. Without a cell the frame
            # is an isolated, nonperiodic configuration.
            try:
                cell = PeriodicCell(frame.box) if frame.box is not None else None
            except (ValueError, np.linalg.LinAlgError):
                self.rows.append(row)
                return
            areas = surface_areas(frame.positions[self.occluders], self.radii, self.target_local, self.parameters,
                                  cell, scratch_bytes=max(CANDIDATE_BYTES, self.allowance.scratch(self.site_bytes)),
                                  limit_bytes=lambda: self.allowance.batch - self.site_bytes)
            if areas is not None:
                for index, molecules in enumerate(self.members):
                    if molecules and all(sites is not None for sites in molecules):
                        row[index] = np.mean([areas[sites].sum() for sites in molecules]) / 100.
        self.rows.append(row)

    def flush(self, grid):
        values = np.asarray(self.rows, dtype=float)
        self.rows.clear()
        observed = np.isfinite(values)
        absent = self.absent & grid.valid[:, None]
        state = np.where(observed, ObservationState.OBSERVED,
                         np.where(absent, ObservationState.ABSENT_POPULATION, ObservationState.MISSING_OBSERVATION))
        return (EvidenceBatch(self.binding, grid, "residue_or_lipid_area", "nm²",
                              self.groups, values, state.astype(np.uint8), observed),)


def _element(element, name):
    if element:
        return element.upper()
    name = name.lstrip("0123456789").upper()
    return name[:2] if name.startswith(("CL", "BR")) else name[:1]


def _surface_groups(table, target, grouping, eligible_atoms):
    """Define required membership from topology under the eligible-atom policy.

    Each residue or bonded lipid requires all its eligible topology atoms;
    a target missing one is incomplete and stays unavailable. Atoms the
    policy excludes are not required and may not be targets.
    """
    lipid = grouping == ("molecular_type",)
    identities = table.molecule_id if lipid else table.residue_index
    eligible = np.ones(len(identities), dtype=bool)
    if eligible_atoms == "heavy":
        eligible = np.array([_element(e, n) != "H" for e, n in zip(table.atom_element, table.atom_name)])
    if not eligible[target].all():
        raise ValueError(f"SASA target atoms must satisfy the {eligible_atoms!r} eligible-atom policy")
    if lipid and np.any(identities[target] < 0):
        raise ValueError("Lipid-type SASA target atoms need bonded molecular ownership")
    by_group = {}
    # Residues publish their canonical cross-replica identity, never a topology index.
    residues = {} if lipid else residue_keys(table, identities[target])
    for identity in np.unique(identities[target]):
        local = np.flatnonzero(identities[target] == identity)
        atom = target[local[0]]
        key = ((str(table.molecule_type[atom]),) if lipid
               else (str(table.chain_id[atom]), residues[int(identity)]))
        required = np.count_nonzero((identities == identity) & eligible)
        by_group.setdefault(key, []).append(local if required == len(local) else None)
    if lipid:
        for species in table.absent_species:
            by_group.setdefault((species,), [])
    if not by_group:
        raise ValueError("SASA target binds no eligible population and no declared absent lipid type")
    keys = sorted(by_group) if lipid else tuple(by_group)
    return tuple(keys), tuple(by_group[key] for key in keys)
