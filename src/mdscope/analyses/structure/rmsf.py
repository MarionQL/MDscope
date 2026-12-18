"""Aligned positional evidence and weighted site-first residue RMSF."""

import json

import numpy as np

from ...contracts.outputs import EvidenceBatch, ObservationState
from ...core.alignment import has_fit_rank
from ...core.molecules import residue_keys


def residue_rmsf(coords, residue_index, *, weights=None):
    """Average site RMS fluctuation within each residue, in Å.

    Repeated draws can be represented by integer frame multiplicities. Each
    site's moments use only that site's finite rows; every site stays in its
    residue's average, so a residue with a site lacking any finite row has
    no estimate. ``infer_rmsf`` passes only frames in which every required
    site is observed, so all sites of a residue share one frame support.
    """
    coords = np.asarray(coords, dtype=float)
    residue_index = np.asarray(residue_index)
    if coords.ndim != 3 or coords.shape[2] != 3 or residue_index.shape != (coords.shape[1],):
        raise ValueError("RMSF requires frame × site × xyz coordinates and one residue per site")
    weights = np.ones(len(coords), dtype=np.int64) if weights is None else np.asarray(weights)
    if weights.shape != (len(coords),) or weights.dtype.kind not in "iu" or np.any(weights < 0):
        raise ValueError("RMSF frame multiplicities must be nonnegative integers")
    valid = np.isfinite(coords).all(axis=2)
    weight = weights[:, None] * valid
    counts = weight.sum(axis=0)
    filled = np.where(valid[..., None], coords, 0.)
    mean = np.divide(np.sum(filled * weight[..., None], axis=0), counts[:, None],
                     where=counts[:, None] > 0, out=np.zeros((coords.shape[1], 3)))
    centered = np.where(valid[..., None], coords - mean, 0.)
    variance = np.divide(np.sum(np.sum(centered ** 2, axis=2) * weight, axis=0), counts,
                         where=counts > 0, out=np.full(coords.shape[1], np.nan))
    sites = np.sqrt(variance)
    return np.array([sites[residue_index == i].mean() for i in np.unique(residue_index)])


class AlignedRMSF:
    """Save exact topology-local site coordinates after the shared fit."""

    coordinate_role = "fitted"

    def __init__(self, request, binding, bound, table, fit):
        self.keys = (request.key,)
        self.binding = binding
        self.fit_atoms = fit.atom_indices
        if not has_fit_rank(fit.positions):
            raise ValueError("RMSF requires a non-collinear fit reference")
        mode = json.loads(dict(request.criterion_values)["sites"])
        selection = bound.selections[0].atom_indices
        residues = table.residue_index[selection]
        keys = residue_keys(table, residues)
        self.groups = {}
        for residue in np.unique(residues):
            atoms = selection[residues == residue]
            label = (str(table.chain_id[atoms[0]]), keys[int(residue)])
            if mode == "ca":
                atoms = atoms[table.atom_name[atoms] == "CA"]
                if len(atoms) != 1:
                    raise ValueError(f"RMSF Cα mode requires one selected Cα per residue: {label}")
            atoms = atoms[np.argsort(table.atom_name[atoms])]
            names = tuple(str(table.atom_name[atom]) for atom in atoms)
            if any(not name for name in names) or len(set(names)) != len(names):
                raise ValueError(f"RMSF requires distinct named sites within residue {label}")
            chemistry = str(table.residue_name[atoms[0]])
            self.groups[label] = (atoms, tuple(f"{chemistry}:{name}" for name in names))
        self.rows = {label: [] for label in self.groups}
        # Each frame's fitted site coordinates per residue, retained and copied once at flush (#411).
        self.frame_bytes = sum(128 + 48 * len(atoms) for atoms, _ in self.groups.values())

    def update(self, frame):
        """Copy fitted frame positions before the shared reader advances."""
        valid = frame.valid and has_fit_rank(frame.positions[self.fit_atoms])
        for label, (atoms, _) in self.groups.items():
            self.rows[label].append(frame.positions[atoms].astype(float) if valid
                                    else np.full((len(atoms), 3), np.nan))

    def flush(self, grid):
        batches = []
        for label, (_, names) in self.groups.items():
            values = np.asarray(self.rows[label])[:, None, :, :]
            self.rows[label].clear()
            observed = np.isfinite(values)
            state = np.where(observed, ObservationState.OBSERVED, ObservationState.MISSING_OBSERVATION)
            batches.append(EvidenceBatch(self.binding, grid, "aligned_positional_evidence", "Å", (label,),
                                         values, state.astype(np.uint8), observed,
                                         intrinsic_axes=(names, ("x", "y", "z"))))
        return tuple(batches)
