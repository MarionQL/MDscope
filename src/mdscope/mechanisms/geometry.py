"""General periodic geometry and saved-SASA reductions for selected molecular domains."""
from __future__ import annotations

import re

import numpy as np
import pandas as pd
from MDAnalysis.lib.distances import (
    capped_distance,
    minimize_vectors,
)

from ..config import DEFAULTS
from ..core.lipid_geometry import (
    periodic_center,
)
from ..core.sequence import AA3, sequence_matches
from .mechanistic_common import heavy, unit
from ..observables.membrane_order import _order_sites


def _leaflet_plane_height(position, anchors, box, side, radius, minimum):
    """Signed vertical distance to the local plane at the query's xy position."""
    offsets = minimize_vectors(np.asarray(anchors) - position, box)
    offsets = offsets[np.linalg.norm(offsets[:, :2], axis=1) <= radius]
    if len(offsets) < minimum:
        return np.nan
    # Coordinates are relative to the query, so the intercept is the
    # surface height at its xy position. Positive output points outward.
    xy = offsets[:, :2]
    if np.any(xy.min(axis=0) > 0) or np.any(xy.max(axis=0) < 0):
        return np.nan
    matrix = np.column_stack((xy, np.ones(len(offsets))))
    coeff, _, rank, _ = np.linalg.lstsq(matrix, offsets[:, 2], rcond=None)
    return float(-side * coeff[-1]) if rank == 3 else np.nan


def _add_acidic_patch_sasa(frame, motifs, isolated_dir, environment_dir, *, role_prefix="acidic_patch"):
    burial_path = environment_dir / "residue_burial.parquet"
    if not burial_path.is_file():
        return frame
    burial = pd.read_parquet(burial_path)
    atom_paths = [folder / "atom_sasa.parquet" for folder in (isolated_dir, environment_dir)]
    atoms = [pd.read_parquet(path) for path in atom_paths] if all(path.is_file() for path in atom_paths) else []
    for name, motif in motifs.items():
        if not name.startswith(role_prefix + "_"):
            continue
        prefix = f"sdc4_motif_{name}_"
        resids = motif["resindices"]
        sub = burial.loc[burial.topology_residue_index.isin(resids)]
        cols = ["environment_sasa_nm2", "buried_sasa_nm2"]
        totals = sub.groupby("time_ps")[cols].sum(min_count=len(resids)).add_prefix(prefix)
        frame = frame.merge(totals, on="time_ps", how="left", validate="one_to_one")
        if not atoms:
            continue
        selected = [
            table.loc[table.topology_residue_index.isin(resids)
                      & table.atom_name.isin(["OD1", "OD2", "OE1", "OE2"]),
                      ["time_ps", "atom_index", "sasa_nm2"]]
            for table in atoms
        ]
        a, b = selected
        paired = a.merge(b, on=["time_ps", "atom_index"], suffixes=("_isolated", "_environment"),
                         validate="one_to_one")
        if len(paired) != len(a) or len(paired) != len(b):
            raise ValueError(f"SASA acidic oxygens differ between runs for {name}")
        if paired.empty:
            continue
        cols = ["sasa_nm2_isolated", "sasa_nm2_environment"]
        paired[cols] = paired[cols].where(np.isfinite(paired[cols]))
        totals = paired.groupby("time_ps")[cols].sum(min_count=paired.atom_index.nunique())
        totals.columns = [prefix + "acidic_oxygen_isolated_sasa_nm2",
                          prefix + "acidic_oxygen_environment_sasa_nm2"]
        totals[prefix + "acidic_oxygen_buried_sasa_nm2"] = totals.iloc[:, 0] - totals.iloc[:, 1]
        frame = frame.merge(totals, on="time_ps", how="left", validate="one_to_one")
    return frame




def _id(label):
    value = re.sub(r"[^A-Za-z0-9_]+", "_", str(label)).strip("_")
    if not value:
        raise ValueError("Empty/invalid mechanism group label")
    return value


def _box(u):
    box = np.asarray(u.dimensions, float)
    if box.shape != (6,) or not np.all(np.isfinite(box)) or np.any(box[:3] <= 0):
        raise ValueError("Mechanism measurements require a finite periodic box")
    if not np.allclose(box[3:], 90., atol=.05):
        raise ValueError("Molecular xy maps and local height fields require an orthorhombic box")
    return box


def _vector(a, b, box):
    return minimize_vectors(np.asarray(b, float) - np.asarray(a, float), box)


def _center(atoms, box):
    if not len(atoms):
        raise ValueError("Cannot calculate a center from an empty selection")
    return periodic_center(atoms.positions, box)


def _angle(a, b):
    a, b = unit(a), unit(b)
    return float(np.degrees(np.arccos(np.clip(np.dot(a, b), -1., 1.)))) if (
        np.all(np.isfinite(a)) and np.all(np.isfinite(b))
    ) else np.nan


def _proline_rama_region(phi, psi):
    """Operational single-residue Ramachandran region; not DSSP or beta-turn."""
    if not np.isfinite(phi) or not np.isfinite(psi):
        return "missing"
    if -105. <= phi <= -50. and 100. <= psi <= 180.:
        return "PPII_like"
    if -180. <= phi < -105. and 90. <= psi <= 180.:
        return "beta_extended_like"
    if -100. <= phi <= -30. and -80. <= psi <= 10.:
        return "alphaR_like"
    return "other"


def _composition_enrichment(table, availability_column, contact_column="contacted_molecules"):
    """Species contact share divided by availability share, within each
    frame/region/leaflet. Undefined fractions remain NaN."""
    result = np.full(len(table), np.nan)
    if table.empty:
        return result
    any_contact = table["moiety"].eq("any").to_numpy()
    subset = table.loc[any_contact]
    totals = subset.groupby(
        ["time_ps", "region", "leaflet"], sort=False
    )[[contact_column, availability_column]].transform("sum")
    contacts = subset[contact_column].to_numpy(float)
    available = subset[availability_column].to_numpy(float)
    contact_totals = totals[contact_column].to_numpy(float)
    available_totals = totals[availability_column].to_numpy(float)
    valid = ((contacts >= 0) & (available > 0) &
             (contact_totals > 0) & (available_totals > 0))
    ratio = np.full(len(subset), np.nan)
    ratio[valid] = ((contacts[valid] / contact_totals[valid]) /
                    (available[valid] / available_totals[valid]))
    result[any_contact] = ratio
    return result


def _contacts(a, b, cutoff, box):
    if not len(a) or not len(b):
        return np.empty((0, 2), dtype=int)
    return capped_distance(
        a.positions, b.positions, max_cutoff=float(cutoff),
        box=box, return_distances=False,
    )


def _local_surface(xy, z, minimum=8):
    """Quadratic z=a*x²+b*y²+c*xy+d*x+e*y+f, local small-slope H≈a+b."""
    if len(xy) < minimum:
        return np.nan
    x, y = xy[:, 0], xy[:, 1]
    scale = max(np.sqrt(np.mean(x*x+y*y)), 1.)
    X, Y = x / scale, y / scale
    design = np.column_stack((X*X, Y*Y, X*Y, X, Y, np.ones(len(X))))
    if np.linalg.matrix_rank(design) < 6 or np.linalg.cond(design) > 1e7:
        return np.nan
    coefficients = np.linalg.lstsq(design, z, rcond=None)[0]
    return float((coefficients[0] + coefficients[1]) / (scale * scale))


def _backbone_axis(atoms, box):
    """PBC-unwrapped PCA axis, oriented along the selected residue sequence."""
    xyz = atoms.positions.astype(float)
    if len(xyz) < 3 or not np.all(np.isfinite(xyz)):
        return np.full(3, np.nan)
    xyz = xyz[0] + minimize_vectors(xyz - xyz[0], box)
    _, singular, vt = np.linalg.svd(xyz - xyz.mean(axis=0), full_matrices=False)
    # A collapsed segment or tied leading components have no unique axis.
    # SVD still returns a basis, but its arbitrary direction is not geometry.
    if singular[0] < 1e-8 or np.isclose(singular[0], singular[1], rtol=1e-7, atol=1e-8):
        return np.full(3, np.nan)
    direction = vt[0]
    if np.dot(direction, xyz[-1] - xyz[0]) < 0:
        direction = -direction
    return unit(direction)


def local_order_options(spec, naming=None):
    """Local -S_CH options: membrane_order tail naming, local_order population.

    Only ``tails`` and ``lipid_overrides`` (with any resolved ``tail_preset``)
    come from ``analyses.membrane_order``; other order settings keep defaults.
    """
    options = dict(DEFAULTS["analyses"]["membrane_order"])
    options.update({key: (naming or {})[key] for key in ("tails", "lipid_overrides", "tail_preset")
                    if key in (naming or {})})
    options.update(spec)
    return options


def _normal_order_setup(u, spec, naming=None):
    if not spec.get("enabled", False):
        return None
    options = local_order_options(spec, naming)
    if not options.get("lipid_selection"):
        raise ValueError("local_membrane.local_order.lipid_selection is required")
    _, (sites, carbons, hydrogens, pairs), _ = _order_sites(u, options)
    return {"sites": sites, "carbons": carbons, "hydrogens": hydrogens,
            "pairs": pairs, "resindices": np.array([s.residue_index for s in sites])}


def _order_by_residue(o, box, axis):
    pairs = o["pairs"]
    vec = minimize_vectors(
        o["hydrogens"].positions[pairs[:, 1]]
        - o["carbons"].positions[pairs[:, 0]], box,
    )
    norms = np.linalg.norm(vec, axis=1)
    valid = norms > 1e-8
    value = np.full(len(pairs), np.nan)
    value[valid] = -0.5 * (3 * (vec[valid, axis] / norms[valid])**2 - 1)
    sums = np.bincount(pairs[:, 0][valid], weights=value[valid],
                       minlength=len(o["sites"]))
    counts = np.bincount(pairs[:, 0][valid], minlength=len(o["sites"]))
    site = np.divide(sums, counts, out=np.full(len(o["sites"]), np.nan),
                     where=counts > 0)
    # Lipids with more tail sites are *not* allowed to dominate the mean.
    indices, inverse = np.unique(o["resindices"], return_inverse=True)
    good = np.isfinite(site)
    residue_sum = np.bincount(inverse[good], weights=site[good], minlength=len(indices))
    residue_count = np.bincount(inverse[good], minlength=len(indices))
    return indices, np.divide(
        residue_sum, residue_count, out=np.full(len(indices), np.nan),
        where=residue_count > 0,
    )



def validate_protein_domains(protein, tm_chains, ectodomains, *, system=None):
    """Require each selected structural domain to belong to the protein."""
    protein_residues = set(map(int, protein.resindices))
    for kind, groups in (("tm_chains", tm_chains), ("ectodomains", ectodomains)):
        for label, atoms in groups.items():
            if not set(map(int, atoms.resindices)).issubset(protein_residues):
                prefix = f"{system}: " if system else ""
                raise ValueError(
                    f"{prefix}SDC4 {kind}.{label} includes residues outside "
                    "the configured protein selection"
                )


def resolve_helix_motifs(universe, tm_chains, *, pattern="GGIVG", required=False):
    """Resolve both TM motifs once using the shared sequence matcher.

    Used by topology preflight and execution; topology selections, not fixed
    residue numbers, define the available motif. Returns (atoms, sequences).
    """
    motifs, sequences = {}, {}
    for chain, tm in tm_chains.items():
        ca = tm.select_atoms("name CA")
        if not len(ca):
            raise ValueError(f"TM selection for {chain} must contain CA atoms")
        matches = sequence_matches(ca, {"helix_motif": pattern}) if pattern else {}
        if len(matches) > 1:
            raise ValueError(
                f"TM chain {chain} has ambiguous {pattern} mapping ({len(matches)} matches); "
                "select one protein chain and one TM motif"
            )
        sequence = "".join(AA3.get(atom.resname.upper(), "X") for atom in ca)
        sequences[chain] = sequence
        if not matches and required:
            raise ValueError(
                f"No {pattern} found in TM chain {chain} (sequence={sequence!r}); "
                "verify topology chain IDs and TM residue range"
            )
        indices = np.concatenate(list(matches.values())) if matches else np.empty(0, int)
        motifs[chain] = heavy(universe.atoms[np.isin(universe.atoms.resindices, indices)])
    return motifs, sequences


def _tm_contact_metrics(pairs, tm_heavy, gxxxg, names):
    """Aggregate TM and GGIVG labels from the measured interprotomer residue pairs.

    The whole-protein contact table is the primary observable. Motifs only
    filter its residue identities; no additional distance search is necessary.
    """
    first, second = names
    a = pairs["topology_residue_index_A"].to_numpy(dtype=int)
    b = pairs["topology_residue_index_B"].to_numpy(dtype=int)
    atom_pairs = pairs["atom_contact_pairs"].to_numpy(dtype=int)
    a_first, b_first = (np.isin(indices, tm_heavy[first].resindices) for indices in (a, b))
    a_second, b_second = (np.isin(indices, tm_heavy[second].resindices) for indices in (a, b))
    subset = (a_first & b_second) | (a_second & b_first)
    motif_a_first, motif_b_first = (np.isin(indices, gxxxg[first].resindices) for indices in (a, b))
    motif_a_second, motif_b_second = (np.isin(indices, gxxxg[second].resindices) for indices in (a, b))
    first_contacts = (motif_a_first & b_second) | (motif_b_first & a_second)
    second_contacts = (motif_a_second & b_first) | (motif_b_second & a_first)
    both_mapped = bool(len(gxxxg[first]) and len(gxxxg[second]))
    joint = (motif_a_first & motif_b_second) | (motif_b_first & motif_a_second)
    return {
        "sdc4_tm_interface_residue_pairs": int(subset.sum()),
        f"sdc4_gxxxg_{first}_to_other_tm_residue_pairs": (
            int(first_contacts.sum()) if len(gxxxg[first]) else np.nan
        ),
        f"sdc4_gxxxg_{second}_to_other_tm_residue_pairs": (
            int(second_contacts.sum()) if len(gxxxg[second]) else np.nan
        ),
        "sdc4_gxxxg_interface_atom_contacts": (
            int(atom_pairs[joint].sum()) if both_mapped else np.nan
        ),
        "sdc4_gxxxg_interface_residue_pairs": (
            int(joint.sum()) if both_mapped else np.nan
        ),
    }


