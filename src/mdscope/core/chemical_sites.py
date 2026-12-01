"""Bond-, element-mass- and charge-verified terminal anionic oxygen sites."""
import numpy as np
import pandas as pd

COLUMNS = ["owner", "kind", "resindex", "resid", "resname", "center_name",
           "atom_index", "atom_name", "charge_e"]


def bond_neighbors(universe):
    neighbors = [[] for _ in universe.atoms]
    for first, second in universe.bonds.indices:
        neighbors[first].append(second)
        neighbors[second].append(first)
    return neighbors


def anionic_oxygen_sites(universe, groups, *, neighbors=None):
    """Identify carboxylate, sulfate and sulfamate oxygens in selected groups.

    No protein, glycan, force-field residue name or sequence is inferred. The
    complete bonded neighborhood and negative oxygen charge are mandatory.
    Group selections define residue membership; the returned atom IDs are
    full-topology identities, including when groups contain only site atoms.
    """
    masses, charges = universe.atoms.masses, universe.atoms.charges
    oxygen = np.abs(masses - 16) < .6
    carbon = np.abs(masses - 12) < .6
    nitrogen = np.abs(masses - 14) < .6
    sulfur = np.abs(masses - 32) < .6
    neighbors = bond_neighbors(universe) if neighbors is None else neighbors
    records = []
    for owner, group in groups.items():
        for residue in group.residues:
            for center in residue.atoms:
                bonded = np.asarray(neighbors[center.index], dtype=int)
                oxygens = bonded[oxygen[bonded]]
                terminals = [i for i in oxygens if len(neighbors[i]) == 1]
                if (carbon[center.index] and len(bonded) == 3 and len(terminals) == 2
                        and carbon[bonded[~oxygen[bonded]]].sum() == 1):
                    kind = "carboxylate"
                elif (sulfur[center.index] and len(bonded) == 4 and len(terminals) == 3
                      and (len(oxygens) == 4 or (len(oxygens) == 3 and nitrogen[bonded].sum() == 1))):
                    kind = "sulfate" if len(oxygens) == 4 else "sulfamate"
                else:
                    continue
                for index in terminals:
                    atom = universe.atoms[index]
                    if charges[index] >= 0 or atom.resindex != residue.ix:
                        raise ValueError(f"Unexpected oxygen charge or residue at atom {index}")
                    records.append((owner, kind, residue.ix, residue.resid, residue.resname,
                                    center.name, index, atom.name, float(charges[index])))
    return pd.DataFrame(records, columns=COLUMNS)
