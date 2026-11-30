"""Verify the production hydrophobic contact selection on pinned TPRs."""
import os
from pathlib import Path

import MDAnalysis as mda
import numpy as np
import yaml

ROOT = Path(os.environ.get("MDSCOPE_REAL_DATA", "examples/data"))
SPEC = yaml.safe_load(Path("synd4_lipid_contacts_hydrophobic.yaml").read_text())["analyses"]["lipid_contacts"]
COUNTS = dict(POPC=32, DPPC=30, POPE=32, POPI=32, POPS=32,
              PSM=30, DOPC=34, CHL1=26, GM1a=30, BGAL=30, CER160=30)
POPULATIONS = dict(POPC=194, DPPC=120, POPE=170, POPI=40, POPS=80,
                   PSM=88, DOPC=56, CHL1=802)


def expected_names(species):
    if species == "CHL1":
        return {f"C{i}" for i in range(1, 28) if i != 3}
    if species in {"PSM", "GM1a", "BGAL", "CER160"}:
        return {f"C{i}F" for i in range(2, 17)} | {f"C{i}S" for i in range(4, 19)}
    sn1 = 18 if species == "DOPC" else 16
    sn2 = 16 if species == "DPPC" else 18
    return {f"C3{i}" for i in range(2, sn1 + 1)} | {f"C2{i}" for i in range(2, sn2 + 1)}


def main():
    for system, extra in (
        ("carb", dict(GM1a=24, BGAL=58, CER160=0)),
        ("nocarb", dict(GM1a=0, BGAL=0, CER160=82)),
    ):
        u = mda.Universe(str(ROOT / f"{system}-sdc4-step7_production.tpr"))
        selected = u.select_atoms(SPEC["selection"])
        expected_population = POPULATIONS | extra
        remaining = set(selected.indices)
        mask = np.zeros(len(u.atoms), dtype=bool)
        mask[selected.indices] = True
        for species, anchor_sel in SPEC["species_selections"].items():
            anchors = u.select_atoms(anchor_sel)
            assert len(anchors) == expected_population[species], (system, species, len(anchors))
            if not len(anchors):
                continue
            names = expected_names(species)
            assert len(names) == COUNTS[species]
            fragments = anchors.fragments
            assert len(fragments) == len(anchors), (system, species, "nonunique anchors")
            for fragment in fragments:
                atoms = fragment[mask[fragment.indices]]
                assert len(atoms) == COUNTS[species], (system, species, len(atoms))
                assert set(atoms.names) == names, (system, species, sorted(atoms.names))
                assert set(atoms.indices) <= remaining, (system, species, "overlap")
                remaining.difference_update(atoms.indices)
                assert all(11.9 < a.mass < 12.2 for a in atoms), (system, species, "noncarbon")
                assert all(all(b.mass < 2 or 11.9 < b.mass < 12.2
                               for b in a.bonded_atoms) for a in atoms), (system, species, "polar bond")
            print(f"{system} {species}: {len(anchors)} molecules x {COUNTS[species]} carbons PASS", flush=True)
        assert not remaining, (system, "unowned selected atoms", len(remaining))
    print("HYDROPHOBIC TOPOLOGY VALIDATION PASS", flush=True)


if __name__ == "__main__":
    main()
