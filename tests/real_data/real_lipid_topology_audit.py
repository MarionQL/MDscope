"""Inventory chemically relevant lipid atoms in pinned TPRs; no XTC required.

Candidate names are diagnostic, not an approved production selection.
"""
from collections import Counter
import os
from pathlib import Path

import MDAnalysis as mda
import yaml

ROOT = Path(os.environ.get("MDSCOPE_REAL_DATA", "examples/data"))
SPEC = yaml.safe_load(Path("synd4_full_mechanisms.yaml").read_text())["analyses"]["lipid_contacts"]


def audit():
    signatures = {}
    errors = []
    for system, filename in (
        ("carb", "carb-sdc4-step7_production.tpr"),
        ("nocarb", "nocarb-sdc4-step7_production.tpr"),
    ):
        u = mda.Universe(str(ROOT / filename))
        print(f"TOPOLOGY {system}: {filename}, atoms={len(u.atoms)}", flush=True)
        seen = set()
        for species, selection in SPEC["species_selections"].items():
            anchors = u.select_atoms(selection)
            print(f"SPECIES {species}: anchors={len(anchors)}", flush=True)
            if not len(anchors):
                print("ABSENT", flush=True)
                continue
            fragments = anchors.fragments
            anchor_ids = set(anchors.indices)
            counts = Counter()
            patterns = Counter()
            for fragment in fragments:
                ids = set(fragment.indices)
                hits = ids & anchor_ids
                if len(hits) != 1 or ids & seen:
                    errors.append(f"{system}/{species}: nonunique molecule or anchor")
                    continue
                seen.update(ids)
                anchor = u.atoms[next(iter(hits))]
                scaffold = anchor.residue.atoms
                carbon = scaffold.select_atoms("name C*")
                candidate = scaffold.select_atoms(
                    "name C*" if species == "CHL1" else
                    "name C2* C3* C*S C*F"
                )
                counts[len(candidate)] += 1
                # Bonded heteroatom neighbors flag polar/carbonyl candidates.
                # Full bonded-neighbor inventory also allows chemistry review.
                inventory = tuple(sorted(
                    (str(a.name), str(a.type), float(a.mass),
                     tuple(sorted((str(b.resname), str(b.name), str(b.type))
                                  for b in a.bonded_atoms)))
                    for a in carbon
                ))
                patterns[(tuple(sorted(candidate.names)), inventory,
                          tuple(sorted(set(fragment.resnames))))] += 1
            print(f"MOLECULES {len(fragments)}; candidate count histogram {dict(counts)}")
            if not counts or 0 in counts or sum(counts.values()) != len(anchors):
                errors.append(f"{system}/{species}: incomplete candidate/anchor coverage")
            for (names, inventory, residues), multiplicity in patterns.items():
                print(f"PATTERN molecules={multiplicity} residues={residues}")
                print("CANDIDATE", " ".join(names))
                print("EXCLUDED", " ".join(sorted({row[0] for row in inventory} - set(names))))
                for name, atom_type, mass, bonded in inventory:
                    print(f"CARBON {name} type={atom_type} mass={mass:.3f} bonds={bonded}")
            if species in {"GM1a", "BGAL", "CER160"}:
                signatures[system, species] = {key[0] for key in patterns}
            print(flush=True)
    for identity, names in signatures.items():
        print(f"CERAMIDE_CANDIDATE {identity}: {sorted(names)}", flush=True)
    if signatures:
        identical = len({frozenset(names) for names in signatures.values()}) == 1
        print(f"CERAMIDE_CANDIDATE_NAMES_MATCH={identical}", flush=True)
    if errors:
        raise ValueError("; ".join(errors))
    print("INVENTORY COMPLETE; chemical review still required", flush=True)


if __name__ == "__main__":
    audit()
