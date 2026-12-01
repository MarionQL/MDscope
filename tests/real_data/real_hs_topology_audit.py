"""Audit configured SDC4 selections on both pinned TPRs, without coordinates."""
import os
from pathlib import Path

import MDAnalysis as mda
import numpy as np
import yaml

from mdscope.core.glycans import discover_covalent_glycans, glycan_sugars
from mdscope.systems.sdc4.potassium_bridge_audit import topology_sites

ROOT = Path(os.environ.get("MDSCOPE_REAL_DATA", "examples/data"))
CFG = yaml.safe_load(Path("synd4_full_mechanisms.yaml").read_text())
AN = CFG["analyses"]
from mdscope.config import resolve_config
from mdscope.config.mechanisms import mechanism_settings, mechanism_names
SPEC = mechanism_settings(resolve_config(CFG, check_paths=False))
ATTACHMENTS = {"PROA_S39", "PROA_S61", "PROA_S63",
               "PROB_S309", "PROB_S331", "PROB_S333"}


def ids(group):
    return set(map(int, group.indices))


def audit(u, system, populations):
    errors = []

    def check(label, condition, detail=""):
        print(f"{system} {'PASS' if condition else 'FAIL'} {label}: {detail}", flush=True)
        if not condition:
            errors.append(label)

    def select(selection):
        return u.select_atoms(selection)

    protein = select(SPEC["protein_selection"])
    prot = ids(protein)
    chains, _, audit = discover_covalent_glycans(u, SPEC["hs_auto"])
    hs = set().union(*(ids(group) for group in chains.values()))
    check("HS attachments", set(chains) == ATTACHMENTS, audit)
    # Independent ownership check: all nonprotein atoms in protein bonded
    # fragments must be accounted for by the configured HS selections.
    attached = set().union(*(ids(f) for f in protein.fragments)) - prot
    check("complete attached glycan coverage", attached == hs,
          f"missing={len(attached-hs)} extra={len(hs-attached)}")
    sugars, oxygens, _, _ = glycan_sugars(u, SPEC["hs_auto"])
    check("ordered HS sugar coverage",
          set(sugars.topology_residue_index) == set(u.atoms[sorted(hs)].resindices),
          sugars.groupby("chain").size().to_dict())
    expected_o = {a.index for a in u.atoms[sorted(hs)] if abs(a.mass-16) < .6}
    check("HS hydration oxygen coverage", ids(oxygens) == expected_o,
          f"selected={len(oxygens)} expected={len(expected_o)}")
    for chain, tm in SPEC["tm_chains"].items():
        group = select(tm)
        check(f"TM {chain}", len(group) == 21 and len(group.residues) == 21,
              list(group.residues.resids))
    for chain in ("PROA", "PROB"):
        group = select(f"protein and chainID {chain}")
        check(f"protein {chain}", len(group.residues) == 198, len(group.residues))
    lipid_atoms = set()
    species_atoms = {}
    for species, selection in SPEC["lipid_anchors"].items():
        anchors = select(selection)
        fragments = anchors.fragments if len(anchors) else []
        owned = set().union(*(ids(f) for f in fragments))
        check(f"{species} unique anchors", len(anchors) == len(fragments),
              f"anchors={len(anchors)} fragments={len(fragments)}")
        if species in populations:
            check(f"{species} population", len(anchors) == populations[species],
                  len(anchors))
        else:
            check(f"{species} present", len(anchors) > 0, len(anchors))
        check(f"{species} disjoint ownership", not (owned & (lipid_atoms | hs | prot)))
        lipid_atoms |= owned
        species_atoms[species] = owned
    for analysis, key in (("sdc4_mechanisms", "lipid_contact_selection"),
                          ("local_environment", "lipid_selection"),
                          ("lipid_contacts", "selection"),
                          ("lipid_hydrogen_bonds", "lipid_selection")):
        actual = ids(select((SPEC if analysis == "sdc4_mechanisms" else AN[analysis])[key]))
        check(f"{analysis} whole lipid coverage", actual == lipid_atoms,
              f"missing={len(lipid_atoms-actual)} extra={len(actual-lipid_atoms)}")
    from mdscope.core.molecules import lipid_ownership, lipid_anchor_map
    from mdscope.core.lipid_geometry import anchor_groups
    contact_atoms = select(SPEC["lipid_contact_selection"])
    molecule_ids, molecule_species = lipid_ownership(u, contact_atoms, SPEC["lipid_anchors"])
    observed = {int(molecule_ids[ix]): molecule_species[ix] for ix in contact_atoms.indices}
    species, anchors, _, _ = anchor_groups(u, {"species_selections": SPEC["lipid_anchors"], "allow_absent_species": True})
    anchor_map = lipid_anchor_map(u, contact_atoms, anchors)
    check("shared complete molecular ownership", len(observed) == len(anchors)
          and np.all(anchor_map[contact_atoms.indices] >= 0)
          and all(np.count_nonzero(species == label) == sum(value == label for value in observed.values())
                  for label in set(species)), f"molecules={len(observed)} anchors={len(anchors)}")
    check("local_environment HS", ids(select(AN["local_environment"]["glycan_selection"])) == hs)
    env = ids(select(AN["sasa"]["runs"]["environment"]["occluder_selection"]))
    check("environment SASA coverage", env == prot | hs | lipid_atoms,
          f"missing={len((prot|hs|lipid_atoms)-env)} extra={len(env-(prot|hs|lipid_atoms))}")
    moieties = {k: ids(select(v)) for k, v in SPEC["lipid_moiety_selections"].items()}
    cer = set().union(*(species_atoms[k] for k in ("GM1a", "BGAL", "CER160")))
    cer_heavy = {a.index for a in u.atoms[sorted(cer)] if a.mass > 2}
    combined = set().union(*moieties.values())
    check("ceramide moiety disjointness", sum(map(len, moieties.values())) == len(combined))
    check("ceramide moiety heavy atom coverage", combined == cer_heavy,
          f"missing={[(a.resname,a.name) for a in u.atoms[sorted(cer_heavy-combined)[:20]]]} extra={len(combined-cer_heavy)}")
    for species in ("GM1a", "BGAL", "CER160"):
        check(f"{species} matched tails", len(moieties["ceramide_tail"] & species_atoms[species]) == 30 * populations[species])
    sites, potassium, water, _, _, _ = topology_sites(u, CFG)
    expected = set(sites.loc[sites.kind.str.startswith("hs_"), "atom_index"])
    selected = ids(select(AN["solvation"]["targets"]["hs_anionic"]["oxygen"]["selection"]))
    check("HS anionic oxygen chemistry", selected == expected and selected <= hs,
          f"missing={[(a.resname,a.name) for a in u.atoms[sorted(expected-selected)[:20]]]} extra={[(a.resname,a.name) for a in u.atoms[sorted(selected-expected)[:20]]]}")
    print(sites.groupby(["owner", "kind"]).size().to_string(), flush=True)
    check("potassium identity", ids(potassium) == ids(select(SPEC["ion_selections"]["K"])), len(potassium))
    chloride = select(SPEC["ion_selections"]["Cl"])
    check("chloride identity", len(chloride) > 0 and np.allclose(chloride.charges, -1, atol=.05)
          and np.allclose(chloride.masses, 35.45, atol=.6), len(chloride))
    check("water oxygen identity", ids(water) == ids(select(SPEC["water_oxygen_selection"])), len(water))
    print("LOCAL ENVIRONMENT: contacts now use bonded molecular species ownership.", flush=True)
    target = yaml.safe_load(Path("synd4_targeted_corrections.yaml").read_text())
    target_an = target["analyses"]
    check("targeted mechanism selections unchanged", mechanism_settings(resolve_config(target, check_paths=False)) == SPEC)
    check("targeted SASA and DSSP selections unchanged", all(target_an[k] == AN[k] for k in ("sasa", "dssp")))
    check("targeted analysis set", {k for k, v in target_an.items() if v.get("enabled")} == {"density_1d", "dssp", "sasa", "hydration", *mechanism_names(resolve_config(target, check_paths=False))})
    density = target_an["density_1d"]["selections"]["acyl_tails"]["selection"]
    check("density ceramide inclusion", moieties["ceramide_tail"] <= ids(select(density)),
          f"missing tail carbons={len(moieties['ceramide_tail']-ids(select(density)))}")
    return [f"{system}: {error}" for error in errors]


def main():
    errors = []
    for system, populations in (("carb", dict(GM1a=24, BGAL=58, CER160=0)),
                                ("nocarb", dict(GM1a=0, BGAL=0, CER160=82))):
        u = mda.Universe(str(ROOT / f"{system}-sdc4-step7_production.tpr"))
        errors.extend(audit(u, system, populations))
    if errors:
        raise SystemExit("Selection audit failures: " + "; ".join(errors))
    print("CONFIGURED TOPOLOGY SELECTION AUDIT PASS", flush=True)


if __name__ == "__main__":
    main()
