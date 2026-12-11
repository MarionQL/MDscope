"""Independent #307 checks on the two pinned TPRs, through current selection contracts."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import MDAnalysis as mda
import numpy as np
import yaml

from mdscope.config import load_config, resolve_config
from mdscope.config.runs import bind_measurement_selections
from mdscope.core.glycans import discover_covalent_glycans, glycan_sugars
from mdscope.core.molecules import lipid_ownership
from mdscope.core.provenance import file_digest
from mdscope.pipeline.runner import burial_requests, frame_requests, replicas, species_anchors, topology_census

HERE = Path(__file__).resolve().parent
ATTACHMENTS = {"PROA_S39", "PROA_S61", "PROA_S63", "PROB_S309", "PROB_S331", "PROB_S333"}
COMMON = dict(POPC=194, DPPC=120, POPE=170, POPI=40, POPS=80, PSM=88, DOPC=56, CHL1=802)
EXTRA = {"carb": dict(GM1a=24, BGAL=58, CER160=0), "nocarb": dict(GM1a=0, BGAL=0, CER160=82)}
CERAMIDES = ("GM1a", "BGAL", "CER160")


def hydrophobic_names(species):
    if species == "CHL1":
        return {f"C{i}" for i in range(1, 28) if i != 3}
    if species in ("PSM", *CERAMIDES):
        return {f"C{i}F" for i in range(2, 17)} | {f"C{i}S" for i in range(4, 19)}
    first = 18 if species == "DOPC" else 16
    second = 16 if species == "DPPC" else 18
    return {f"C3{i}" for i in range(2, first + 1)} | {f"C2{i}" for i in range(2, second + 1)}


def atom_ids(group):
    return set(map(int, group.indices))


def matches(expected, actual):
    def fingerprint(values):
        values = np.asarray(sorted(values), dtype="<i8")
        return {"count": len(values), "sha256_sorted_int64_le": sha256(values.tobytes()).hexdigest()}

    return {"pass": expected == actual, "expected": fingerprint(expected), "actual": fingerprint(actual),
            "missing_atom_indices": sorted(expected - actual), "extra_atom_indices": sorted(actual - expected)}


def disjoint_ownership(protein, hs, lipids):
    populations = {"protein": protein, "HS": hs, "whole lipids": lipids}
    pairs = {f"{a} / {b}": matches(set(), populations[a] & populations[b])
             for a, b in combinations(populations, 2)}
    return {"pass": all(pair["pass"] for pair in pairs.values()), "pairs": pairs}


def compare_bound_selections(bound, mapping, references):
    """Compare every bound role with the owner-specified historical expectation."""
    actual = {f"{key.estimator_id}/{key.run_id}/{item.selection.id}": (key, item)
              for key, measurement in bound.items() for item in measurement.selections}
    if actual.keys() != mapping.keys():
        raise ValueError(f"Mapping must cover all bound roles: missing {sorted(actual.keys() - mapping.keys())}, "
                         f"unknown {sorted(mapping.keys() - actual.keys())}")
    checks = {}
    for role, (key, item) in actual.items():
        declaration = mapping[role]
        if isinstance(declaration, dict) and set(declaration) == {"atom_indices"}:
            indices = declaration["atom_indices"]
            if (not isinstance(indices, list) or any(type(i) is not int or i < 0 for i in indices)
                    or len(set(indices)) != len(indices)):
                raise ValueError(f"{role}: expected unique nonnegative owner-approved atom indices")
            expected = set(indices)
        elif (isinstance(declaration, list) and declaration
              and all(isinstance(name, str) and name in references for name in declaration)):
            expected = set().union(*(references[name] for name in declaration))
        else:
            raise ValueError(f"{role}: expected historical reference sets or owner-approved atom indices")
        checks[role] = {**matches(expected, set(map(int, item.atom_indices))),
                        "expectation": declaration, "scientific_id": key.scientific_id,
                        "bound_selector": item.selection.expression}
    return checks


def neighbors_for(bonds, indices):
    """Keep only the adjacency lists needed by the reference assertions."""
    result = {i: [] for i in indices}
    selected = bonds[np.isin(bonds, list(indices)).any(axis=1)]
    for first, second in selected:
        if first in result:
            result[first].append(int(second))
        if second in result:
            result[second].append(int(first))
    return result


def anionic_oxygen(expected_hs, neighbors, masses, charges, residues):
    """Historical terminal-oxygen chemistry oracle on the bonded HS subgraph."""
    expected = set()
    for center in expected_hs:
        bonded = neighbors[center]
        oxygen = [i for i in bonded if abs(masses[i] - 16) < .6]
        terminal = [i for i in oxygen if len(neighbors.get(i, ())) == 1]
        other = [i for i in bonded if i not in oxygen]
        carboxylate = (abs(masses[center] - 12) < .6 and len(bonded) == 3 and len(terminal) == 2
                       and all(abs(masses[i] - 12) < .6 for i in other))
        sulfur = abs(masses[center] - 32) < .6 and len(bonded) == 4 and len(terminal) == 3
        sulfate = sulfur and (len(oxygen) == 4 or (len(oxygen) == 3
                   and len(other) == 1 and abs(masses[other[0]] - 14) < .6))
        if carboxylate or sulfate:
            if not all(charges[i] < 0 and residues[i] == residues[center] for i in terminal):
                raise ValueError(f"Unexpected oxygen charge or residue at center {center}")
            expected.update(terminal)
    return expected


def audit_glycans(u, spec, protein, bonds, masses, charges, resindices, checks):
    chains, attachments, _ = discover_covalent_glycans(u, spec["glycan"])
    checks["HS attachment names"] = {"pass": set(attachments) == ATTACHMENTS,
                                    "expected": sorted(ATTACHMENTS), "actual": sorted(attachments)}
    expected_hs = set.union(*(atom_ids(fragment) for fragment in protein.fragments)) - atom_ids(protein)
    actual = set.union(*(atom_ids(group) for group in chains.values()))
    checks["HS bonded atom coverage"] = matches(expected_hs, actual)
    sugars, oxygen, _, _ = glycan_sugars(u, spec["glycan"])
    neighbors = neighbors_for(bonds, expected_hs | set.union(*(atom_ids(a) for a in attachments.values())))
    # Independently walk bond distances between residues from each pinned attachment.
    paths = {}
    for name, site in attachments.items():
        anchor, = site.indices
        root_atom, = (i for i in neighbors[anchor] if i in expected_hs)
        residue = int(resindices[root_atom])
        order = []
        while residue not in order:
            order.append(residue)
            candidates = {int(resindices[partner]) for index in u.residues[residue].atoms.indices
                          for partner in neighbors.get(index, ())
                          if partner in expected_hs and int(resindices[partner]) not in order}
            if not candidates:
                break
            residue, = candidates
        expected = [(i, str(u.residues[i].resname)) for i in order]
        observed = list(sugars.loc[sugars.chain == name, ["topology_residue_index", "sugar_type"]]
                        .itertuples(index=False, name=None))
        paths[name] = {"expected": expected, "actual": observed, "pass": expected == observed,
                       "attachment_index": int(anchor)}
    checks["HS ordered sugars"] = {"pass": all(item["pass"] for item in paths.values()), "chains": paths}
    checks["HS hydration oxygen"] = matches({i for i in expected_hs if abs(masses[i] - 16) < .6}, atom_ids(oxygen))
    expected_anions = anionic_oxygen(expected_hs, neighbors, masses, charges, resindices)
    checks["HS terminal anionic oxygen"] = matches(expected_anions, atom_ids(u.select_atoms(spec["anionic_oxygen"])))
    return actual


def audit_lipids(u, cfg, spec, universe_species, bonds, masses, checks):
    whole = u.select_atoms(spec["whole_lipids"])
    hydro = atom_ids(u.select_atoms(spec["hydrophobic"]))
    configured, _ = topology_census(cfg, universe_species, u, universe_species)
    owners, species_by_atom = lipid_ownership(u, whole, cfg["populations"])
    expected_whole, expected_hydro, expected_ceramide, expected_tail = set(), set(), set(), set()
    neighbors = neighbors_for(bonds, hydro)
    seen = set()
    population = COMMON | EXTRA[universe_species]
    for species, indices in configured.items():
        expected = hydrophobic_names(species)
        molecules = []
        for anchor in indices:
            fragment = u.atoms[anchor].fragment
            identities = atom_ids(fragment)
            wanted = {int(i) for i, name in zip(fragment.indices, fragment.names, strict=True) if name in expected}
            observed = identities & hydro
            chemistry_failures = sorted(i for i in observed if not (
                11.9 < masses[i] < 12.2 and all(.5 < masses[j] < 2 or 11.9 < masses[j] < 12.2
                                               for j in neighbors[i])))
            actual_names = Counter(map(str, u.atoms[sorted(observed)].names))
            molecule_id = min(identities)
            failures = {"shared_atoms": sorted(identities & seen),
                        "wrongly_owned_atoms": sorted(i for i in identities
                            if owners[i] != molecule_id or species_by_atom[i] != species)}
            comparison = matches(wanted, observed)
            mass_range = [float(min(masses[i] for i in observed)), float(max(masses[i] for i in observed))] if observed else None
            comparison.update({"anchor": int(anchor), "anchor_resname": str(u.atoms[anchor].resname),
                               "anchor_chain": str(u.atoms[anchor].chainID),
                               "expected_carbon_mass_open_interval": [11.9, 12.2],
                               "actual_carbon_mass_range": mass_range, "actual_names": dict(actual_names),
                               "chemistry_failures": chemistry_failures, **failures})
            comparison["pass"] &= (actual_names == Counter(expected) and not chemistry_failures
                                   and not any(failures.values()))
            molecules.append(comparison)
            seen |= identities
            expected_whole |= identities
            expected_hydro |= wanted
            if species in CERAMIDES:
                expected_ceramide |= {i for i in identities if masses[i] > 2}
                expected_tail |= wanted
        checks[f"{species} anchors and per-molecule carbon membership"] = {
            "expected_population": population[species], "actual_population": len(indices),
            "expected_carbon_names_per_molecule": sorted(expected), "molecules": molecules,
            "pass": len(indices) == population[species] and all(item["pass"] for item in molecules)}
    checks["whole lipid atom coverage"] = matches(expected_whole, atom_ids(whole))
    checks["hydrophobic atom coverage"] = matches(expected_hydro, hydro)
    moieties = {name: atom_ids(u.select_atoms(sel)) for name, sel in spec["moieties"].items()}
    combined = set.union(*moieties.values())
    overlap = sorted(i for i, n in Counter(i for group in moieties.values() for i in group).items() if n > 1)
    checks["ceramide moiety partition"] = matches(expected_ceramide, combined)
    checks["ceramide moiety partition"]["overlap_atom_indices"] = overlap
    checks["ceramide moiety partition"]["pass"] &= not overlap
    checks["ceramide tail atom identities"] = matches(expected_tail, moieties["ceramide_tail"])
    density = atom_ids(u.select_atoms(spec["density_acyl"]))
    checks["historical acyl-density and per-molecule ceramide coverage"] = matches(expected_tail, density & expected_ceramide)
    # The pinned TPR residue alias is CER160. Chain identifies the species.
    wrong_alias = atom_ids(u.select_atoms(spec["moieties"]["ceramide_tail"].replace("resname CER160", "resname CER1")))
    wrong = matches(expected_tail, wrong_alias)
    omitted = matches(expected_tail, expected_tail - {min(expected_tail)})
    checks["negative alias and omitted tail checks"] = {"pass": not wrong["pass"] and not omitted["pass"],
                                                        "CER1_instead_of_CER160": wrong, "removed_atom": omitted}
    return expected_whole


def audit(topology, system, output, *, approved=None, mapping=None):
    spec = json.loads((HERE / "topology-selectors.json").read_text())
    sentinel = output / "trajectory-not-staged.xtc"
    if sentinel.exists() or sentinel.is_symlink():
        raise ValueError(f"Topology-only sentinel already exists: {sentinel}")
    systems = {name: {"topology": str(topology.with_name(f"{name}-sdc4-step7_production.tpr")),
                      # Expected counts, zeros included: absence is asserted, never inferred from a selection.
                      "composition": dict(COMMON | EXTRA[name]),
                      "replicas": {"topology": {"trajectory": sentinel.name}}} for name in EXTRA}
    config = {"output": "topology-only-evidence",
              "systems": systems, "populations": spec["anchors"], "analyses": {"structure": {
                  "sasa": spec["sasa"], "sasa_burial": {"environment": {
                      "isolated": "structure.sasa.isolated", "environment": "structure.sasa.environment"}}}}}
    cfg_path = output / "topology-only.yaml"
    cfg_path.write_text(yaml.safe_dump(config, sort_keys=False))
    cfg = load_config(cfg_path, check_paths=False)
    u = mda.Universe(str(topology))
    names, resnames, chains, resids = u.atoms.names, u.atoms.resnames, u.atoms.chainIDs, u.atoms.resids
    masses, charges, resindices, bonds = u.atoms.masses, u.atoms.charges, u.atoms.resindices, u.bonds.indices
    checks = {}
    protein = u.select_atoms(spec["protein"])
    # Select the complete atoms of the independent pinned protein residue ranges.
    expected_protein = set()
    references = {}
    signatures = {}
    for chain, start, tm_start in (("PROA", 1, 150), ("PROB", 271, 420)):
        local = (chains == chain) & (resids >= start) & (resids < start + 198)
        protein_residues = set(resindices[local & (names == "CA")])
        expected = set(map(int, np.flatnonzero(np.isin(resindices, list(protein_residues)))))
        actual = atom_ids(protein[protein.chainIDs == chain])
        checks[f"{chain} protein identities"] = matches(expected, actual)
        expected_resids = list(range(start, start + 198))
        actual_resids = sorted(map(int, u.residues[sorted(protein_residues)].resids))
        checks[f"{chain} protein identities"].update(expected_resids=expected_resids, actual_resids=actual_resids)
        checks[f"{chain} protein identities"]["pass"] &= expected_resids == actual_resids
        tm = "A" if chain == "PROA" else "B"
        indices = np.flatnonzero(local & (names == "CA") & (resids >= tm_start) & (resids <= tm_start + 20))
        references[f"protein.{chain}"] = expected
        references[f"tm.{tm}"] = set(map(int, indices))
        checks[f"{chain} TM CA identities"] = matches(set(map(int, indices)), atom_ids(u.select_atoms(spec["tm"][tm])))
        checks[f"{chain} TM CA identities"]["pass"] &= len(indices) == 21
        expected_protein |= expected
        signatures[chain] = [(int(resids[i]) - start, str(resnames[i]), str(names[i])) for i in sorted(actual)]
    checks["protein protomer residue and atom-name correspondence"] = {
        "pass": signatures["PROA"] == signatures["PROB"], "expected": signatures["PROA"], "actual": signatures["PROB"]}
    hs = audit_glycans(u, spec, protein, bonds, masses, charges, resindices, checks)
    lipids = audit_lipids(u, cfg, spec, system, bonds, masses, checks)
    checks["cross-population disjoint ownership"] = disjoint_ownership(expected_protein, hs, lipids)
    _, bound = bind_measurement_selections(u, resolve_config(cfg), species_anchors=species_anchors(cfg, u))
    for key, measurement in bound.items():
        for item in measurement.selections:
            expected = expected_protein
            if key.run_id == "environment" and item.selection.id == "occluder":
                expected = expected_protein | hs | lipids
            checks[f"{key.estimator_id} {key.run_id} {item.selection.id}"] = matches(expected, set(map(int, item.atom_indices)))

    water_o = np.flatnonzero((resnames == "TIP3") & (np.abs(masses - 16) < .6) & (charges < 0))
    checks["water oxygen identities"] = matches(set(map(int, water_o)), atom_ids(u.select_atoms(spec["water"])))
    ow = np.zeros(len(u.atoms), bool)
    ow[water_o] = True
    water_links = np.concatenate((bonds[ow[bonds[:, 0]]], bonds[ow[bonds[:, 1]]][:, ::-1]))
    counts = np.bincount(water_links[:, 0], minlength=len(u.atoms))
    hydrogens = water_links[:, 1]
    water_failures = list(map(int, water_o[counts[water_o] != 2]))
    wrong_h = hydrogens[~((masses[hydrogens] > .5) & (masses[hydrogens] < 2) & (charges[hydrogens] > 0)
                          & (resindices[hydrogens] == resindices[water_links[:, 0]]))]
    checks["water bonded hydrogen chemistry"] = {"expected_neighbors": 2, "oxygen_count": len(water_o),
        "pass": not water_failures and not len(wrong_h), "oxygen_failures": water_failures,
        "hydrogen_failures": list(map(int, wrong_h))}
    for ion, mass, charge in (("K", 39.1, 1), ("Cl", 35.45, -1)):
        expected = set(map(int, np.flatnonzero((np.abs(masses-mass) < .6) & (np.abs(charges-charge) < .05))))
        actual = atom_ids(u.select_atoms(spec["ions"][ion]))
        checks[f"{ion} mass/charge identities"] = matches(expected, actual)
        bonded = sorted(actual & set(map(int, bonds[np.isin(bonds, list(actual)).any(axis=1)].ravel())))
        checks[f"{ion} mass/charge identities"].update(bonded_ions=bonded)
        checks[f"{ion} mass/charge identities"]["pass"] &= bool(actual) and not bonded
    result = {"system": system, "topology_sha256": file_digest(topology), "atoms": len(u.atoms), "checks": checks,
              "selectors": spec, "canonical_request_keys": [key.__dict__ for key in bound],
              "command": f"python -m scripts.qualification.topology_audit {topology} {system} {output}"}
    result["production_mapping_status"] = "awaiting owner-approved YAML and role expectations"
    if approved is not None:
        production = load_config(approved, check_paths=False)
        inputs = list(replicas(production, approved.resolve().parent, (system,)))
        for item in {replica.topology.resolve() for replica in inputs}:
            if file_digest(item) != result["topology_sha256"]:
                raise ValueError(f"{item}: production replica topology differs from the pinned topology")
        anchors, _ = topology_census(production, system, u, system)
        requests = resolve_config(production)
        _, production_bound = bind_measurement_selections(
            u, frame_requests(requests) + burial_requests(requests), species_anchors=anchors)
        references.update({"protein": expected_protein, "hs": hs, "whole_lipids": lipids,
                           "hydrophobic": atom_ids(u.select_atoms(spec["hydrophobic"])),
                           "density_acyl": atom_ids(u.select_atoms(spec["density_acyl"])),
                           "water_oxygen": set(map(int, water_o)),
                           "hs_hydration_oxygen": atom_ids(glycan_sugars(u, spec["glycan"])[1]),
                           "hs_anionic_oxygen": atom_ids(u.select_atoms(spec["anionic_oxygen"]))})
        references.update({f"ion.{name}": atom_ids(u.select_atoms(sel)) for name, sel in spec["ions"].items()})
        references.update({f"moiety.{name}": atom_ids(u.select_atoms(sel)) for name, sel in spec["moieties"].items()})
        production_checks = compare_bound_selections(production_bound, json.loads(mapping.read_text())[system],
                                                    references)
        checks.update({f"production {role}": check for role, check in production_checks.items()})
        result.update(production_mapping_status="compared", approved_yaml_sha256=file_digest(approved),
                      role_mapping_sha256=file_digest(mapping), production_replicas=[item.key for item in inputs])
    (output / "topology-audit.json").write_text(json.dumps(result, indent=2) + "\n")
    failed = [label for label, check in checks.items() if not check["pass"]]
    print(f"{system}: {len(checks) - len(failed)}/{len(checks)} checks passed")
    if failed:
        raise SystemExit("Topology gate failed: " + ", ".join(failed))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tpr", type=Path)
    parser.add_argument("system", choices=tuple(EXTRA))
    parser.add_argument("output", type=Path)
    parser.add_argument("--approved-production-yaml", type=Path)
    parser.add_argument("--role-mapping", type=Path)
    args = parser.parse_args()
    if (args.approved_production_yaml is None) != (args.role_mapping is None):
        parser.error("Production comparison requires both an approved YAML and role mapping")
    topology = args.tpr.resolve()
    pinned = {name: digest for digest, name in (line.split() for line in (HERE / "topology-pins.sha256").read_text().splitlines())}
    if (topology.name != f"{args.system}-sdc4-step7_production.tpr"
            or file_digest(topology) != pinned[topology.name]):
        parser.error("Only the checksum-pinned topology for this system may be read")
    args.output.mkdir(parents=True)
    audit(topology, args.system, args.output, approved=args.approved_production_yaml, mapping=args.role_mapping)


if __name__ == "__main__":
    main()
