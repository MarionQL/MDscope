"""Tests for sdc4 support."""
import MDAnalysis as mda
import numpy as np
from MDAnalysis.coordinates.memory import MemoryReader
from mdscope.mechanisms.fused import (FusedMechanisms)


def _synthetic():
    names, resnames, resids, chainids, resindices, coords = [], [], [], [], [], []
    def residue(name, resid, chain, atoms):
        ix = len(resnames)
        resnames.append(name)
        resids.append(resid)
        for atom, xyz in atoms:
            names.append(atom)
            chainids.append(chain)
            resindices.append(ix)
            coords.append(xyz)
    for chain, x in (("PROA", 0.), ("PROB", 8.)):
        for i, aa in enumerate(("ASN", "ALA", "ILE", "PRO", "ALA",
                                "GLY", "GLY", "ILE", "VAL", "GLY", "ALA", "ALA"), 1):
            z = 39. - 4*i if i <= 5 else 12. - 4*(i-6)
            residue(aa, i, chain, [("CA", [x, 0., z])])
    # 20 single-residue lipid anchors, balanced between upper/lower.
    for i in range(20):
        lipid = ("POPC", "GM1a", "BGAL", "CHL1")[i % 4]
        atom = "P" if lipid == "POPC" else "O3" if lipid == "CHL1" else "NF"
        x = ((i % 5)-2)*9.
        y = ((i // 5) % 2)*12. - 6.
        z = 17. if i < 10 else -17.
        residue(lipid, i+1, lipid, [(atom, [x, y, z])])
    for chain, x in (("HS_A", 0.), ("HS_B", 8.)):
        residue("AGLCNA", 1, chain, [("C1", [x, 1., 26.])])
        residue("AIDOA", 2, chain, [("C1", [x, 1., 31.])])
    for i in range(6):
        residue("TIP3", i+1, "SOL", [("OH2", [i*3., 1., 30.])])
    residue("SOD", 1, "ION", [("SOD", [1., 1., 29.])])
    u = mda.Universe.empty(
        len(names), n_residues=len(resnames),
        atom_resindex=resindices, trajectory=True,
    )
    u.add_TopologyAttr("names", names)
    u.add_TopologyAttr("resnames", resnames)
    u.add_TopologyAttr("resids", resids)
    u.add_TopologyAttr("chainIDs", chainids)
    initial = np.asarray(coords, np.float32)
    frames = np.stack([initial.copy() for _ in range(4)])
    for i in range(4):
        frames[i, :24, 1] += .1 * i
        frames[i, -7:, 1] += .05 * i
    u.load_new(frames, format=MemoryReader,
               dimensions=np.tile([100., 100., 100., 90., 90., 90.], (4, 1)))
    u.add_TopologyAttr("bonds", [])
    return u


def _cfg():
    return {'selections': {'protein': 'protein',
                    'mechanisms': {'axis': 'z',
                                   'tm_chains': {'A': 'protein and chainID PROA and resid 6:12 and name CA',
                                                 'B': 'protein and chainID PROB and resid 6:12 and name CA'},
                                   'ectodomains': {'A': 'protein and chainID PROA and resid 1:5 and name CA',
                                                   'B': 'protein and chainID PROB and resid 1:5 and name '
                                                        'CA'},
                                   'hs_chains': {'A1': 'chainID HS_A', 'B1': 'chainID HS_B'},
                                   'hs_attachment_sites': {'A1': 'chainID PROA and resid 4 and name CA',
                                                           'B1': 'chainID PROB and resid 4 and name CA'},
                                   'lipid_anchors': {'POPC': 'resname POPC and name P',
                                                     'GM1a': 'resname GM1a and name NF',
                                                     'BGAL': 'resname BGAL and name NF',
                                                     'CHL1': 'resname CHL1 and name O3'},
                                   'lipid_contact_selection': 'resname POPC GM1a BGAL CHL1',
                                   'surface_anchor_species': ['POPC', 'GM1a', 'BGAL', 'CHL1'],
                                   'water_oxygen_selection': 'resname TIP3 and name OH2',
                                   'ion_selections': {'Na': 'resname SOD'},
                                   'motif_selection': 'protein and name CA',
                                   'motifs': {'NxIP': 'N.IP'},
                                   'require_motifs': True,
                                   'require_gxxxg': True,
                                   'local_order': {'enabled': False},
                                   'local_radius_A': 30.0,
                                   'local_min_lipids': 8,
                                   'map_extent_A': 35.0,
                                   'map_bin_A': 5.0,
                                   'contact_cutoff_A': 5.0,
                                   'hydration_cutoff_A': 3.5,
                                   'ion_cutoff_A': 4.0,
                                   'helix_motif_pattern': 'GGIVG',
                                   'motif_roles': {'proline_geometry': 'proline_hydrophobic',
                                                   'acidic_sasa': 'acidic_patch',
                                                   'reference': 'NxIP'},
                                   'proline_positions': [3, 6]}},
     'trajectory': {'start': 0, 'stop': 4, 'stride': 1, 'chunk_frames': 2},
     'time': {'dt_ps': 10.0, 'origin_ps': 0.0},
     'analyses': {'helix_geometry': {'enabled': True},
                  'protein_interface': {'enabled': True},
                  'glycan_conformation': {'enabled': True},
                  'residue_environment': {'enabled': False},
                  'motif_environment': {'enabled': True},
                  'local_membrane': {'enabled': True},
                  'molecular_contacts': {'enabled': False},
                  'molecular_distributions': {'enabled': True}}}


def _run(out, resume=False, lipid=False, occlusion=False):
    u, cfg = _synthetic(), _cfg()
    cfg["analyses"]["residue_environment"]["enabled"] = occlusion
    if lipid:
        u.add_TopologyAttr("bonds", [])
        cfg["analyses"]["molecular_contacts"]["enabled"] = True
    obs = FusedMechanisms(u, cfg, out)
    if resume:
        for i in range(3):
            obs.update(u.trajectory[i], i)
            if i == 1:
                obs.flush(0)
        obs.flush(1)
        u, cfg = _synthetic(), _cfg()
        cfg["analyses"]["residue_environment"]["enabled"] = occlusion
        if lipid:
            u.add_TopologyAttr("bonds", [])
            cfg["analyses"]["molecular_contacts"]["enabled"] = True
        obs = FusedMechanisms(u, cfg, out)
        obs.prune_from(1)
        start, part = 2, 1
    else:
        obs.prune_from(0)
        start, part = 0, 0
    for i in range(start, 4):
        obs.update(u.trajectory[i], i)
        if (i+1) % 2 == 0:
            obs.flush(part)
            part += 1
    obs.finalize()
    return cfg
