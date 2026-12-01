"""Lipid-tail naming presets, explicit overrides and topology preflight (issue #165).

Two materially different all-atom POPC naming conventions share one geometry:

* CHARMM36 (as in the SDC4 release TPRs): sn-1 C31..C316 on glycerol C3,
  sn-2 C21..C218 on glycerol C2.
* Maciejewski-Rog (MacRog, OPLS-AA based; sequential atom numbering), POPC
  names from NMRlipids BilayerData ``Molecules/membrane/POPC/
  mappingPOPCMaciejewskiRog1.yaml`` at commit 93ef01f: sn-1 C36 (carbonyl),
  C38..C52; sn-2 C15 (carbonyl), C17..C33; glycerol C34/C13/C12.

Every C-H bond of carbon ``p`` in a chain has a chain-specific known angle to
z, so the analytic -S_CH profile identifies both the position and sn chain."""
from __future__ import annotations
import MDAnalysis as mda
import numpy as np
import pandas as pd
import yaml
from MDAnalysis.coordinates.memory import MemoryReader
from mdscope.config import resolve_config
from mdscope.observables.membrane_order import _order_sites
from mdscope.pipeline.fused_membrane import FusedMembrane
from mdscope.pipeline.preflight import validate_selections


CHAIN_LENGTH = {"sn1": 16, "sn2": 18}  # palmitoyl, oleoyl


DOUBLE_BOND = {"sn2": (9, 10)}


MACROG_TAILS = {
    "sn1": {"carbon_names": ["C36"] + [f"C{36 + p}" for p in range(2, 17)],
            "positions": list(range(1, 17))},
    "sn2": {"carbon_names": ["C15"] + [f"C{15 + p}" for p in range(2, 19)],
            "positions": list(range(1, 19))},
}


# Four ectodomain and five GGIVG-containing TM residues per synthetic protomer.
# Lipid-order assertions still select only POPC atoms.
SDC4_DOMAINS = {
    "tm_chains": {
        "A": "protein and chainID A and resid 9:13 and name CA",
        "B": "protein and chainID B and resid 18:22 and name CA",
    },
    "ectodomains": {
        "A": "protein and chainID A and resid 5:8 and name CA",
        "B": "protein and chainID B and resid 14:17 and name CA",
    },
}


def _candidate_sites(universe, spec):
    return _order_sites(universe, spec)[0][0]


def _cos2(chain, position):
    return (0.05 if chain == "sn1" else 0.45) + 0.02 * position


def expected_minus_sch(chain):
    positions = np.arange(2, CHAIN_LENGTH[chain] + 1)
    return positions, -0.5 * (3 * np.array([_cos2(chain, p) for p in positions]) - 1)


def _names(convention, chain, position):
    """Carbon name and its hydrogen names for one acyl carbon."""
    n = CHAIN_LENGTH[chain]
    double = position in DOUBLE_BOND.get(chain, ())
    if convention == "charmm36":
        carbon = f"C{3 if chain == 'sn1' else 2}{position}"
        suffix = ("X", "Y", "Z") if chain == "sn1" else ("R", "S", "T")
        hydrogens = ([f"H{position}1"] if double
                     else [f"H{position}{suffix[0]}", f"H{position}{suffix[1]}"])
        if position == n:
            hydrogens.append(f"H{position}{suffix[2]}")
    else:
        number = (36 if chain == "sn1" else 15) + (position if position > 1 else 0)
        carbon = f"C{number}"
        hydrogens = [f"H{number}1"] if double else [f"H{number}1", f"H{number}2"]
        if position == n:
            hydrogens.append(f"H{number}3")
    return carbon, ([] if position == 1 else hydrogens)


def _glycerol(convention):
    """(sn3 carbon, sn2 carbon, sn1 carbon, phosphate O, P, ester O, carbonyl O per chain)."""
    if convention == "charmm36":
        return {"carbons": (("C1", ["HA", "HB"]), ("C2", ["HS"]), ("C3", ["HX", "HY"])),
                "OP": "O11", "P": "P", "sn2": ("O21", "O22"), "sn1": ("O31", "O32")}
    return {"carbons": (("C12", ["H121", "H122"]), ("C13", ["H131"]), ("C34", ["H341", "H342"])),
            "OP": "O11", "P": "P8", "sn2": ("O14", "O16"), "sn1": ("O35", "O37")}


class _Builder:
    def __init__(self):
        self.names, self.elements, self.resindex, self.xyz, self.bonds = [], [], [], [], []
        self.resnames, self.resids = [], []

    def residue(self, resname):
        self.resnames.append(resname)
        self.resids.append(len(self.resids) + 1)
        return len(self.resnames) - 1

    def atom(self, residue, name, element, xyz, bonded_to=None):
        self.names.append(name)
        self.elements.append(element)
        self.resindex.append(residue)
        self.xyz.append(xyz)
        index = len(self.names) - 1
        if bonded_to is not None:
            self.bonds.append((bonded_to, index))
        return index

    def universe(self, *, frames=5, bonds=True):
        u = mda.Universe.empty(len(self.names), n_residues=len(self.resnames),
                               atom_resindex=self.resindex, trajectory=True)
        u.add_TopologyAttr("names", self.names)
        u.add_TopologyAttr("elements", self.elements)
        u.add_TopologyAttr("types", self.elements)
        u.add_TopologyAttr("resnames", self.resnames)
        u.add_TopologyAttr("resids", self.resids)
        u.add_TopologyAttr("segids", ["MEMB"])
        u.add_TopologyAttr("chainIDs", ["M"] * len(self.names))
        if bonds:
            u.add_TopologyAttr("bonds", self.bonds)
        xyz = np.asarray(self.xyz, np.float32)
        u.load_new(np.repeat(xyz[None], frames, axis=0), format=MemoryReader,
                   dimensions=np.tile([60., 60., 100., 90., 90., 90.], (frames, 1)))
        return u


def _lipid(builder, convention, x, y, z_head, direction, *, hydrogens=True):
    names = _glycerol(convention)
    residue = builder.residue("POPC")
    p = builder.atom(residue, names["P"], "P", [x, y, z_head])
    op = builder.atom(residue, names["OP"], "O", [x, y, z_head + direction * 0.8], p)
    glycerol = []
    previous = op
    for k, (carbon, hs) in enumerate(names["carbons"]):
        c = builder.atom(residue, carbon, "C", [x - 1 + k, y + 1.5, z_head + direction * 1.5], previous)
        for j, h in enumerate(hs):
            if hydrogens:
                builder.atom(residue, h, "H", [x - 1 + k, y + 2.5 + j * 0.3, z_head + direction * 1.5], c)
        glycerol.append(c)
        previous = c
    for chain, offset, glycerol_carbon in (("sn1", -2.0, glycerol[2]), ("sn2", 2.0, glycerol[1])):
        ester, carbonyl = names[chain]
        o = builder.atom(residue, ester, "O", [x + offset, y, z_head + direction * 2.2], glycerol_carbon)
        previous = o
        for position in range(1, CHAIN_LENGTH[chain] + 1):
            carbon, hs = _names(convention, chain, position)
            centre = np.array([x + offset, y, z_head + direction * (2.5 + 1.25 * position)])
            c = builder.atom(residue, carbon, "C", centre, previous)
            if position == 1:
                builder.atom(residue, carbonyl, "O", centre + [0, 1.2, 0], c)
            cos = np.sqrt(_cos2(chain, position))
            sin = np.sqrt(1 - cos * cos)
            for phi, h in zip((0., np.pi, np.pi / 2), hs):
                if hydrogens:
                    vector = 1.09 * np.array([sin * np.cos(phi), sin * np.sin(phi), cos])
                    builder.atom(residue, h, "H", centre + vector, c)
            previous = c
    return residue


def bilayer(convention, *, hydrogens=True, extra=()):
    """Two lipids per leaflet; upper tails point down, lower tails point up."""
    builder = _Builder()
    for x, y, z, direction in ((10, 10, 70, -1), (30, 10, 70, -1),
                               (10, 40, 30, 1), (30, 40, 30, 1)):
        _lipid(builder, convention, x, y, z, direction, hydrogens=hydrogens)
    for add in extra:
        add(builder)
    return builder


def _psm(builder):
    """CHARMM36 sphingomyelin chains as in the SDC4 TPRs: C1S..C18S, C1F (amide
    carbonyl, no hydrogen)..C16F. Every C-H bond is perpendicular to z, so
    -S_CH = 0.5 at each mapped position."""
    residue = builder.residue("PSM")
    p = builder.atom(residue, "P", "P", [50, 25, 70])
    for prefix, count, x in (("S", 18, 48.), ("F", 16, 52.)):
        previous = p
        for k in range(1, count + 1):
            c = builder.atom(residue, f"C{k}{prefix}", "C", [x, 25, 68 - 1.25 * k], previous)
            if not (prefix == "F" and k == 1):
                builder.atom(residue, f"H{k}{prefix}", "H", [x + 1.09, 25, 68 - 1.25 * k], c)
            previous = c


def _cholesterol(builder):
    residue = builder.residue("CHL1")
    o = builder.atom(residue, "O3", "O", [50, 50, 30])
    c = builder.atom(residue, "C3", "C", [50, 50, 31.4], o)
    builder.atom(residue, "H3", "H", [50, 51, 31.4], c)


def _resolved(order, *, local_order=None):
    raw = {"systems": {"s": {"topology": "s.pdb", "replicates": [{"trajectory": "s.dcd"}]}},
           "analyses": {"membrane_order": {"enabled": True, **order}}}
    if local_order is not None:
        raw.setdefault("selections", {})["mechanisms"] = { **SDC4_DOMAINS, "lipid_contact_selection": "resname POPC",
            "lipid_anchors": {"POPC": "resname POPC and name P"},
            "local_order": local_order}
    if local_order is not None:
        raw["analyses"]["local_membrane"] = {"enabled": True}
    return resolve_config(raw)


def _run_order(universe, cfg, root):
    observer = FusedMembrane(universe, cfg, root, names=("membrane_order",))
    observer.prune_from(0)
    for frame, ts in enumerate(universe.trajectory):
        observer.update(ts, frame)
    observer.flush(0)
    observer.finalize()
    out = root / "profiles" / "membrane_order"
    profiles = {}
    for row in pd.read_parquet(out / "profile_index.parquet").itertuples(index=False):
        with np.load(out / row.file) as data:
            profiles[row.profile] = (data["positions"], data["values"])
    return profiles, pd.read_parquet(out / "site_mapping.parquet")


def _validated(tmp_path, builder, raw_order, *, local_order=None):
    if local_order is not None:
        convention = "macrog" if "P8" in builder.names else "charmm36"
        for x, y, z, direction in ((10, 25, 70, -1), (30, 25, 70, -1), (10, 55, 30, 1), (30, 55, 30, 1)):
            _lipid(builder, convention, x, y, z, direction)
        for x in (0., 10.):
            for position, name in enumerate(
                ("ALA",) * 4 + ("GLY", "GLY", "ILE", "VAL", "GLY")
            ):
                residue = builder.residue(name)
                builder.atom(residue, "CA", "C", [x, 0., 40. - position])
    u = builder.universe(frames=1)
    if local_order is not None:
        u.atoms[-18:].chainIDs = ["A"] * 9 + ["B"] * 9
    topology = tmp_path / "bilayer.pdb"
    with mda.Writer(str(topology), n_atoms=len(u.atoms), bonds="all") as writer:
        writer.write(u.atoms)
    analyses = {name: {"enabled": False} for name in (
        "alignment", "rmsd", "rmsf", "radius_of_gyration", "dssp", "salt_bridges", "lifetimes")}
    analyses["membrane_order"] = {"enabled": True, **raw_order}
    if local_order is not None:
        local_definitions = { **SDC4_DOMAINS, "require_motifs": False, "require_gxxxg": True,
            "motif_selection": "name CA",
            "lipid_contact_selection": "resname POPC",
            "lipid_anchors": {"POPC": "resname POPC and name P P8"}, "local_order": local_order}
    raw = {"systems": {"s": {"topology": topology.name,
                             "replicates": [{"trajectory": topology.name}]}},
           "selections": {"protein": "protein" if local_order is not None else "resname POPC"},
           "analyses": analyses}
    if local_order is not None:
        raw["selections"]["mechanisms"] = local_definitions
        for chain in ("A", "B"):
            local_definitions["tm_chains"][chain] = f"chainID {chain} and name CA and not resname ALA"
            local_definitions["ectodomains"][chain] = f"chainID {chain} and name CA and resname ALA"
        analyses["local_membrane"] = {"enabled": True}
    path = tmp_path / "analysis.yaml"
    path.write_text(yaml.safe_dump(raw))
    cfg = resolve_config(raw, base=tmp_path)
    lines = []
    counts = validate_selections(cfg, tmp_path, emit=lines.append)
    return cfg, path, counts, "\n".join(lines)
