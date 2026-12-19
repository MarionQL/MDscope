"""A synthetic 2 x 2 bilayer of point lipids under a fluctuating NPT cell, written as real files.

Four systems (two factors, three replicas each) mirror the displacement design of
``studies/syndecan4/membrane.yaml``. Every lipid is a bonded headgroup–tail pair
whose lateral motion is known: a harmonic cage (Ornstein–Uhlenbeck, standard
deviation ``CAGE_A`` per axis, relaxation ``CAGE_PS``) on top of free diffusion
with coefficient ``D`` (nm²/ns), plus a bilayer-wide random walk that only the
laboratory frame sees. The two-dimensional MSD is therefore

    MSD(t) = 4 D t + 4 CAGE_A² (1 − exp(−t / CAGE_PS))     (membrane frame)

which is subdiffusive (local α < 1) for t ≲ several CAGE_PS and Fickian beyond.
The cell fluctuates semi-isotropically about 60 Å; each stored frame is the
previous one rescaled affinely, moved, and wrapped into its own primary cell, as a
barostat-coupled engine writes it. Nothing here is a production selection.
"""
from pathlib import Path

import MDAnalysis as mda
import numpy as np

SPECIES = ("POPC", "PSM", "CHL1", "GLYCO")
PER_LEAFLET = {"POPC": 30, "PSM": 10, "CHL1": 12, "GLYCO": 8}
D0 = {"POPC": .012, "PSM": .008, "CHL1": .015, "GM1a": .005, "CER160": .009}  # nm²/ns
# Factor on every species' D: Syndecan-4 slows lipids, glycolipids slow them, and together a little more.
SYSTEMS = {"sdc4_gl": (.85 * .9 * .95, "GM1a"), "sdc4_nogl": (.85, "CER160"),
           "membrane_gl": (.9, "GM1a"), "membrane_nogl": (1., "CER160")}
REPLICA_SPREAD = .05
CAGE_A, CAGE_PS = 2.5, 4000.
DRIFT = .02  # nm²/ns of the whole bilayer, laboratory frame only
LATERAL, NORMAL, HALF = 60., 100., 19.

CONFIG = """
output: results
systems:
{systems}
frames: {{unit: ns, start: {start_ns}, stride: {stride_ns}}}
leaflet_cohort: {{frame: 0, axis: z}}
populations:
  POPC: resname POPC and name P
  PSM: resname PSM and name P
  CHL1: resname CHL1 and name O3
  GM1a: resname GM1 and name NF
  CER160: resname CER and name NF
selections:
  lipid_markers: name P O3 NF
analyses:
  displacement:
    defaults: {{anchors: "@lipid_markers", axis: z}}
    multi_origin_msd:
      leaflet_laboratory: {{grouping: leaflet, reference_frame: laboratory}}
      leaflet_membrane: {{grouping: leaflet, reference_frame: membrane}}
      species_laboratory: {{grouping: molecular_type, reference_frame: laboratory}}
      species_membrane: {{grouping: molecular_type, reference_frame: membrane}}
    single_origin_msd:
      leaflet_membrane: {{grouping: leaflet, reference_frame: membrane}}
statistics:
  seed: 2026
  contrasts:
    syndecan4_with_gl: [membrane_gl, sdc4_gl]
    syndecan4_without_gl: [membrane_nogl, sdc4_nogl]
    glycolipids_with_syndecan4: [sdc4_nogl, sdc4_gl]
    glycolipids_without_protein: [membrane_nogl, membrane_gl]
publication:
  study_label: Synthetic NPT bilayer (known diffusion)
  systems: [sdc4_gl, sdc4_nogl, membrane_gl, membrane_nogl]
  formats: [png]
"""
SYSTEM = """  {name}:
    label: {label}
    color: "{color}"
    topology: {name}.pdb
    composition: {{{glyco}: {count}, {absent}: 0}}
    replicas:
{replicas}"""
LABELS = {"sdc4_gl": ("Syndecan-4 + GL", "#006971"), "sdc4_nogl": ("Syndecan-4 − GL (ceramide)", "#AA4B26"),
          "membrane_gl": ("Membrane + GL", "#3E9CA6"), "membrane_nogl": ("Membrane − GL (ceramide)", "#D0703F")}
ANCHOR = {"POPC": "P", "PSM": "P", "CHL1": "O3", "GM1a": "NF", "CER160": "NF"}
RESNAME = {"GM1a": "GM1", "CER160": "CER"}  # PDB keeps four characters


def true_msd(lag_ps, d_nm2_ns):
    """The membrane-frame lateral MSD (Å²) of a lipid with free coefficient ``d_nm2_ns``."""
    lag_ps = np.asarray(lag_ps, dtype=float)
    return 4 * .1 * d_nm2_ns * lag_ps + 4 * CAGE_A ** 2 * (1 - np.exp(-lag_ps / CAGE_PS))


def system_d(system, species):
    """The configured free D (nm²/ns) of one species in one system, before replica variation."""
    factor, glyco = SYSTEMS[system]
    return D0[glyco if species == "GLYCO" else species] * factor


def _lipids(glyco):
    names = [glyco if species == "GLYCO" else species for species in SPECIES]
    return [(name, leaflet) for leaflet in (0, 1) for name, species in zip(names, SPECIES, strict=True)
            for _ in range(PER_LEAFLET[species])]


def _topology(path, lipids, rng):
    n = len(lipids)
    universe = mda.Universe.empty(2 * n, n_residues=n, atom_resindex=np.repeat(np.arange(n), 2), trajectory=True)
    universe.add_TopologyAttr("names", [atom for name, _ in lipids for atom in (ANCHOR[name], "C1")])
    universe.add_TopologyAttr("resnames", [RESNAME.get(name, name) for name, _ in lipids])
    universe.add_TopologyAttr("resids", np.arange(1, n + 1))
    universe.add_TopologyAttr("chainIDs", ["M"] * 2 * n)
    universe.add_TopologyAttr("bonds", [(2 * i, 2 * i + 1) for i in range(n)])
    xy = rng.uniform(0, LATERAL, (n, 2))
    return universe, xy


def _cells(frames, rng):
    """Semi-isotropic cells: a smooth relative fluctuation of about 0.5 % in the plane, compensated along z."""
    noise = np.zeros(frames)
    for i in range(1, frames):
        noise[i] = .97 * noise[i - 1] + rng.normal(0, .005 * np.sqrt(1 - .97 ** 2))
    lateral = LATERAL * (1 + noise)
    return np.c_[lateral, lateral, NORMAL * (LATERAL / lateral) ** 2, np.full((frames, 3), 90.)]


def _increments(frames, d, dt_ps, rng):
    """Lateral moves (Å) per stored interval: free diffusion plus the exact OU cage increment."""
    n = len(d)
    free = rng.normal(0, 1, (frames, n, 2)) * np.sqrt(2 * .1 * d * dt_ps)[None, :, None]
    decay = np.exp(-dt_ps / CAGE_PS)
    cage = np.zeros((frames, n, 2))
    cage[0] = rng.normal(0, CAGE_A, (n, 2))
    kicks = rng.normal(0, CAGE_A * np.sqrt(1 - decay ** 2), (frames, n, 2))
    for i in range(1, frames):
        cage[i] = decay * cage[i - 1] + kicks[i]
    drift = np.cumsum(rng.normal(0, np.sqrt(2 * .1 * DRIFT * dt_ps), (frames, 1, 2)), axis=0)
    moves = free + np.diff(cage, axis=0, prepend=cage[:1]) + np.diff(drift, axis=0, prepend=drift[:1])
    moves[0] = 0.
    return moves


def _frames(xy, leaflets, moves, cells, rng):
    """Stored positions: rescale the previous frame with the cell, add the move, wrap into the new cell."""
    n = len(xy)
    lateral = xy.copy()
    out = np.empty((len(cells), 2 * n, 3), dtype=np.float32)
    z0 = np.where(leaflets, HALF, -HALF)
    for i, cell in enumerate(cells):
        if i:
            lateral = lateral * (cell[0] / cells[i - 1][0]) + moves[i]
        lateral %= cell[0]
        z = cell[2] / 2 + z0 * cell[2] / NORMAL + rng.normal(0, .5, n)
        out[i, 0::2] = np.c_[lateral, z]
        out[i, 1::2] = np.c_[lateral, z - np.sign(z0) * 8.]
    return out


def write_study(root, *, frames=4000, dt_ps=100., start_ns=20, stride_ns=1, seed=0):
    """Write topologies, trajectories and ``study.yaml``; returns the configuration path."""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    blocks = []
    for name, (_, glyco) in SYSTEMS.items():
        lipids = _lipids(glyco)
        universe, xy = _topology(root / f"{name}.pdb", lipids, rng)
        species = np.array([next(s for s in SPECIES if s == lipid or s == "GLYCO" and lipid == glyco)
                            for lipid, _ in lipids])
        leaflets = np.array([leaflet for _, leaflet in lipids], bool)
        base = np.array([system_d(name, s) for s in species])
        for replica in (1, 2, 3):
            d = base * np.exp(rng.normal(0, REPLICA_SPREAD))
            cells = _cells(frames, rng)
            xyz = _frames(xy, leaflets, _increments(frames, d, dt_ps, rng), cells, rng)
            if replica == 1:
                universe.atoms.positions = xyz[0]
                universe.dimensions = cells[0]
                universe.atoms.write(root / f"{name}.pdb", bonds="all")
                topology = mda.Universe(root / f"{name}.pdb")
            with mda.Writer(str(root / f"{name}_r{replica}.xtc"), topology.atoms.n_atoms) as writer:
                for index, positions in enumerate(xyz):
                    topology.atoms.positions = positions
                    topology.dimensions = cells[index]
                    topology.trajectory.ts.time = dt_ps * index
                    writer.write(topology.atoms)
        label, color = LABELS[name]
        replicas = "\n".join(f"      r{r}: {{trajectory: {name}_r{r}.xtc}}" for r in (1, 2, 3))
        blocks.append(SYSTEM.format(name=name, label=label, color=color, glyco=glyco,
                                    count=2 * PER_LEAFLET["GLYCO"],
                                    absent="CER160" if glyco == "GM1a" else "GM1a", replicas=replicas))
    path = root / "study.yaml"
    path.write_text(CONFIG.format(systems="\n".join(blocks), start_ns=start_ns, stride_ns=stride_ns))
    return path
