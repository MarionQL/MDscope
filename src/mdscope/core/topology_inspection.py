"""Explicit topology metadata inspection; never opens a trajectory or infers chemistry."""
from pathlib import Path


def _topology_path(spec, base):
    path = Path(spec.get('topology') or '')
    return (path if path.is_absolute() else Path(base).resolve() / path).resolve()


def inspect_topologies(systems, base):
    """Read identifiers and counts from each explicitly requested topology, without trajectories."""
    metadata = {}
    for system_id, spec in systems.items():
        path = _topology_path(spec, base)
        try:
            from MDAnalysis import Universe
            universe = Universe(str(path))
            atoms = universe.atoms
            identifiers = {}
            for key, attribute in (("SegIDs", "segids"), ("Chain IDs", "chainIDs"),
                                   ("Residue names", "resnames")):
                try:
                    values = getattr(atoms, attribute)
                    identifiers[key] = sorted({str(v).strip() for v in values if str(v).strip()})
                except (AttributeError, KeyError):
                    identifiers[key] = []
            metadata[system_id] = {
                "atoms": len(atoms),
                "residues": len(universe.residues),
                "segments": len(universe.segments),
                "identifiers": identifiers,
                "path": str(path),
            }
        except (OSError, ValueError, TypeError, AttributeError) as exc:
            metadata[system_id] = {"error": f"Could not read {path}: {exc}"}
    return metadata

