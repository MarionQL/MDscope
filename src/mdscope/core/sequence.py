"""Residue identity: one-letter codes and chain labels.

Topology-only helpers shared by core selection logic and glycan discovery.
"""
from __future__ import annotations

from MDAnalysis.exceptions import NoDataError

AA3 = dict(zip(
    ["ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"],
    "ARNDCQEGHILKMFPSTWYV",
))
AA3.update({name: "H" for name in ("HSD", "HSE", "HSP", "HID", "HIE", "HIP")})


def chain_labels(atoms) -> tuple[str, ...]:
    """Each atom's nonblank chainID, then segid; unknown identity is explicit as ``"?"``.

    Reads whole attribute arrays of the ``AtomGroup`` rather than one
    ``Atom`` object per atom.
    """
    columns = []
    for attribute in ("chainIDs", "segids"):
        try:
            values = getattr(atoms, attribute)
        except (AttributeError, NoDataError):
            continue
        columns.append([str(value or "").strip() for value in values])
    if not columns:
        return ("?",) * len(atoms)
    return tuple(next((value for value in labels if value), "?") for labels in zip(*columns))


def sequence_chain_label(atoms):
    """The nonblank chainID, otherwise segment label, of the first atom of ``atoms``."""
    chain = chain_labels(atoms[:1])[0]
    if chain == "?":
        raise ValueError("Glycan chain labels require chainID or segid")
    return chain
