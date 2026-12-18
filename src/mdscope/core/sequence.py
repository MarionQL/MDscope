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


def chain_label(atom) -> str:
    """Nonblank atom chainID, then segid; unknown identity is explicit."""
    for attribute in ("chainID", "segid"):
        try:
            value = str(getattr(atom, attribute, "") or "").strip()
        except NoDataError:
            continue
        if value:
            return value
    return "?"


def sequence_chain_label(atom):
    """Use a nonblank chainID, otherwise a nonblank segment label."""
    chain = chain_label(atom)
    if chain == "?":
        raise ValueError("Glycan chain labels require chainID or segid")
    return chain
