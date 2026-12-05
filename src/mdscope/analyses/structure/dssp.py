"""Full DSSP assignments and explicit residue-frame support."""

import json
from pathlib import Path
import shutil
import string
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from ...contracts.outputs import EvidenceBatch, ObservationState
from ...core.periodic import PeriodicCell

DSSP_STATES = "CHBEGITSP"
_BACKBONE = ("N", "CA", "C", "O")
_CHAINS = string.ascii_uppercase + string.ascii_lowercase + string.digits


def parse_assignments(lines, identities):
    """Map classic DSSP rows by exact chain and residue to local output sites."""
    rows = {}
    started = False
    for line in lines:
        if not started:
            started = line.lstrip().startswith("#  RESIDUE")
            continue
        if len(line) < 17 or line[13] == "!":
            continue
        key = (line[11], int(line[5:10]))
        code = line[16].strip() or "C"
        if key not in identities or key in rows or code not in DSSP_STATES or line[10].strip():
            raise ValueError(f"Unknown or repeated DSSP residue/state {key}: {code}")
        rows[key] = DSSP_STATES.index(code)
    if not started:
        raise ValueError("DSSP output has no residue table")
    return {identities[key]: code for key, code in rows.items()}


def dssp_fractions(codes, observed, groups):
    """Reduce complete saved codes over assigned frames for configured states."""
    if not groups or any(not states or set(states) - set(DSSP_STATES) for states in groups.values()):
        raise ValueError("DSSP groups must name valid full assignment states")
    denominator = np.count_nonzero(observed, axis=0)
    return {name: np.divide(np.sum(observed & np.isin(codes, [DSSP_STATES.index(s) for s in states]), axis=0),
                            denominator, where=denominator > 0,
                            out=np.full(denominator.shape, np.nan))
            for name, states in groups.items()}


class DSSP:
    """Invoke a fixed full-state mkdssp backend for complete backbone sites."""

    coordinate_role = "source"

    def __init__(self, request, binding, bound, table):
        self.keys = (request.key,)
        self.binding = binding
        self.executable = shutil.which("mkdssp")
        if self.executable is None:
            raise ValueError("Full DSSP requires mkdssp on PATH")
        expected = json.loads(dict(request.criterion_values)["backend_version"])
        actual = subprocess.run([self.executable, "--version"], check=True, capture_output=True,
                                text=True, timeout=10).stdout.split()[-1]
        if actual != expected:
            raise ValueError(f"DSSP backend version differs from the configured receipt {expected}")
        atoms = bound.selections[0].atom_indices
        residues = table.residue_index[atoms]
        groups, complete = [], []
        for residue in np.unique(residues):
            indices = atoms[residues == residue]
            first = indices[0]
            chain = str(table.chain_id[first]) or "_"
            groups.append((chain, str(residue)))
            sites = [indices[table.atom_name[indices] == name] for name in _BACKBONE]
            if all(len(match) == 1 for match in sites):
                name = str(table.residue_name[first]).upper()
                if len(name) != 3 or not name.isalpha():
                    raise ValueError("DSSP needs explicit amino-acid residue names")
                complete.append((len(groups) - 1, chain, int(residue), name, np.concatenate(sites)))
        self.groups, self.complete = tuple(groups), complete
        if len(complete) * 4 > 99999:
            raise ValueError("DSSP PDB atom-index limit exceeded")
        self.rows = []

    def update(self, frame):
        """Retain full assignments and missingness for every selected residue."""
        row = {}
        if frame.valid and self.complete:
            try:
                cell = PeriodicCell(frame.box) if frame.box is not None else None
            except (ValueError, np.linalg.LinAlgError):
                self.rows.append(row)
                return
            lines, identities = self._pdb(frame.positions, cell)
            with TemporaryDirectory(prefix="mdscope-dssp-") as directory:
                source = Path(directory) / "frame.pdb"
                result = Path(directory) / "frame.dssp"
                source.write_text("\n".join(lines) + "\n", encoding="utf-8")
                completed = subprocess.run([self.executable, "--output-format", "dssp", str(source), str(result)],
                                           capture_output=True, text=True, timeout=60)
                if completed.returncode:
                    raise ValueError(f"mkdssp failed on source frame {frame.source_index}: {completed.stderr[-600:]}")
                with result.open() as handle:
                    row = parse_assignments(handle, identities)
        self.rows.append(row)

    def _pdb(self, positions, cell):
        lines = ["HEADER    MDSCOPE DSSP BACKBONE"]
        identities = {}
        atom_id = residue_id = 0
        segment = -1
        previous_chain, previous_residue, previous_ca = None, -2, None
        for row, chain, residue, name, sites in self.complete:
            if chain != previous_chain or residue != previous_residue + 1:
                if segment >= 0:
                    lines.append("TER")
                segment += 1
                if segment >= len(_CHAINS):
                    raise ValueError("DSSP PDB chain-index limit exceeded")
                residue_id = 0
                previous_ca = None
            residue_id += 1
            if residue_id > 9999:
                raise ValueError("DSSP PDB residue-index limit exceeded")
            chain_id = _CHAINS[segment]
            identities[chain_id, residue_id] = row
            points = positions[sites].astype(float)
            if cell is not None:
                anchor = points[1] if previous_ca is None else previous_ca + cell.minimum_image(points[1] - previous_ca)
                points = anchor + cell.minimum_image(points - points[1])
            previous_chain, previous_residue, previous_ca = chain, residue, points[1]
            for site, (x, y, z) in zip(_BACKBONE, points):
                atom_id += 1
                lines.append(f"ATOM  {atom_id:5d} {site:>4} {name} {chain_id}{residue_id:4d}    "
                             f"{x:8.3f}{y:8.3f}{z:8.3f}{1:6.2f}{0:6.2f}          {site[0]:>2}")
        return lines + ["TER", "END"], identities

    def flush(self, grid):
        values = np.zeros((len(self.rows), len(self.groups)), dtype=np.uint8)
        observed = np.zeros(values.shape, dtype=bool)
        for i, assignments in enumerate(self.rows):
            for group, code in assignments.items():
                values[i, group], observed[i, group] = code, True
        self.rows.clear()
        states = np.where(observed, ObservationState.OBSERVED, ObservationState.MISSING_OBSERVATION)
        return (EvidenceBatch(self.binding, grid, "residue_state", "DSSP code",
                              self.groups, values, states.astype(np.uint8), observed),)
