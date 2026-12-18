"""Full DSSP assignments and explicit residue-frame support."""

import json
from pathlib import Path
import string
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from ...contracts.measurements import DSSP_STATES
from ...contracts.outputs import EvidenceBatch, ObservationState
from ...core.dssp_backend import mkdssp_backend
from ...core.molecules import residue_keys
from ...core.periodic import PeriodicCell, SelectionImage

_EMITTED = {" ": "C", **{code: code for code in "HBEGITSP"}}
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
        code = _EMITTED.get(line[16])
        if key not in identities or key in rows or code is None or line[10].strip():
            raise ValueError(f"Unknown or repeated DSSP residue/state {key}: {line[16]!r}")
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
        self.executable, actual = mkdssp_backend()
        expected = json.loads(dict(request.criterion_values)["backend_version"])
        if actual != expected:
            raise ValueError(f"DSSP backend version differs from the configured receipt {expected}")
        atoms = bound.selections[0].atom_indices
        residues = table.residue_index[atoms]
        keys = residue_keys(table, residues)
        groups, complete = [], []
        for residue in np.unique(residues):
            indices = atoms[residues == residue]
            first = indices[0]
            chain = str(table.chain_id[first])
            groups.append((chain, keys[int(residue)]))
            sites = [indices[table.atom_name[indices] == name] for name in _BACKBONE]
            if all(len(match) == 1 for match in sites):
                name = str(table.residue_name[first]).upper()
                if len(name) != 3 or not name.isalpha():
                    raise ValueError("DSSP needs explicit amino-acid residue names")
                complete.append((len(groups) - 1, chain, int(residue), name, np.concatenate(sites)))
        self.groups, self.complete = tuple(groups), complete
        if len(complete) * 4 > 99999:
            raise ValueError("DSSP PDB atom-index limit exceeded")
        # A backbone segment is a run of residues joined by topology peptide
        # bonds, C of one residue to N of the next; a chain break, a gap or an
        # unbonded neighbour starts a new segment. Within a residue N-CA, CA-C
        # and C-O are bonded. Segments, and so chains, are placed relative to
        # each other by the shared reconstruction policy before mkdssp sees any
        # coordinates.
        if len(complete) > 1 and not len(table.bonds):
            raise ValueError("DSSP needs topology bonds to join backbone segments")
        peptide = {(int(a), int(b)) for a, b in table.bonds}
        self.segment = np.zeros(len(complete), dtype=np.int64)
        bonds = []
        for index, (_, chain, _, _, sites) in enumerate(complete):
            base = 4 * index
            bonds += [(base, base + 1), (base + 1, base + 2), (base + 2, base + 3)]
            if index:
                link = complete[index - 1][4][2], sites[0]
                joined = complete[index - 1][1] == chain and (min(link), max(link)) in peptide
                self.segment[index] = self.segment[index - 1] + (not joined)
                if joined:
                    bonds.append((base - 2, base))
        if complete and self.segment[-1] >= len(_CHAINS):
            raise ValueError("DSSP PDB chain-index limit exceeded")
        self.sites = np.concatenate([item[4] for item in complete]) if complete else np.empty(0, np.int64)
        self.image = SelectionImage(bonds, np.arange(len(self.sites)), len(self.sites))
        self.rows = []
        # A retained {group: code} dictionary per frame and its flushed arrays (#411).
        self.frame_bytes = 128 + 112 * len(self.groups)

    def update(self, frame):
        """Retain full assignments and missingness for every selected residue."""
        row = {}
        if frame.valid and self.complete:
            points = frame.positions[self.sites].astype(float)
            try:
                if frame.box is not None:
                    points = self.image.place(PeriodicCell(frame.box), points)
            except (ValueError, np.linalg.LinAlgError):
                points = None
            if points is None:
                self.rows.append(row)
                return
            # Assignments are translation invariant. A whole-Å translation to the origin keeps every stored image,
            # however far unwrapped, inside the file format's fixed-width coordinate fields without changing any
            # written decimal.
            points = points - np.floor(points.min(axis=0))
            lines, identities = self._pdb(points)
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

    def _pdb(self, points):
        lines = ["HEADER    MDSCOPE DSSP BACKBONE"]
        identities = {}
        residue_id = 0
        for index, (row, _, _, name, _) in enumerate(self.complete):
            if index and self.segment[index] != self.segment[index - 1]:
                lines.append("TER")
                residue_id = 0
            residue_id += 1
            if residue_id > 9999:
                raise ValueError("DSSP PDB residue-index limit exceeded")
            chain_id = _CHAINS[self.segment[index]]
            identities[chain_id, residue_id] = row
            for offset, site in enumerate(_BACKBONE):
                x, y, z = points[4 * index + offset]
                lines.append(f"ATOM  {4 * index + offset + 1:5d} {site:>4} {name} {chain_id}{residue_id:4d}    "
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
