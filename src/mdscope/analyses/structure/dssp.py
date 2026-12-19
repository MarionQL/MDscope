"""Full DSSP assignments and explicit residue-frame support."""

from collections import deque
import json
import os
from pathlib import Path
import shutil
import string
import subprocess
from tempfile import mkdtemp
import weakref

import numpy as np

from ...contracts.measurements import DSSP_STATES
from ...contracts.outputs import EvidenceBatch, ObservationState
from ...core.dssp_backend import mkdssp_backend
from ...core.molecules import residue_keys
from ...core.periodic import PeriodicCell, SelectionImage

_EMITTED = {" ": "C", **{code: code for code in "HBEGITSP"}}
_BACKBONE = ("N", "CA", "C", "O")
_CHAINS = string.ascii_uppercase + string.ascii_lowercase + string.digits


def _concurrent_calls():
    """mkdssp calls kept in flight: one fewer than the CPUs this process may run on, at least one, at most four.

    Each call is an independent process whose cost is mostly its fixed start
    (about 80 ms, 13 MiB, for mkdssp 4.2), so overlapping calls with the
    stream uses the allocated CPUs (``sched_getaffinity`` follows a
    scheduler's CPU binding) without changing any assignment.
    """
    try:
        cpus = len(os.sched_getaffinity(0))
    except AttributeError:
        cpus = os.cpu_count() or 1
    return max(1, min(4, cpus - 1))


def _abandon(pending):
    # Calls still running when an observer is discarded (an interrupted stream) are stopped and removed.
    for _, process, directory, _, _ in pending:
        process.kill()
        process.wait()
        shutil.rmtree(directory, ignore_errors=True)
    pending.clear()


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
        # Calls in flight: (row, process, directory, identities, source frame), oldest first.
        self.pending, self.limit = deque(), _concurrent_calls()
        weakref.finalize(self, _abandon, self.pending)

    def update(self, frame):
        """Retain full assignments and missingness for every selected residue.

        A frame's call to mkdssp runs while later frames are measured; its
        row (empty until then, as for a missing frame) is filled, in frame
        order, before ``limit`` calls are exceeded and before any flush.
        """
        self.rows.append({})
        if frame.valid and self.complete:
            points = frame.positions[self.sites].astype(float)
            try:
                if frame.box is not None:
                    points = self.image.place(PeriodicCell(frame.box), points)
            except (ValueError, np.linalg.LinAlgError):
                points = None
            if points is None:
                return
            # Assignments are translation invariant. A whole-Å translation to the origin keeps every stored image,
            # however far unwrapped, inside the file format's fixed-width coordinate fields without changing any
            # written decimal.
            points = points - np.floor(points.min(axis=0))
            lines, identities = self._pdb(points)
            directory = Path(mkdtemp(prefix="mdscope-dssp-"))
            try:
                (directory / "frame.pdb").write_text("\n".join(lines) + "\n", encoding="utf-8")
                with (directory / "stderr").open("w") as stderr:
                    process = subprocess.Popen([self.executable, "--output-format", "dssp", str(directory / "frame.pdb"),
                                                str(directory / "frame.dssp")], stdout=subprocess.DEVNULL, stderr=stderr)
            except BaseException:
                shutil.rmtree(directory, ignore_errors=True)
                raise
            self.pending.append((len(self.rows) - 1, process, directory, identities, frame.source_index))
            while len(self.pending) > self.limit:
                self._collect()

    def _collect(self):
        """Wait for the oldest call in flight and place its assignments in its frame's row."""
        index, process, directory, identities, source = self.pending.popleft()
        try:
            try:
                process.wait(timeout=60)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait()
                raise ValueError(f"mkdssp did not finish source frame {source} within 60 s") from None
            if process.returncode:
                error = (directory / "stderr").read_text(errors="replace")
                raise ValueError(f"mkdssp failed on source frame {source}: {error[-600:]}")
            with (directory / "frame.dssp").open() as handle:
                self.rows[index] = parse_assignments(handle, identities)
        finally:
            shutil.rmtree(directory, ignore_errors=True)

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
        while self.pending:
            self._collect()
        values = np.zeros((len(self.rows), len(self.groups)), dtype=np.uint8)
        observed = np.zeros(values.shape, dtype=bool)
        for i, assignments in enumerate(self.rows):
            for group, code in assignments.items():
                values[i, group], observed[i, group] = code, True
        self.rows.clear()
        states = np.where(observed, ObservationState.OBSERVED, ObservationState.MISSING_OBSERVATION)
        return (EvidenceBatch(self.binding, grid, "residue_state", "DSSP code",
                              self.groups, values, states.astype(np.uint8), observed),)
