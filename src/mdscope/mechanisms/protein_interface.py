"""Source-frame protein_interface estimators; state and persistence belong to the fused owner."""
from __future__ import annotations

import numpy as np
import pandas as pd
from .geometry import (_contacts, _tm_contact_metrics)

def measure(self, frame, row):
    """Reduce whole-interface events to TM and motif contact scalars.

    Reuse the shared residue-pair table when available; otherwise perform
    one periodic TM search. Atom-pair multiplicity and unique residue pairs
    remain distinct. Updates both the scalar row and shared frame table.
    """
    box = frame.get("box")
    first, second = self.chain_names if len(self.chain_names) == 2 else (None, None)
    pair_frame = frame.get("pair_frame")
    if len(self.tm) != 2:
        return
    if pair_frame is None:
        # When complete contacts are disabled, perform just one TM–TM
        # search and reduce it exactly as the whole-interface pair table.
        tm1, tm2 = self.tm_heavy[first], self.tm_heavy[second]
        hits = _contacts(tm1, tm2, self.contact_A, box)
        if len(hits):
            residue_pairs, contact_counts = np.unique(
                np.column_stack((
                    tm1.resindices[hits[:, 0]],
                    tm2.resindices[hits[:, 1]],
                )), axis=0, return_counts=True,
            )
        else:
            residue_pairs = np.empty((0, 2), dtype=int)
            contact_counts = np.empty(0, dtype=int)
        pair_frame = pd.DataFrame({
            "topology_residue_index_A": residue_pairs[:, 0],
            "topology_residue_index_B": residue_pairs[:, 1],
            "atom_contact_pairs": contact_counts,
        })
    row.update(_tm_contact_metrics(
        pair_frame, self.tm_heavy, self.gxxxg, self.chain_names,
    ))

    frame["pair_frame"] = pair_frame
