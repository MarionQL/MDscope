import json
import resource
import sys
from time import perf_counter
from unittest.mock import patch

import MDAnalysis as mda
import numpy as np

from mdscope.config.runs import bind_measurement_selections, measurement_requests
from mdscope.core import molecules

size = 40000
u = mda.Universe.empty(size, n_residues=size//2, atom_resindex=np.arange(size)//2)
u.add_TopologyAttr("names", np.tile(["P","C"], size//2))
u.add_TopologyAttr("chainIDs", ["M"]*size)
u.add_TopologyAttr("resnames", ["LIP"]*(size//2))
u.add_TopologyAttr("resids", np.arange(size//2))
u.add_TopologyAttr("masses", np.tile([31.,12.], size//2))
u.add_TopologyAttr("bonds", np.arange(size).reshape(-1,2))
cfg = {"analyses":{"membrane":{"enabled":True,"headgroup_selection":"name P"},
                    "sasa":{"runs":{f"run{i}":{"target_selection":"name C"}
                                     for i in range(int(sys.argv[1]))}}}}
requests = measurement_requests(cfg)
anchor = {"LIP":np.arange(0,size,2)}
samples = []
with (
    patch.object(molecules, "sha256", wraps=molecules.sha256) as digests,
    patch.object(molecules, "_bonded_ownership", wraps=molecules._bonded_ownership) as ownership,
):
    for _ in range(3):
        start=perf_counter()
        table, bound=bind_measurement_selections(u, requests, species_anchors=anchor)
        samples.append(round(perf_counter()-start, 4))
    print(json.dumps(dict(atoms=size, requests=len(requests), wall_seconds=samples,
                          peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                          topology_digest_calls=sum(b'"residue_index"' in call.args[0] for call in digests.call_args_list),
                          grouping_digest_calls=sum(b'"owned_indices"' in call.args[0] for call in digests.call_args_list),
                          ownership_calls=ownership.call_count,
                          topology=table.topology_id, grouped=int((table.molecule_id>=0).sum()))))
