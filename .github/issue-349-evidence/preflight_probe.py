"""Count actual topology opens and identity builds on the mixed reference PDB."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import MDAnalysis as mda
import yaml

from mdscope.authoring import initial_document, inspect_configuration
from mdscope.config import load_config
from mdscope.core import molecules
from mdscope.pipeline.preflight import validate_selections
from tests.validation_fixture import _write_topology

with TemporaryDirectory() as temporary:
    root = Path(temporary)
    _write_topology(root / "mixed.pdb")
    cfg = initial_document(topology="mixed.pdb", trajectories=["missing.dcd"])
    cfg["analyses"]["membrane"] = {"enabled": True, "headgroup_selection": "name P"}
    cfg["analyses"]["density_1d"] = False
    path = root / "fixture.yaml"
    path.write_text(yaml.safe_dump(cfg))
    resolved = load_config(path, check_paths=False)
    for label, action in (
        ("preflight", lambda: validate_selections(resolved, root)),
        ("topology_aware_inspect", lambda: inspect_configuration(path, check_topology=True)),
    ):
        with (
            patch.object(mda, "Universe", wraps=mda.Universe) as opens,
            patch.object(molecules, "build_identity_table", wraps=molecules.build_identity_table) as build,
        ):
            action()
            assert all(Path(call.args[0]) == root / "mixed.pdb" for call in opens.call_args_list)
            assert not (root / cfg["project"]["output"]).exists()
            print(json.dumps(dict(entry_point=label, topology_opens=opens.call_count,
                                  identity_builds=build.call_count, trajectory_opens=0)))
