"""Optional capture of accepted saved fixtures for production-interface review."""
import json
import os
from pathlib import Path
import shutil

import pytest


@pytest.fixture(autouse=True)
def capture_production_fixtures(monkeypatch):
    destination = os.environ.get("MDSCOPE_CAPTURE_PRODUCTION_FIXTURES")
    if not destination:
        return
    from mdscope.reporting.catalog import COMPOSITIONS

    def capture(identifier, renderer):
        def render(cfg, statistics, output, systems, **kwargs):
            result = renderer(cfg, statistics, output, systems, **kwargs)
            folder = Path(destination) / identifier
            if not folder.exists():
                source = Path(statistics).resolve()
                project = folder / "project"
                shutil.copytree(source, project / "project_summary/statistics")
                snapshots = source.parent / "density_snapshots"
                if snapshots.is_dir():
                    shutil.copytree(snapshots, project / "project_summary/density_snapshots")
                for system in systems:
                    raw = source.parent.parent / system
                    if raw.is_dir():
                        shutil.copytree(raw, project / system)
                (folder / "request.json").write_text(json.dumps(
                    {"config": cfg, "systems": list(systems), "figure_id": identifier},
                    indent=2, default=str))
            source = Path(statistics).resolve()
            if source.parent.name == "project_summary":
                for companion in source.parent.iterdir():
                    if companion.is_dir() and companion.name not in {"statistics", "figures", ".archives"}:
                        target = folder / "project/project_summary" / companion.name
                        if not target.exists():
                            shutil.copytree(companion, target)
            return result
        return render

    for identifier, renderer in list(COMPOSITIONS.items()):
        monkeypatch.setitem(COMPOSITIONS, identifier, capture(identifier, renderer))
