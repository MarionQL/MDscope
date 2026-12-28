"""Each package imports only the packages below it (#256).

Order: contracts -> core -> analyses/config -> statistics/reporting/pipeline -> cli.
Reporting never imports statistics: it publishes saved records and computes
no inference. Execution (pipeline) produces evidence without either.
Function-level imports count: they still couple the lower package to the
higher one.
"""
import ast
from pathlib import Path

import pytest

PACKAGE = Path(__file__).resolve().parents[2] / "src" / "mdscope"
# Every package and top-level module, with what it may import. Naming what is allowed, not what is
# forbidden, refuses imports of a package added or renamed later until it is placed in the order here.
LAYERS = {
    "errors": set(),
    "contracts": {"errors"},
    "core": {"contracts", "errors"},
    "config": {"core", "contracts", "errors"},
    "analyses": {"core", "contracts", "errors"},
    "statistics": {"analyses", "core", "contracts", "errors"},
    # Reporting reads saved statistical records; inference stays in statistics.
    "reporting": {"config", "core", "contracts", "errors"},
    "pipeline": {"analyses", "config", "core", "contracts", "errors"},
    "cli": {"pipeline", "reporting", "statistics", "analyses", "config", "core", "contracts", "errors"},
}
# (importing module, imported module): reason. Remove entries as they are fixed.
ALLOWED = {}


def _imported(node, package):
    """Absolute dotted names one import statement in *package* loads."""
    if isinstance(node, ast.Import):
        return [alias.name for alias in node.names]
    base = package[:len(package) - node.level + 1] if node.level else []
    module = ".".join([*base, *([node.module] if node.module else [])])
    # ``from mdscope import core`` names the package in its aliases.
    return [f"{module}.{alias.name}" for alias in node.names] if module == "mdscope" else [module]


def _imports(path: Path, root: Path):
    package = ["mdscope", *path.relative_to(root).parts[:-1]]
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            yield from ((node.lineno, name.removeprefix("mdscope.")) for name in _imported(node, package)
                        if name.startswith("mdscope."))


def _unit(path: Path, root: Path):
    return path.relative_to(root).parts[0].removesuffix(".py")


def _upward_imports(root: Path):
    """``(file, line, imported module)`` of every import its layer does not allow."""
    for path in sorted(root.rglob("*.py")):
        unit = _unit(path, root)
        allowed = LAYERS.get(unit, set()) | {unit}
        yield from ((path.relative_to(root).as_posix(), line, module) for line, module in _imports(path, root)
                    if module.split(".")[0] in LAYERS and module.split(".")[0] not in allowed)


def test_lower_packages_do_not_import_higher_ones():
    found = list(_upward_imports(PACKAGE))
    violations = [f"{file}:{line} imports {module}" for file, line, module in found if (file, module) not in ALLOWED]
    assert not violations, "\n".join(violations)
    stale = set(ALLOWED) - {(file, module) for file, _, module in found}
    assert not stale, f"stale ALLOWED entries: {stale}"


def test_every_package_has_a_place_in_the_order():
    units = {_unit(path, PACKAGE) for path in PACKAGE.rglob("*.py")} - {"__init__"}
    assert units == set(LAYERS)
    # Each layer allows everything its own imports allow, so the order has no cycle.
    for unit, allowed in LAYERS.items():
        assert unit not in allowed and all(LAYERS[lower] < allowed for lower in allowed), unit


@pytest.mark.parametrize("file,statement,module", [
    ("analyses/geometry.py", "from ..pipeline.runner import execute", "pipeline.runner"),
    ("analyses/structure/sasa.py", "from ...statistics import common", "statistics"),
    ("statistics/common.py", "from ..reporting.production import publish_project", "reporting.production"),
    ("core/periodic.py", "def late():\n    from ..analyses.geometry import x", "analyses.geometry"),
    ("reporting/layout.py", "from mdscope.statistics.common import x", "statistics.common"),
    ("contracts/outputs.py", "from .. import core", "core"),
    ("config/runs.py", "import mdscope.pipeline.runner", "pipeline.runner"),
])
def test_an_upward_import_is_found_however_it_is_written(tmp_path, file, statement, module):
    path = tmp_path / file
    path.parent.mkdir(parents=True)
    path.write_text(statement + "\n")
    assert [(found, name) for found, _, name in _upward_imports(tmp_path)] == [(file, module)]
