"""Static affected-test selection is advisory, deterministic and conservative."""
import json
import subprocess
import sys
from pathlib import Path
from runpy import run_path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts/architecture_map.py"
NS = run_path(str(SCRIPT))


@pytest.fixture
def repo(tmp_path):
    files = {
        "src/mdscope/__init__.py": "",
        "src/mdscope/core/__init__.py": "",
        "src/mdscope/core/geometry.py": "def measure(): return 1\n",
        "src/mdscope/observables/__init__.py": "",
        "src/mdscope/observables/membrane.py": "from mdscope.core.geometry import measure\n",
        "src/mdscope/reporting/__init__.py": "",
        "src/mdscope/reporting/plot.py": "def plot(): return 1\n",
        "tests/__init__.py": "",
        "tests/core/__init__.py": "",
        "tests/core/test_geometry.py": "from mdscope.core.geometry import measure\ndef test_measure(): pass\n",
        "tests/observables/__init__.py": "",
        "tests/observables/test_membrane.py": "from mdscope.observables.membrane import measure\ndef test_membrane(): pass\n",
        "tests/observables/test_consumer.py": "from tests.observables.test_membrane import measure\ndef test_consumer(): pass\n",
        "tests/reporting/test_plot.py": "from mdscope.reporting.plot import plot\ndef test_plot(): pass\n",
        "tests/integration/test_end_to_end.py": "def test_end_to_end(): pass\n",
        "tests/conftest.py": "",
    }
    for name, content in files.items():
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content)
    return tmp_path


def test_transitive_consumers_and_determinism(repo):
    select = NS["affected_tests"]
    path = "src/mdscope/core/geometry.py"
    first = select(repo, [path])
    assert first == select(repo, [path, path])
    assert first["selected_modules"] == [
        "tests/core/test_geometry.py", "tests/integration/test_end_to_end.py",
        "tests/observables/test_consumer.py", "tests/observables/test_membrane.py"]
    assert "direct/transitive production import: " + path in first["reasons"]["tests/observables/test_consumer.py"]
    assert first["selected_count"] == 4 and first["full_count"] == 5
    assert "real-data validation" in first["non_pytest_checks"]
    assert first["pytest_argv"][:4] == ["python", "-m", "pytest", "-q"]
    assert not first["fallback_reasons"]


@pytest.mark.parametrize("path", ["tests/conftest.py", "tests/data/deleted.json",
                                  "src/mdscope/core/deleted.py", "unclassified.txt",
                                  "pyproject.toml", "__unresolved_git_baseline__"])
def test_shared_unknown_and_deleted_paths_escalate(repo, path):
    result = NS["affected_tests"](repo, [path])
    assert result["selected_count"] == result["full_count"] == 5
    assert result["fallback_reasons"]
    assert result["pytest_command"] == "python -m pytest -q tests"


def test_test_dependency_and_empty_change(repo):
    select = NS["affected_tests"]
    result = select(repo, ["tests/observables/test_membrane.py"])
    assert result["selected_modules"] == ["tests/observables/test_consumer.py", "tests/observables/test_membrane.py"]
    assert select(repo, [])["pytest_command"] is None


def test_git_discovery_includes_both_rename_paths_and_working_tree(repo):
    def git(*args):
        return subprocess.check_output(["git", "-C", str(repo), *args])
    git("init", "-q")
    git("config", "user.email", "test@example.invalid")
    git("config", "user.name", "test")
    git("add", ".")
    git("commit", "-qm", "baseline")
    baseline = git("rev-parse", "HEAD").decode().strip()
    git("mv", "src/mdscope/core/geometry.py", "src/mdscope/core/renamed.py")
    git("commit", "-qm", "rename")
    (repo / "tests/conftest.py").write_text("# staged\n")
    git("add", "tests/conftest.py")
    (repo / "tests/conftest.py").write_text("")  # staged change reverted in working tree
    (repo / "tests/reporting/test_plot.py").unlink()
    (repo / "new file.txt").write_text("untracked")
    assert NS["changed_files"](repo, baseline) == sorted([
        "src/mdscope/core/geometry.py", "src/mdscope/core/renamed.py", "tests/conftest.py",
        "tests/reporting/test_plot.py", "new file.txt"])


def test_cli_explicit_changes_and_inventory():
    cmd = [sys.executable, str(SCRIPT), "--affected-tests", "--changed-file", "docs/ARCHITECTURE.md"]
    first = subprocess.check_output(cmd)
    assert first == subprocess.check_output(cmd)
    result = json.loads(first)
    assert "tests/contracts/test_architecture_map.py" in result["selected_modules"]
    assert "documentation links/diagram" in result["non_pytest_checks"]
    inventory = NS["test_inventory"](ROOT, NS["inspect_package"](ROOT / "src/mdscope"))
    assert "project" in inventory["tests/conftest.py"]["fixtures"]
    assert inventory["tests/contracts/test_affected_tests.py"]["declarations"]
