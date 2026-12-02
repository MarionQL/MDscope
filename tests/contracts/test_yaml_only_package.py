"""Authoring and package entry points require no GUI installation."""
from pathlib import Path
import subprocess
import sys
import tomllib


def test_distribution_has_only_cli_and_no_gui_extra_or_package():
    repo = Path(__file__).resolve().parents[2]
    metadata = tomllib.loads((repo / 'pyproject.toml').read_text())['project']
    assert metadata['scripts'] == {'mdscope': 'mdscope.cli:main'}
    assert 'studio' not in metadata['optional-dependencies']
    assert not (repo / 'src/mdscope/studio').exists()


def test_metadata_authoring_operates_with_gui_imports_forbidden(tmp_path):
    code = '''
import importlib.abc, sys
class DenyGUI(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, *args):
        if fullname.split('.')[0] in {'streamlit', 'playwright'}:
            raise AssertionError('Unexpected GUI dependency: '+fullname)
sys.meta_path.insert(0, DenyGUI())
from pathlib import Path
import yaml
from mdscope.authoring import initial_document, describe_analysis, inspect_configuration
from mdscope.config.editor import editor_schema
path = Path('draft.yaml')
path.write_text(yaml.safe_dump(initial_document()))
assert describe_analysis('sasa')['analysis']=='sasa'
assert editor_schema()['properties']
assert inspect_configuration(path)['effective_analyses']=={}
'''
    result = subprocess.run([sys.executable, '-c', code], cwd=tmp_path,
        capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr
