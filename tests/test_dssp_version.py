"""DSSP version discovery, exact identity, and reproducible saved-only CLI use."""
import copy
import subprocess
from types import SimpleNamespace

import pytest
import yaml
from jsonschema import Draft202012Validator

from mdscope import cli
from mdscope.config import load_config, resolve_config
from mdscope.config.options import json_schema
from mdscope.core import dssp_backend


def document():
    return {
        "analyses": {"structure": {"dssp": {"first": {"selection": "protein"}, "second": {"selection": "chainID A"},
                                            "inactive": {"selection": "protein", "enabled": False}}}},
    }


def write(path, cfg):
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))
    return path


def mock_backend(monkeypatch, version="4.4.0"):
    calls = []
    monkeypatch.setattr(dssp_backend.shutil, "which", lambda name: "/fake/mkdssp")

    def run(args, **kwargs):
        calls.append(args)
        return SimpleNamespace(stdout=f"mkdssp version {version}\n")

    monkeypatch.setattr(dssp_backend.subprocess, "run", run)
    return calls


def test_optional_version_schema_and_single_discovery(tmp_path, monkeypatch):
    calls = mock_backend(monkeypatch)
    cfg = document()
    Draft202012Validator(json_schema()).validate(cfg)
    original = copy.deepcopy(cfg)
    source = write(tmp_path / "study.yaml", cfg)
    resolved = load_config(source, check_paths=False)
    assert len(calls) == 1
    assert cfg == original == yaml.safe_load(source.read_text())
    runs = resolved["analyses"]["structure"]["dssp"]
    assert runs["first"]["backend_version"] == runs["second"]["backend_version"] == "4.4.0"
    assert "backend_version" not in runs["inactive"]
    exact = resolve_config(resolved)
    assert len(calls) == 1
    assert exact == resolve_config(original)
    assert len(calls) == 2
    runs["first"]["backend_version"] = "4.6.1"
    assert resolve_config(resolved)[0].key != exact[0].key
    assert len(calls) == 2


def test_resolve_creates_new_pinned_yaml_and_saved_commands_never_probe(tmp_path, monkeypatch, capsys):
    calls = mock_backend(monkeypatch)
    source = write(tmp_path / "study.yaml", document())
    resolved = tmp_path / "study.resolved.yaml"
    assert cli.main(["resolve", str(source), "--output", str(resolved)]) == 0
    assert len(calls) == 1
    original = resolved.read_bytes()
    assert cli.main(["resolve", str(source), "--output", str(resolved)]) == 2
    assert resolved.read_bytes() == original
    assert cli.main(["resolve", str(source), "--output", str(tmp_path.parent / "elsewhere.yaml")]) == 2
    assert yaml.safe_load(source.read_text()) == document()

    def forbidden(*args, **kwargs):
        pytest.fail("Saved-only resolution must not probe the ambient DSSP executable")

    monkeypatch.setattr(dssp_backend, "mkdssp_backend", forbidden)
    # Inspect CLI loading independently of the saved inference/publication engines.
    expected = resolve_config(yaml.safe_load(original))
    for command in ("execute", "statistics", "publish"):
        cfg, base, requests = cli._load(resolved, command)
        assert base == tmp_path and requests == expected
        assert cfg == yaml.safe_load(original)
    assert cli.main(["statistics", str(source), "--output", str(tmp_path / "stats")]) == 2
    assert "mdscope resolve" in capsys.readouterr().err
    assert not (tmp_path / "stats").exists()
    assert cli.main(["execute", str(source)]) == 2


@pytest.mark.parametrize("mode", ["missing", "failed", "malformed"])
def test_unavailable_or_unrecognized_backend_refused(monkeypatch, mode):
    monkeypatch.setattr(dssp_backend.shutil, "which", lambda name: None if mode == "missing" else "/fake/mkdssp")

    def run(*args, **kwargs):
        if mode == "failed":
            raise subprocess.CalledProcessError(1, args[0])
        return SimpleNamespace(stdout="not a version")

    monkeypatch.setattr(dssp_backend.subprocess, "run", run)
    with pytest.raises(ValueError, match="mkdssp"):
        resolve_config(document())


def test_explicit_and_disabled_versions_do_not_discover(monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail("Pinned or disabled runs must not discover the backend")

    monkeypatch.setattr(dssp_backend, "mkdssp_backend", forbidden)
    cfg = document()
    runs = cfg["analyses"]["structure"]["dssp"]
    runs["first"]["backend_version"] = "4.4.0"
    runs["second"]["enabled"] = False
    request, = resolve_config(cfg)
    assert dict(request.criterion_values)["backend_version"] == '"4.4.0"'
    del runs["first"]["backend_version"]
    cfg["analyses"]["structure"]["defaults"] = {"backend_version": "4.4.0"}
    assert resolve_config(cfg) == (request,)   # a family default pins every DSSP run alike
    cfg["analyses"]["structure"]["enabled"] = False
    assert not resolve_config(cfg)
