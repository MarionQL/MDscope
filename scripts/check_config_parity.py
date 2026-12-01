"""Compare YAML resolution, config hashes and CLI JSON plans against main.

This is an integration check, not a golden-file mock: the main-branch source is
archived and executed in a distinct Python process using the same inputs.
It requires a Git checkout with the remote main ref available or fetchable.
"""
from __future__ import annotations

import io
import copy
import hashlib
import json
import os
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

import yaml


REPO = Path(__file__).resolve().parents[1]
CASES = {
    "minimal": {"systems": {"one": {
        "topology": "example.pdb", "replicates": [{"trajectory": "rep1.xtc", "label": "rep1"}]
    }}},
    "membrane_order": {
        "systems": {"one": {"topology": "example.pdb", "replicates": ["rep1.xtc"]}},
        "analyses": {"membrane_order": {"enabled": True, "tail_preset": "charmm36",
                                      "lipid_selection": "resname POPC",
                                      "leaflet_anchor_selection": "name P"}},
    },
    "density": {
        "systems": {"one": {"topology": "example.pdb", "replicates": ["rep1.xtc"]}},
        "analyses": {"density_1d": {"enabled": True, "selections": {"protein": "protein"}}},
    },
}

ADDITIVE_DEFAULTS = {
    ("analyses", "sdc4_mechanisms", "interprotomer_contacts"): False,
    ("analyses", "sdc4_mechanisms", "tm_local_tilt"): False,
    ("analyses", "sdc4_mechanisms", "ceramide_scaffold_pooling"): False,
    ("statistics", "residue_correlations"): {
        "enabled": False, "pairs": None, "min_frames": 30,
    },
    ("analyses", "helix_geometry"): {"enabled": False},
    ("analyses", "protein_interface"): {"enabled": False},
    ("analyses", "glycan_conformation"): {"enabled": False},
    ("analyses", "residue_environment"): {"enabled": False},
    ("analyses", "motif_environment"): {"enabled": False},
    ("analyses", "local_membrane"): {"enabled": False},
    ("analyses", "molecular_contacts"): {"enabled": False},
    ("analyses", "molecular_distributions"): {"enabled": False},
}


def legacy_config_projection(historical, current):
    """Remove only exact, newly introduced defaults from the legacy comparison."""
    current = copy.deepcopy(current)
    for path, expected in ADDITIVE_DEFAULTS.items():
        base_node, current_node = historical, current
        for part in path[:-1]:
            base_node = base_node.get(part, {})
            current_node = current_node.get(part, {})
        field = path[-1]
        if field not in base_node and field in current_node:
            if current_node[field] != expected:
                raise ValueError(f"nondefault new setting {'.'.join(path)}")
            current_node.pop(field)
    return current


COLLECT = r"""
import json
import subprocess
import sys
from mdscope.config import load_config
from mdscope.core.provenance import config_hash
from mdscope.planning import build_plan

results = {}
for name, path in json.load(sys.stdin).items():
    cfg = load_config(path, check_paths=False)
    expected = build_plan(cfg, path, validation_mode="schema_only")
    process = subprocess.run(
        [sys.executable, "-m", "mdscope.cli", "plan", path, "--format", "json"],
        capture_output=True, text=True, check=True,
    )
    actual = json.loads(process.stdout)
    if actual != expected:
        raise AssertionError(f"{name}: CLI and planning API differ")
    results[name] = {"resolved": cfg, "hash": config_hash(cfg), "plan": actual}
print(json.dumps(results, sort_keys=True))
"""


def snapshot(source: Path, inputs: dict[str, str]) -> dict:
    env = {**os.environ, "PYTHONPATH": str(source / "src")}
    process = subprocess.run(
        [sys.executable, "-c", COLLECT],
        input=json.dumps(inputs), text=True, capture_output=True,
        cwd=REPO, env=env, check=False,
    )
    if process.returncode:
        raise RuntimeError(f"{source}: parity probe failed:\n{process.stderr}")
    return json.loads(process.stdout)



def legacy_plan_projection(historical, current):
    """Validate the #171 path migration and #298 additions without waiving science.

    Exact source IDs and legacy destinations stay public. New destinations are
    additive metadata for the already-existing PDF switch, not changed science.
    """
    additions = {
        'consolidated_destination': 'project_summary/figures/statistical_reports/{registered_analysis}/statistics_tables.pdf',
        'csv_companion': 'statistics_tables.csv',
        'selection_semantics': 'Exact source rows within one analysis report; legacy PNG destination applies only with table_reports_pdf: false',
    }
    if isinstance(historical, dict) and isinstance(current, dict) and 'id' in historical and 'legacy_destination' in current:
        from mdscope.contracts.plot_validation import canonical_figure_destination, plot_tier
        identifier = current['id']
        if historical['id'] != identifier:
            raise ValueError(f'Unexpected figure migration identity: {identifier}')
        if historical['destination'] not in {current['legacy_destination'], current['destination']}:
            # The historical residue-response descriptor was inaccurate; the
            # matrix/manifest now explicitly name the actual saved screen.
            if identifier != 'profiles:residue_response:heatmap':
                raise ValueError(f'Unexpected figure migration identity: {identifier}')
        expected = canonical_figure_destination(identifier, current['analysis'])
        if current['destination'] != expected or current['tier'] != plot_tier(identifier):
            raise ValueError(f'Unexpected canonical figure destination: {identifier}')
        migrated = dict(current)
        migrated['destination'] = historical['destination']
        for key in ('analysis', 'tier', 'legacy_destination', 'prerequisites', 'selected'):
            if key not in historical:
                migrated.pop(key, None)
        if migrated.get('available_overrides') == ['dpi', 'title', 'annotations']:
            migrated['available_overrides'] = historical.get('available_overrides', ['dpi'])
        if identifier == 'profiles:residue_response:heatmap':
            if current['source_candidates'] != [
                    'project_summary/statistics/profiles/residue_response_matrix.parquet',
                    'project_summary/statistics/profiles/residue_response_manifest.json']:
                raise ValueError('Unexpected residue-response prerequisite migration')
            migrated['source_candidates'] = historical['source_candidates']
            migrated['units_note'] = historical['units_note']
        if identifier.startswith('overview:') and identifier.endswith(':effects'):
            # #302 extends saved-product prerequisites, not configured science or
            # selected IDs. Validate exactly this contract-owned metadata change.
            from mdscope.registry import figure_descriptor
            expected_effect = figure_descriptor({"analyses": {current["analysis"]: {"enabled": True}}}, identifier)
            for key in ('source_candidates', 'prerequisites', 'statistics_families', 'units_note'):
                if current.get(key) != expected_effect[key]:
                    raise ValueError(f'Unexpected scalar contrast prerequisite migration: {identifier}/{key}')
                if key in historical:
                    migrated[key] = historical[key]
                else:
                    migrated.pop(key, None)
        if 'consolidated_destination' in historical:
            expected_report = f"project_summary/figures/{current['analysis']}/secondary/statistics_tables.pdf"
            if migrated['consolidated_destination'] != expected_report:
                raise ValueError('Unexpected analysis report destination')
            migrated['consolidated_destination'] = historical['consolidated_destination']
        current = migrated
    if isinstance(historical, list) and isinstance(current, list):
        additions_by_family = [item for item in current if isinstance(item, dict) and item.get('family') == 'overview']
        if additions_by_family and not any(isinstance(item, dict) and item.get('family') == 'overview' for item in historical):
            for item in additions_by_family:
                if item.get('status') != 'disabled' or any(figure.get('selected') for figure in item.get('specific_figures', [])):
                    raise ValueError('Legacy configuration unexpectedly selects overview figures')
            current = [item for item in current if item not in additions_by_family]
    if isinstance(historical, dict) and isinstance(current, dict):
        result = {}
        for key, value in current.items():
            if key not in historical and key in additions:
                if value != additions[key] or not current.get('id', '').endswith((':bootstrap_table', ':comparison_table')):
                    raise ValueError(f'Unexpected additive reporting metadata: {key}={value!r}')
            else:
                result[key] = legacy_plan_projection(historical.get(key), value)
        return result
    if isinstance(historical, list) and isinstance(current, list) and len(historical) == len(current):
        return [legacy_plan_projection(before, after) for before, after in zip(historical, current)]
    return current

def main() -> int:
    maintained = sorted(REPO.glob("synd4_*.yaml"))
    if not maintained:
        raise RuntimeError("No maintained synd4_*.yaml files found")
    with tempfile.TemporaryDirectory(prefix="mdscope-main-parity-") as scratch:
        scratch = Path(scratch)
        fixture_dir = scratch / "fixture_cases"
        fixture_dir.mkdir()
        inputs = {}
        for name, raw in CASES.items():
            path = fixture_dir / f"{name}.yaml"
            path.write_text(yaml.safe_dump(raw, sort_keys=True), encoding="utf-8")
            inputs[f"fixture:{name}"] = str(path)

        subprocess.run(
            ["git", "fetch", "--no-tags", "--depth=1", "origin", "main"],
            cwd=REPO, check=True, capture_output=True, text=True,
        )
        archive = subprocess.run(
            ["git", "archive", "FETCH_HEAD"], cwd=REPO,
            check=True, capture_output=True,
        )
        baseline = scratch / "main"
        baseline.mkdir()
        with tarfile.open(fileobj=io.BytesIO(archive.stdout), mode="r:") as tar:
            tar.extractall(baseline, filter="data")

        # Old code must consume the *main-branch* YAML, not changed YAML from
        # the PR: new user opt-ins are intentionally unknown to main. Feed the
        # same archived historical config to both versions, at one stable path.
        legacy = scratch / "legacy_configs"
        legacy.mkdir()
        historical_configs = sorted(baseline.glob("synd4_*.yaml"))
        if not historical_configs:
            raise RuntimeError("No maintained synd4_*.yaml files found on main")
        current_names = {path.name for path in maintained}
        for historical in historical_configs:
            path = REPO / historical.name
            if path.name not in current_names:
                raise RuntimeError(f"Maintained main-branch config removed: {path.name}")
            legacy_path = legacy / path.name
            legacy_path.write_bytes(historical.read_bytes())
            inputs[path.name] = str(legacy_path)

        before = snapshot(baseline, inputs)
        after = snapshot(REPO, inputs)

        # Newly introduced disabled-by-default opt-ins may add resolved keys
        # and therefore change the ordinary full config hash. Compare the
        # preexisting scientific contract exactly; do not waive changed values.
        problems = []
        for name in sorted(inputs):
            historical = before[name]["resolved"]
            try:
                current = legacy_config_projection(historical, after[name]["resolved"])
            except ValueError as exc:
                problems.append(f"{name}: {exc}")
                current = after[name]["resolved"]
            if historical != current:
                problems.append(f"{name}: legacy resolved science differs from main")
            # The normalized legacy hash must remain identical to main even
            # though a new project records new disabled options in its hash.
            legacy_hash = hashlib.sha256(
                json.dumps(current, sort_keys=True, default=str).encode()
            ).hexdigest()[:16]
            if before[name]["hash"] != legacy_hash:
                problems.append(f"{name}: legacy config hash differs from main")
            if before[name]["plan"] != legacy_plan_projection(before[name]["plan"], after[name]["plan"]):
                problems.append(f"{name}: legacy plan differs from main")
            print(f"{name}: {'MATCH' if not any(p.startswith(name + ':') for p in problems) else 'DIFF'}")

        # The modified maintained YAML must also resolve via the *new* code's
        # CLI and planning API, although it cannot be read by historical code.
        modern_inputs = {path.name: str(path) for path in maintained}
        snapshot(REPO, modern_inputs)
        for name in sorted(current_names - {path.name for path in historical_configs}):
            print(f"{name}: NEW — current schema and CLI/API plan validated")
        if problems:
            print("\n".join(problems), file=sys.stderr)
            return 1
        print(f"Legacy parity confirmed for {len(inputs)} configs; "
              f"{len(modern_inputs)} current YAML files also validated")
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
