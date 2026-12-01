"""Deterministic review of saved between-condition bootstrap intervals."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from pyarrow.parquet import read_metadata

from ..core.persistence import atomic_parquet, atomic_text

_DIFFERENCE = "difference_system2_minus_system1"
_REPORT_FILES = {"findings.parquet", "output_inventory.parquet"}


def _inventory(statistics_dir, manifest, comparison_sources, project_root=None):
    # Inventory numerical files by metadata. Raw trajectories and working
    # caches are intentionally outside the report input.
    roots = [statistics_dir, statistics_dir.parent / "shared_states",
             statistics_dir.parent / "diffusion", statistics_dir.parent / "coupling"]
    if statistics_dir.name == "statistics" and statistics_dir.parent.name == "project_summary":
        project = Path(project_root) if project_root is not None else statistics_dir.parent.parent
        for entry in manifest.get("replicate_paths", []):
            rel = Path(entry)
            if not rel.is_absolute() and len(rel.parts) == 2 and ".." not in rel.parts:
                roots.extend(project / rel / folder for folder in (
                    "summary", "profiles", "extensions", "interactions",
                ))
    from os.path import relpath
    files = {
        path for root in roots for path in root.rglob("*")
        if path.suffix in {".parquet", ".npz", ".npy", ".json"}
        and '.archives' not in path.parts and path.name not in _REPORT_FILES and path.parent.name not in {"frames", "replayed_frames"}
    }
    rows = []
    for path in sorted(files):
        if project_root is None:
            relative = Path(relpath(path, statistics_dir)).as_posix()
        else:
            staging_root = statistics_dir.parent.parent
            logical = (Path(project_root) / path.relative_to(staging_root)
                       if path.is_relative_to(staging_root) else path)
            relative = Path(relpath(logical, Path(project_root) / "project_summary/statistics")).as_posix()
        rows.append({
            "path": relative,
            "rows": read_metadata(path).num_rows if path.suffix == ".parquet" else None,
            "role": "comparison source" if relative in comparison_sources else "available output",
        })
    return pd.DataFrame(rows, columns=["path", "rows", "role"])


def _cell(value):
    return str(value).replace("|", r"\|").replace("\n", " ")


def _markdown(coverage, findings, inventory, *, full, design=None, alpha=.05):
    lines = [
        '# MDscope findings', '',
        'Evidence categories and ranking come from saved deterministic synthesis.',
        'Pointwise interval statements, adjusted tests and descriptive observations are distinct.',
        'Differences are condition 2 minus condition 1 in the saved source units.',
        'Patterns are exploratory; no region or multimetric confidence interval is implied.', '',
        '## Evidence coverage', '',
        '| Family | Pointwise excludes reference | Includes reference | Missing uncertainty | Adjusted findings |',
        '| --- | ---: | ---: | ---: | ---: |',
    ]
    contrasts = full.loc[full.record_type.eq('contrast')]
    for family, rows in contrasts.groupby('family', sort=True):
        counts = rows.pointwise_result.value_counts()
        adjusted = int(rows.evidence_category.eq('adjusted_finding').sum())
        lines.append(f"| {_cell(family)} | {counts.get('excludes_reference',0)} | "
                     f"{counts.get('includes_reference',0)} | {counts.get('missing_uncertainty',0)} | {adjusted} |")
    gaps = coverage.loc[~coverage.status.isin(['above_zero','below_zero','includes_zero'])]
    if not gaps.empty:
        lines.extend(['', 'Unavailable and disabled entries by reason', ''])
        lines.extend(f'- {_cell(reason)} ({count})' for reason,count in gaps.status.value_counts().sort_index().items())
    if design is not None:
        _, floor = design
        for left,right in contrasts[['system_1','system_2']].drop_duplicates().itertuples(index=False,name=None):
            minimum,kind = floor(left,right)
            if kind == 'exact' and np.isfinite(minimum) and minimum > alpha:
                lines.extend(['', f'**Design limitation:** {_cell(left)} vs {_cell(right)}: smallest attainable exact two-sided p = {minimum:.4g} (alpha = {alpha:.4g}).'])
    if findings.empty:
        lines.extend(['', 'No saved observation met the configured review filters.'])
    selected = findings.loc[findings.record_type.eq('contrast')]
    for (left,right,family), rows in selected.groupby(['system_1','system_2','family'],sort=False):
        lines.extend(['',f'## {_cell(right)} minus {_cell(left)} — {_cell(family)}','',
            '| Observable | Estimator | Category | Replicates | Estimate | Saved interval | q |',
            '| --- | --- | --- | --- | ---: | --- | ---: |'])
        for row in rows.itertuples(index=False):
            identity = ', '.join(f'{key}={value}' for key,value in json.loads(row.observable).items() if value != '')
            q = f'{row.q_value:.3g}' if pd.notna(row.q_value) else '—'
            interval = (f'{row.ci_level:.0%} [{row.ci_low:.5g}, {row.ci_high:.5g}]'
                        if pd.notna(row.ci_low) and pd.notna(row.ci_high) and pd.notna(row.ci_level) else '—')
            counts = f'{int(row.n_replicates_1)} vs {int(row.n_replicates_2)}'
            lines.append(f'| {_cell(identity)} | {_cell(row.estimator)} | {_cell(row.evidence_category)} | {counts} | {row.estimate:.5g} | {interval} | {q} |')
    other = findings.loc[~findings.record_type.eq('contrast')]
    if not other.empty:
        lines.extend(['', '## Descriptive observations', '',
                      '| Observable | Record type | Condition | Estimate | Units |',
                      '| --- | --- | --- | ---: | --- |'])
        for row in other.itertuples(index=False):
            condition = row.system if pd.notna(row.system) else f'{row.system_2} minus {row.system_1}'
            lines.append(f'| {_cell(row.observable)} | {_cell(row.record_type)} | {_cell(condition)} | {row.estimate:.5g} | {_cell(row.units)} |')
    lines.extend(['', '## Saved evidence', '',
        f'The [output inventory](output_inventory.parquet) lists {len(inventory)} saved products.',
        '[Full findings](evidence/findings.parquet) retains unfiltered estimates and coverage.',
        '[Ranked findings](evidence/ranked_findings.parquet) records the configured review view.',
        '[Patterns](evidence/patterns.parquet) links exploratory patterns to exact member findings.',
        'Adjacent positions and related measurements may describe the same underlying response.',
    ])
    return '\n'.join(lines) + '\n'


def generate_report(statistics_dir: Path, *, project_root=None) -> Path:
    """Build a findings review without loading trajectories or rendering figures."""
    statistics_dir = Path(statistics_dir)
    from ..statistics.manifest import read_statistics_manifest
    manifest_path = statistics_dir / "manifest.json"
    facts = read_statistics_manifest(manifest_path)
    if facts.state == "missing":
        raise FileNotFoundError(
            f"The findings report requires completed statistics: missing {manifest_path}. "
            "Run 'mdscope statistics' before generating the report."
        )
    if facts.state == "invalid":
        raise ValueError(
            f"The findings report requires completed statistics: invalid {manifest_path}. "
            "Inspect the saved manifest before retrying."
        )
    if not facts.complete:
        raise ValueError(
            f"The findings report requires completed statistics: "
            f"{manifest_path} has no complete status."
        )
    manifest = facts.payload
    coverage_path = statistics_dir / "coverage/contrast_coverage.parquet"
    if not coverage_path.is_file():
        raise FileNotFoundError(
            f"Missing saved contrast coverage: {coverage_path}. "
            "Complete statistics before generating findings."
        )
    coverage = pd.read_parquet(coverage_path)
    coverage = coverage.loc[~coverage.family.map(facts.family_disabled)].copy()
    from ..statistics.evidence import read_evidence
    from ..statistics.support import _design_resolution
    metadata, full, findings = read_evidence(statistics_dir)
    if metadata.get('status') == 'disabled':
        report = statistics_dir / 'findings.md'
        atomic_text(report, '# MDscope findings\n\nEvidence synthesis is disabled. Saved statistical products remain available.\n')
        return report
    counts, floor = _design_resolution(manifest)
    sources = set(coverage.loc[coverage.observable.notna(), "source_table"])
    inventory = _inventory(statistics_dir, manifest, sources, project_root)
    alpha = manifest.get("methods", {}).get("hypothesis_tests", {}).get("alpha", .05)
    markdown = _markdown(coverage, findings, inventory, full=full, design=(counts, floor), alpha=float(alpha))
    atomic_parquet(statistics_dir / "output_inventory.parquet", inventory)
    report = statistics_dir / "findings.md"
    atomic_text(report, markdown)
    return report
