"""
Tiny CLI for creating, validating, running, selecting one replicate, and
finalizing MDscope.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import yaml

from . import __version__
from .config import iter_replicates, load_config, project_root
from .errors import UserInputError


def interactive_init(output="analysis.yaml"):
    print("MDscope configuration generator (analysis runs themselves are non-interactive).")
    name = input("Project name [mdscope_project]: ").strip() or "mdscope_project"
    topology = input("Topology path: ").strip()
    trajectories = [
        x.strip() for x in input("Trajectory paths, comma-separated: ").split(",") if x.strip()
    ]
    ligand = input("Ligand MDAnalysis selection (blank for none): ").strip() or None
    from .authoring import initial_document
    cfg = initial_document(name=name, topology=topology, trajectories=trajectories)
    cfg['selections']['ligand'] = ligand
    _write_initial(output, cfg)
    return Path(output)


def _write_initial(output, cfg):
    from .config import resolve_config
    resolve_config(cfg)
    try:
        with Path(output).open('x', encoding='utf-8') as handle:
            handle.write('# Replace TODO paths and set explicit selections before enabling analyses.\n')
            handle.write(yaml.safe_dump(cfg, sort_keys=False))
    except OSError as exc:
        raise UserInputError(f'Cannot create {output}: {exc}') from exc


def cmd_init(args):
    try:
        if args.no_input or args.topology or args.trajectory or args.name or args.selection:
            from .authoring import initial_document
            _write_initial(args.output, initial_document(name=args.name, topology=args.topology,
                trajectories=args.trajectory, selection=args.selection))
            print(args.output)
        else:
            print(interactive_init(args.output))
    except EOFError as exc:
        raise UserInputError(
            "init reads one answer per prompt from stdin, which ended early; "
            "run it in a terminal or pipe all answers"
        ) from exc


def cmd_validate(args):
    from .pipeline.preflight import validate_selections

    cfg = load_config(args.config)
    reps = list(iter_replicates(cfg, args.config))
    print(f"Valid config: {len(cfg['systems'])} systems, {len(reps)} replicates")
    print(f"Resolved output directory: {project_root(cfg, args.config)}")
    for rep in reps:
        print(f"  {rep.system}/{rep.label}: {rep.trajectory}")
    print("\nResolved structural selections:")
    validate_selections(cfg, Path(args.config).resolve().parent, emit=print)


def cmd_plan(args):
    """Print a no-run output plan; topology inspection is opt-in."""
    import json

    from .planning import build_plan

    cfg = load_config(args.config, check_paths=args.check_inputs)
    counts = None
    if args.check_topology:
        from .pipeline.preflight import validate_selections

        counts = validate_selections(cfg, Path(args.config).resolve().parent)
    mode = ("topology_aware" if args.check_topology else
            "input_paths" if args.check_inputs else "schema_only")
    plan = build_plan(cfg, args.config, validation_mode=mode,
                      topology_counts=counts)
    if args.format == "json":
        print(json.dumps(plan, indent=2, sort_keys=True))
        return
    print(f"MDscope plan ({mode}): {len(plan['systems'])} systems, "
          f"{len(plan['replicates'])} replicas")
    print(f"Resolved output directory: {plan['resolved_output_directory']}")
    for pair in plan["inference_design"]["comparisons"]:
        if pair["resolution_kind"] == "exact":
            print(f"  Exact two-sided p floor for {pair['system_1']} vs "
                  f"{pair['system_2']}: {pair['min_attainable_p']:.4g}")
        else:
            print(f"  Monte Carlo p resolution for {pair['system_1']} vs "
                  f"{pair['system_2']}: {pair['monte_carlo_resolution']:.4g} "
                  "(not the exact design floor)")
    for item in plan["analyses"]:
        print(f"  {item['analysis']}[{item['run_id']}] "
              f"source={item['coordinate_source']} "
              f"artifacts={item['artifact_catalog_status']}")
    print("Registered per-replica files (required when their observer completes):")
    for item in plan["registered_replica_outputs"]:
        print(f"  {item['path_within_replica']} "
              f"({item['format']}, {item['role']})")
    print("Statistics families (conditional on saved inputs):")
    for item in plan["statistics_families"]:
        print(f"  {item['family']}: {item['status']}")
    print("Catalog is partial: exact table columns, all raw products and "
          "individual figure IDs are not yet registered.")


def cmd_run(args):
    from .pipeline.runner import run_all

    print(run_all(args.config))


def cmd_replicate(args):
    from .pipeline.runner import run_one

    print(run_one(args.config, args.index))


def cmd_finalize(args, phase="statistics"):
    from .pipeline.runner import finalize_project

    print(finalize_project(args.config, phase=phase, results_dir=getattr(args, "results_dir", None)))


def cmd_evidence(args):
    import yaml
    from .statistics.projects import integrate_projects
    cfg = yaml.safe_load(args.config.read_text()) if args.config else None
    if len(args.project) == 1 and args.output is None:
        from .statistics.evidence import write_evidence
        source = args.project[0]
        if not (source / 'manifest.json').is_file():
            source = source / 'project_summary/statistics'
        print(write_evidence(source, cfg))
    else:
        if args.output is None:
            raise ValueError('Combining saved projects requires --output')
        print(integrate_projects(args.project, args.output, cfg))


def cmd_report(args):
    cmd_finalize(args, phase="plotting")


def cmd_scan_residue_regions(args):
    from .statistics.residue_regions import scan_saved_residue_regions

    cfg = load_config(args.config, check_paths=False) if getattr(args, "config", None) else None
    print(scan_saved_residue_regions(args.statistics_dir, cfg=cfg))



def _print_authoring(value, output_format='json', output=None):
    import json
    text = (yaml.safe_dump(value, sort_keys=False, allow_unicode=True) if output_format == 'yaml'
            else json.dumps(value, indent=2, sort_keys=True) + '\n')
    if output is None:
        print(text, end='')
    else:
        try:
            Path(output).write_text(text, encoding='utf-8')
        except OSError as exc:
            raise UserInputError(f'Cannot write {output}: {exc}') from exc


def cmd_schema(args):
    from .config.editor import editor_schema
    _print_authoring(editor_schema(), output=args.output)


def cmd_describe(args):
    from .authoring import describe_analysis
    description = describe_analysis(args.analysis)
    if args.format != 'text':
        _print_authoring(description, args.format)
    elif args.analysis is None:
        for name, info in description['analyses'].items():
            print(f"{name}: {info['description']}")
        print('Use describe ANALYSIS for options; --format json for the exhaustive reference.')
    else:
        print(f"{args.analysis}: {description['description']}")
        options = description['options']['anyOf'][0]['properties']
        for name, spec in options.items():
            default = repr(spec['default']) if 'default' in spec else 'inherited/backend'
            print(f"  {name} (default: {default}): {spec.get('description', 'Nested options; use --format json')}")


def cmd_inspect(args):
    from .authoring import inspect_configuration
    _print_authoring(inspect_configuration(args.config, check_topology=args.check_topology,
        results_directory=args.results_dir), args.format)


def main():
    parser = argparse.ArgumentParser(prog="mdscope")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    parser.add_argument("--debug", action="store_true",
                        help="Show tracebacks for expected input errors (or set MDSCOPE_DEBUG=1)")
    sub = parser.add_subparsers(required=True)
    p = sub.add_parser("init")
    p.add_argument("--output", default="analysis.yaml")
    p.add_argument('--no-input', action='store_true', help='Write a draft with explicit TODO paths; no prompts')
    p.add_argument('--topology', help='Explicit topology path; enables noninteractive initialization')
    p.add_argument('--trajectory', action='append', help='Repeat for each replica; paths are preserved verbatim')
    p.add_argument('--name')
    p.add_argument('--selection', help='Explicit target selection; does not enable analyses')
    p.set_defaults(func=cmd_init)
    p = sub.add_parser('schema', help='Export the generated editor JSON Schema')
    p.add_argument('--output', type=Path, help='Default: stdout')
    p.set_defaults(func=cmd_schema)
    p = sub.add_parser('describe', help='Discover analyses and generated options/defaults/units')
    p.add_argument('analysis', nargs='?')
    p.add_argument('--format', choices=('text', 'json', 'yaml'), default='text')
    p.set_defaults(func=cmd_describe)
    p = sub.add_parser('inspect', help='Inspect resolved settings, identities and authoring catalogs')
    p.add_argument('config', type=Path)
    p.add_argument('--format', choices=('json', 'yaml'), default='yaml')
    p.add_argument('--check-topology', action='store_true', help='Inspect topology only, without trajectory frames')
    p.add_argument('--results-dir', type=Path, help='Explicitly inspect existing saved products without changing them')
    p.set_defaults(func=cmd_inspect)
    p = sub.add_parser("validate")
    p.add_argument("config")
    p.set_defaults(func=cmd_validate)
    p = sub.add_parser("plan", help="Inspect expected outputs without running trajectories")
    p.add_argument("config")
    p.add_argument("--format", choices=("text", "json"), default="text")
    p.add_argument("--check-inputs", action="store_true",
                   help="Require topology and trajectory paths to exist")
    p.add_argument("--check-topology", action="store_true",
                   help="Inspect topology selections (no trajectory frames)")
    p.set_defaults(func=cmd_plan)
    p = sub.add_parser("run")
    p.add_argument("config")
    p.set_defaults(func=cmd_run)
    p = sub.add_parser("replicate", help="run one zero-based systemxreplicate entry")
    p.add_argument("config")
    p.add_argument("--index", type=int, required=True)
    p.set_defaults(func=cmd_replicate)
    p = sub.add_parser("finalize")
    p.add_argument("config")
    p.set_defaults(func=lambda a: cmd_finalize(a, phase="statistics"))
    for phase in ("statistics", "plotting"):
        p = sub.add_parser(phase, help=f"Run only the {phase} finalization phase")
        p.add_argument("config")
        p.add_argument("--results-dir", type=Path,
                       help="Reuse validated existing analysis products from this directory; "
                            "do not schedule trajectory analyses")
        p.set_defaults(func=lambda a, phase=phase: cmd_finalize(a, phase=phase))
    p = sub.add_parser("scan-residue-regions", help="Find contiguous changes in saved residue profiles")
    p.add_argument("statistics_dir", type=Path)
    p.add_argument("--config", help="Use validated YAML discovery settings instead of saved methods")
    p.set_defaults(func=cmd_scan_residue_regions)
    p = sub.add_parser("evidence", help="Synthesize compatible saved statistics without trajectory access")
    p.add_argument("--project", type=Path, action="append", required=True)
    p.add_argument("--output", type=Path)
    p.add_argument("--config", type=Path, help="Optional synthesis settings YAML")
    p.set_defaults(func=cmd_evidence)
    p = sub.add_parser("report", help="Publish selected saved-data compositions, statistical tables and PDF reports")
    p.add_argument("config", type=Path)
    p.add_argument("--results-dir", type=Path)
    p.set_defaults(func=cmd_report)
    args = parser.parse_args()
    try:
        args.func(args)
    except UserInputError as exc:
        if args.debug or os.environ.get("MDSCOPE_DEBUG") == "1":
            raise
        parser.exit(2, f"{parser.prog}: error: {exc}\n")


if __name__ == "__main__":
    main()
