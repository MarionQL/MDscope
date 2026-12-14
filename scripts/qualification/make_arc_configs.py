"""Prepare two isolated review configurations from an owner-approved canonical YAML."""

import argparse
from copy import deepcopy
from pathlib import Path

import yaml

from mdscope.config import load_config, resolve_config
from mdscope.core.provenance import file_digest
from mdscope.pipeline.runner import configured_sampling, replicas


def rebase(mapping, keys, source_base):
    for key in keys:
        if mapping.get(key) is not None:
            mapping[key] = str((source_base / mapping[key]).resolve())


def check_replica_inputs(inputs, *, verify_content=False):
    """Check source and MSD files across replicas. Content reads require explicit authorization."""
    paths, identities, digests = {}, {}, {}
    for replica in inputs:
        for candidate in (replica.trajectory, replica.msd_trajectory):
            if candidate is None:
                continue
            path = candidate.resolve(strict=verify_content)
            owner = paths.setdefault(path, replica.key)
            if owner != replica.key:
                raise ValueError(f"Duplicate resolved trajectory path {path}: {owner} and {replica.key}")
            if verify_content:
                if path not in digests:
                    digests[path] = file_digest(path)
                identity = digests[path]
                owner, original = identities.setdefault(identity, (replica.key, path))
                if owner != replica.key:
                    raise ValueError(f"Duplicate trajectory content: {original} ({owner}) and {path} ({replica.key})")
    return [(str(path), paths[path], digest) for path, digest in digests.items()]


def make_configs(approved, destination, replicas_by_system):
    approved = approved.resolve()
    destination = destination.resolve()
    initial = load_config(approved, check_paths=False)
    representative = deepcopy(initial)
    if len(replicas_by_system) != 2 or set(replicas_by_system) != set(initial["systems"]):
        raise ValueError("Specify both approved systems exactly once")
    for system, spec in representative["systems"].items():
        names = replicas_by_system[system]
        if len(names) < 2 or len(set(names)) != len(names) or set(names) - spec["replicas"].keys():
            raise ValueError(f"{system} needs at least two distinct approved independent replicas")
        spec["replicas"] = {name: spec["replicas"][name] for name in names}
        rebase(spec, ("topology",), approved.parent)
        for record in spec["replicas"].values():
            rebase(record, ("topology", "trajectory", "msd_trajectory"), approved.parent)
            rebase(record.get("fit_references") or {}, tuple(record.get("fit_references") or ()), approved.parent)
    for fit in (representative.get("fits") or {}).values():
        rebase(fit, ("reference",), approved.parent)
    check_replica_inputs(replicas(representative, destination))
    representative["output"] = "representative-results"
    topology = deepcopy(representative)
    topology["output"] = "topology-only-results"
    # A new, private root means there is no existing path or link behind any placeholder.
    destination.mkdir(mode=0o700, parents=True)
    placeholders = destination / "unstaged"
    placeholders.mkdir(mode=0o700)
    for system, spec in topology["systems"].items():
        for replica, record in spec["replicas"].items():
            record["trajectory"] = str(placeholders / f"{system}-{replica}-source.xtc")
            if record.get("msd_trajectory") is not None:
                record["msd_trajectory"] = str(placeholders / f"{system}-{replica}-msd.xtc")
    paths = []
    for filename, document in (("topology-only.yaml", topology), ("representative.yaml", representative)):
        path = destination / filename
        with path.open("x", encoding="utf-8") as handle:
            yaml.safe_dump(document, handle, sort_keys=False)
        paths.append(path)
    left, right = (load_config(path, check_paths=False) for path in paths)
    expected = resolve_config(initial)
    if resolve_config(left) != expected or resolve_config(right) != expected:
        raise ValueError("Generated configurations changed the approved scientific requests")
    if not configured_sampling(left) == configured_sampling(right) == configured_sampling(initial):
        raise ValueError("Generated configurations changed the approved frame sampling")
    for top, rep in zip(replicas(left, destination), replicas(right, destination), strict=True):
        if (top.key, top.topology, top.fit_references) != (rep.key, rep.topology, rep.fit_references):
            raise ValueError("Generated configurations disagree on replica identities or topology/fit paths")
        for path in (top.trajectory, top.msd_trajectory):
            if path is not None and (path.exists() or path.is_symlink() or path.parent != placeholders):
                raise ValueError(f"Topology-only path is not an unstaged placeholder: {path}")
    return tuple(paths)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("approved_yaml", type=Path)
    parser.add_argument("new_directory", type=Path, nargs="?")
    parser.add_argument("--replicas", action="append", metavar="SYSTEM=REPLICA,REPLICA")
    parser.add_argument("--verify-authorized-trajectory-content", action="store_true",
                        help="Read the staged representative input files after owner authorization")
    args = parser.parse_args()
    if args.verify_authorized_trajectory_content:
        if args.new_directory is not None or args.replicas:
            parser.error("Content verification takes only the approved representative YAML")
        cfg = load_config(args.approved_yaml, check_paths=False)
        for path, key, digest in check_replica_inputs(
                replicas(cfg, args.approved_yaml.resolve().parent), verify_content=True):
            print(f"{'/'.join(key)}  {digest}  {path}")
        return
    if args.new_directory is None or not args.replicas:
        parser.error("Configuration generation requires a new directory and both replica groups")
    groups = [selection.split("=", 1) for selection in args.replicas]
    if any(len(group) != 2 for group in groups) or len({group[0] for group in groups}) != len(groups):
        parser.error("Specify each approved system once as SYSTEM=REPLICA,REPLICA")
    make_configs(args.approved_yaml, args.new_directory, {name: value.split(",") for name, value in groups})


if __name__ == "__main__":
    main()
