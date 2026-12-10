"""Prepare two isolated review configurations from an owner-approved canonical YAML."""

import argparse
from copy import deepcopy
from pathlib import Path

import yaml

from mdscope.config import load_config, resolve_config
from mdscope.pipeline.runner import configured_frames, replicas


def rebase(mapping, keys, source_base):
    for key in keys:
        if mapping.get(key) is not None:
            mapping[key] = str((source_base / mapping[key]).resolve())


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
            rebase(record, ("topology", "trajectory", "msd_trajectory", "fit_reference"), approved.parent)
    rebase(representative.get("fit") or {}, ("reference",), approved.parent)
    representative["project"]["output"] = "representative-results"
    topology = deepcopy(representative)
    topology["project"]["output"] = "topology-only-results"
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
    if configured_frames(left) != configured_frames(initial) or configured_frames(right) != configured_frames(initial):
        raise ValueError("Generated configurations changed the approved frame sampling")
    for top, rep in zip(replicas(left, destination), replicas(right, destination), strict=True):
        if (top.key, top.topology, top.fit_reference) != (rep.key, rep.topology, rep.fit_reference):
            raise ValueError("Generated configurations disagree on replica identities or topology/fit paths")
        for path in (top.trajectory, top.msd_trajectory):
            if path is not None and (path.exists() or path.is_symlink() or path.parent != placeholders):
                raise ValueError(f"Topology-only path is not an unstaged placeholder: {path}")
    return tuple(paths)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("approved_yaml", type=Path)
    parser.add_argument("new_directory", type=Path)
    parser.add_argument("--replicas", action="append", required=True, metavar="SYSTEM=REPLICA,REPLICA")
    args = parser.parse_args()
    groups = [selection.split("=", 1) for selection in args.replicas]
    if any(len(group) != 2 for group in groups) or len({group[0] for group in groups}) != len(groups):
        parser.error("Specify each approved system once as SYSTEM=REPLICA,REPLICA")
    make_configs(args.approved_yaml, args.new_directory, {name: value.split(",") for name, value in groups})


if __name__ == "__main__":
    main()
