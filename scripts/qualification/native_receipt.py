"""Verify the approved wheel and dependency lock inside the allocated compute task."""

import argparse
import contextlib
from hashlib import sha256
import importlib.metadata as metadata
import io
import json
import os
from pathlib import Path
from shutil import which
import subprocess
import sys
from zipfile import ZipFile

import MDAnalysis
import numpy as np
import scipy.linalg

THREAD_VARS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OPENBLAS_CORETYPE",
               "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS",
               "VECLIB_MAXIMUM_THREADS", "OMP_DYNAMIC", "MKL_DYNAMIC",
               "PYTHONHASHSEED", "SLURM_CPUS_PER_TASK", "SLURM_CPU_BIND",
               "SLURM_JOB_ID", "SLURM_PROCID", "SLURMD_NODENAME")


def run(*args):
    return subprocess.check_output(args, text=True).strip()


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def verify_installation(args):
    wheel_sha = digest(args.wheel)
    revision = run("git", "rev-parse", "HEAD")
    if revision != args.revision or wheel_sha != args.wheel_sha256:
        raise ValueError("Checkout or wheel does not match its approved identity")
    if run("git", "status", "--porcelain", "--untracked-files=no"):
        raise ValueError("Tracked checkout files differ from the approved source revision")
    packages = run(sys.executable, "-m", "pip", "freeze", "--all", "--exclude-editable")
    if sorted(packages.splitlines()) != sorted(args.packages.read_text().strip().splitlines()):
        raise ValueError("Installed packages differ from the approved lock")
    pip_check = run(sys.executable, "-m", "pip", "check")
    dist = metadata.distribution("mdscope")
    with ZipFile(args.wheel) as wheel:
        package_members = [name for name in wheel.namelist() if name.startswith("mdscope/") and not name.endswith("/")]
        if not package_members:
            raise ValueError("The wheel contains no mdscope package")
        for name in package_members:
            installed = Path(dist.locate_file(name))
            if not installed.is_file() or installed.read_bytes() != wheel.read(name):
                raise ValueError(f"Installed package differs from approved wheel: {name}")
    import mdscope
    if Path(mdscope.__file__).resolve() != Path(dist.locate_file("mdscope/__init__.py")).resolve():
        raise ValueError("The imported mdscope is not the verified wheel installation")
    return {"revision": revision, "wheel": str(args.wheel.resolve()), "wheel_sha256": wheel_sha,
            "installation": str(Path(mdscope.__file__).resolve()), "verified_wheel_members": len(package_members),
            "package_lock_sha256": digest(args.packages), "packages": packages, "pip_check": pip_check}


def native_snapshot():
    # threadpoolctl is an audit-environment tool, not a production requirement.
    try:
        from threadpoolctl import threadpool_info
    except ImportError:
        raise ValueError("Use the qualification environment with threadpoolctl to attest loaded native pools") from None
    libraries = threadpool_info()
    for library in libraries:
        library["sha256"] = digest(Path(library["filepath"]))
    configuration = io.StringIO()
    with contextlib.redirect_stdout(configuration):
        np.show_config()
        np.show_runtime()
        scipy.show_config()
    backend = which("mkdssp")
    if backend is None:
        raise ValueError("mkdssp is absent from the qualification task environment")
    return {"python": sys.version, "numpy": np.__version__, "scipy": scipy.__version__,
            "mdanalysis": MDAnalysis.__version__, "mkdssp": run(backend, "--version"),
            "mkdssp_sha256": digest(Path(backend)), "native_libraries": libraries,
            "numpy_scipy_configuration": configuration.getvalue(),
            "affinity": sorted(os.sched_getaffinity(0)), "cpu": run("lscpu"),
            "environment": {name: os.environ.get(name) for name in THREAD_VARS}}


def environment_differences(receipts):
    """Record startup and in-task discrepancies, without equating scheduler IDs with thread settings."""
    def settings(snapshot):
        return {
            **{name: snapshot[name] for name in ("python", "numpy", "scipy", "mdanalysis",
                                                 "mkdssp", "mkdssp_sha256", "affinity")},
            "cpu_identity": sorted(line for line in snapshot["cpu"].splitlines()
                                   if line.startswith(("Architecture:", "Model name:", "Flags:"))),
            "native_libraries": sorted(snapshot["native_libraries"], key=lambda lib: lib["filepath"]),
            "environment": {k: v for k, v in snapshot["environment"].items()
                            if k not in {"SLURM_JOB_ID", "SLURM_PROCID", "SLURMD_NODENAME"}},
        }

    differences = []
    reference = receipts[0]
    for index, receipt in enumerate(receipts):
        for field in ("revision", "wheel_sha256", "package_lock_sha256"):
            if receipt[field] != reference[field]:
                differences.append({"receipt": index, "field": field,
                                    "reference": reference[field], "actual": receipt[field]})
        for phase in ("before", "after"):
            baseline = settings(reference[phase])
            for field, value in settings(receipt[phase]).items():
                if value != baseline[field]:
                    differences.append({"receipt": index, "phase": phase, "field": field,
                                        "reference": baseline[field], "actual": value})
        for field in ("affinity", "environment"):
            before, after = settings(receipt["before"])[field], settings(receipt["after"])[field]
            if before != after:
                differences.append({"receipt": index, "phase": "during_task", "field": field,
                                    "reference": before, "actual": after})
    return differences


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    task = commands.add_parser("task", help="Attest and run one authorized task in the same Python process")
    task.add_argument("--wheel", type=Path, required=True)
    task.add_argument("--wheel-sha256", required=True)
    task.add_argument("--revision", required=True)
    task.add_argument("--packages", type=Path, required=True, help="Approved pip freeze --all --exclude-editable lock")
    task.add_argument("--output", type=Path, required=True)
    task.add_argument("mdscope_args", nargs=argparse.REMAINDER)
    compare = commands.add_parser("compare", help="Save any native environment discrepancies across task receipts")
    compare.add_argument("--output", type=Path, required=True)
    compare.add_argument("receipts", nargs="+", type=Path)
    args = parser.parse_args()
    if args.command == "compare":
        if len(args.receipts) < 2:
            parser.error("At least two task receipts are required")
        differences = environment_differences([json.loads(path.read_text()) for path in args.receipts])
        with args.output.open("x", encoding="utf-8") as handle:
            json.dump({"receipts": [str(path) for path in args.receipts], "differences": differences}, handle, indent=2)
            handle.write("\n")
        return bool(differences)

    cmd = args.mdscope_args
    if cmd[:1] == ["--"]:
        cmd = cmd[1:]
    if not cmd or cmd[0] not in {"execute", "statistics"}:
        parser.error("Specify an authorized mdscope execute or statistics task")
    receipt = verify_installation(args)
    receipt.update(task=cmd, before=native_snapshot())
    from mdscope.cli import main as run_mdscope

    with args.output.open("x", encoding="utf-8") as handle:
        status = None
        try:
            status = run_mdscope(cmd)
            return status
        finally:
            receipt.update(after=native_snapshot(), exit_status=status)
            json.dump(receipt, handle, indent=2)
            handle.write("\n")


if __name__ == "__main__":
    raise SystemExit(main())
