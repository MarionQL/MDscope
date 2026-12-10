"""Verify the approved wheel and dependency lock inside the allocated compute task."""

import argparse
import contextlib
from hashlib import sha256
import importlib.metadata as metadata
import io
import json
import os
from pathlib import Path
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--wheel-sha256", required=True)
    parser.add_argument("--revision", required=True)
    parser.add_argument("--packages", type=Path, required=True, help="Approved pip freeze --all --exclude-editable lock")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    wheel_sha = digest(args.wheel)
    revision = run("git", "rev-parse", "HEAD")
    if revision != args.revision or wheel_sha != args.wheel_sha256:
        parser.error("Checkout or wheel does not match its approved identity")
    if run("git", "status", "--porcelain", "--untracked-files=no"):
        parser.error("Tracked checkout files differ from the approved source revision")
    packages = run(sys.executable, "-m", "pip", "freeze", "--all", "--exclude-editable")
    if sorted(packages.splitlines()) != sorted(args.packages.read_text().strip().splitlines()):
        parser.error("Installed packages differ from the approved lock")
    pip_check = run(sys.executable, "-m", "pip", "check")
    dist = metadata.distribution("mdscope")
    with ZipFile(args.wheel) as wheel:
        package_members = [name for name in wheel.namelist() if name.startswith("mdscope/") and not name.endswith("/")]
        if not package_members:
            parser.error("The wheel contains no mdscope package")
        for name in package_members:
            installed = Path(dist.locate_file(name))
            if not installed.is_file() or installed.read_bytes() != wheel.read(name):
                parser.error(f"Installed package differs from approved wheel: {name}")
    import mdscope
    if Path(mdscope.__file__).resolve() != Path(dist.locate_file("mdscope/__init__.py")).resolve():
        parser.error("The imported mdscope is not the verified wheel installation")
    # threadpoolctl is an audit-environment tool, not a production requirement.
    try:
        from threadpoolctl import threadpool_info
    except ImportError:
        parser.error("Use the qualification environment with threadpoolctl to attest loaded native pools")
    libraries = threadpool_info()
    for library in libraries:
        library["sha256"] = digest(Path(library["filepath"]))
    configuration = io.StringIO()
    with contextlib.redirect_stdout(configuration):
        np.show_config()
        np.show_runtime()
        scipy.show_config()
    receipt = {"revision": revision, "wheel": str(args.wheel.resolve()), "wheel_sha256": wheel_sha,
               "installation": str(Path(mdscope.__file__).resolve()), "verified_wheel_members": len(package_members),
               "package_lock_sha256": digest(args.packages), "packages": packages, "pip_check": pip_check,
               "python": sys.version, "numpy": np.__version__, "scipy": scipy.__version__,
               "mdanalysis": MDAnalysis.__version__, "mkdssp": run("mkdssp", "--version"),
               "native_libraries": libraries, "numpy_scipy_configuration": configuration.getvalue(),
               "affinity": sorted(os.sched_getaffinity(0)), "cpu": run("lscpu"),
               "environment": {name: os.environ.get(name) for name in THREAD_VARS}}
    with args.output.open("x", encoding="utf-8") as handle:
        json.dump(receipt, handle, indent=2)
        handle.write("\n")


if __name__ == "__main__":
    main()
