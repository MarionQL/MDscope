"""Pinned short-release mechanism parity, CPU/RSS and coverage checks.

Measure a reference checkout with its own maintained YAML, then measure this
checkout with --compare REFERENCE_OUTPUT. Run sequentially with the same CPU
and BLAS limits. Three frames are a software regression, not convergence or a
production performance benchmark. No trajectory inference or figures run here.
"""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import resource
import time

import MDAnalysis as mda
import numpy as np
import pandas as pd


def compare(reference, current):
    from mdscope.core.mechanism_products import mechanism_product, read_mechanism_timeseries
    result = {}
    for system in ("carb", "nocarb"):
        old = reference / system / "extensions/sdc4_mechanisms"
        new = current / system
        legacy = pd.read_parquet(old / "timeseries.parquet")
        values = read_mechanism_timeseries(new)
        pd.testing.assert_frame_equal(legacy, values[list(legacy)], check_like=True,
                                      check_exact=False, rtol=1e-10, atol=1e-10)
        compared = 1
        for path in sorted(old.glob("*.parquet")):
            if path.name == "timeseries.parquet":
                continue
            a, b = pd.read_parquet(path), pd.read_parquet(mechanism_product(new, path.name))
            if path.name == "lipid_region_specificity.parquet":
                keys = ["time_ps", "region", "species", "leaflet", "moiety"]
                # New outputs omit chemically inapplicable moiety/species
                # combinations; measured zero contacts for applicable sites stay.
                a = a.merge(b[keys], on=keys, validate="one_to_one")
                a, b = a.sort_values(keys).reset_index(drop=True), b.sort_values(keys).reset_index(drop=True)
            pd.testing.assert_frame_equal(a, b, check_like=True, check_exact=False, rtol=1e-10, atol=1e-10)
            compared += 1
        maps = mechanism_product(new, "lipid_density_maps.npz")
        with np.load(old / maps.name) as a, np.load(maps) as b:
            assert set(a.files) == set(b.files)
            for key in a.files:
                np.testing.assert_array_equal(a[key], b[key])
        result[system] = {"legacy_timeseries_columns": len(legacy.columns),
                          "legacy_scalar_columns": len(legacy.columns) - int("time_ps" in legacy),
                          "compared_parquet_products": compared, "map_arrays_exact": True}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="synd4_full_mechanisms.yaml")
    parser.add_argument("--data", type=Path, default=Path(os.environ.get("MDSCOPE_REAL_DATA", "examples/data/short")))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--compare", type=Path)
    parser.add_argument("--frames", type=int, default=3)
    args = parser.parse_args()
    if args.frames < 1:
        parser.error("--frames must be positive")
    from mdscope.config import load_config
    cfg = load_config(args.config, check_paths=False)
    old = importlib.util.find_spec("mdscope.systems.sdc4.mechanisms") is not None
    if old:
        from mdscope.systems.sdc4.mechanisms import SDC4Mechanisms as Observer
    else:
        from mdscope.mechanisms.fused import MechanismObservers as Observer
    pins = dict(line.split()[::-1] for line in (Path(__file__).parents[1] / "data/short_release_data.sha256").read_text().splitlines())
    evidence = {"source": "legacy" if old else "independent", "frames_per_system": args.frames,
                "input_sha256": {}, "systems": {}}
    for system in ("carb", "nocarb"):
        files = [args.data / f"{system}-sdc4-step7_production.tpr", args.data / f"{system}-sdc4-rep1_test.xtc"]
        for path in files:
            with path.open('rb') as handle:
                digest = hashlib.file_digest(handle, 'sha256').hexdigest()
            if digest != pins[path.name]:
                raise ValueError(f"Pinned input checksum mismatch: {path}")
            evidence["input_sha256"][path.name] = digest
        universe = mda.Universe(*map(str, files))
        try:
            universe.trajectory[0]
            wall, cpu = time.perf_counter(), time.process_time()
            observer = Observer(universe, cfg, args.output / system)
            prepared = time.process_time()
            count = 0
            for count, ts in enumerate(universe.trajectory[:args.frames], 1):
                observer.update(ts, count-1)
            observed = time.process_time()
            observer.flush(0)
            observer.finalize()
            evidence["systems"][system] = {"frames": count,
                "wall_seconds": time.perf_counter()-wall, "cpu_seconds": time.process_time()-cpu,
                "preparation_cpu_seconds": prepared-cpu, "measurement_cpu_seconds": observed-prepared,
                "peak_rss_KiB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
            print(system, evidence["systems"][system], flush=True)
        finally:
            universe.trajectory.close()
    if args.compare:
        evidence["parity"] = compare(args.compare, args.output)
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "evidence.json").write_text(json.dumps(evidence, indent=2)+"\n")
    print("MECHANISM DECOMPOSITION CHECK PASS", flush=True)


if __name__ == "__main__":
    main()
