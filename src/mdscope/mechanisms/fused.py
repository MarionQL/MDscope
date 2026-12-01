"""Independently persisted scientific measurements in one compatible source-frame pass."""
from __future__ import annotations

import json
import re
import time
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copy2

import MDAnalysis as mda
import numpy as np
from ..core.progress import track
from .residue_occlusion import OCCLUSION_FILE, residue_environment_pending
import pandas as pd
from MDAnalysis.lib.distances import minimize_vectors

from ..config import time_ps
from ..config.mechanisms import cohort_comparisons_requested, legacy_mechanisms, mechanism_names, mechanism_settings, measurement_identity
from ..contracts.outputs import MECHANISM_ANALYSES, MECHANISM_COMPANIONS
from ..core.lipid_geometry import aligned_leaflets, circular_axis_mean
from ..core.persistence import atomic_json, atomic_npz, atomic_parquet, atomic_parquet_parts, ensure_dir, publish_directory
from . import (glycan_conformation, helix_geometry, local_membrane, molecular_contacts,
               molecular_distributions, motif_environment, protein_interface)
from .geometry import _box, _center, _composition_enrichment, _vector
from .measurement_context import MechanismMeasurements
from .motif_residence import summarize_intermittent_residence, summarize_lipid_residence
from .protomer_contacts import summarize_interprotomer_contacts
from .molecular_cohorts import pool_molecular_cohorts

MEASURE = {module.__name__.rsplit('.', 1)[1]: module.measure for module in (
    helix_geometry, protein_interface, glycan_conformation, motif_environment,
    local_membrane, molecular_contacts, molecular_distributions,
)}


class FusedMechanisms(MechanismMeasurements):
    def __init__(self, universe, cfg, repout, *, names=None, cache_dir=None):
        names = tuple(mechanism_names(cfg) if names is None else names)
        super().__init__(universe, cfg, repout, names=names, cache_dir=cache_dir)
        self.legacy = legacy_mechanisms(cfg)
        self.names = tuple(name for name in MECHANISM_ANALYSES if name in names)
        self.component_rows = defaultdict(list)

    def update(self, ts, frame_index):
        started = time.perf_counter()
        box = _box(self.u) if self.has_membrane else self.u.dimensions
        t = time_ps(ts, frame_index, self.cfg)
        frame = {"box": box, "time_ps": t}
        centers = {k: _center(g, box) for k, g in self.tm.items()}
        frame["tm_centers"] = centers
        if len(centers) == 2:
            a, b = centers.values()
            frame["midpoint"] = a + .5 * _vector(a, b, box)
        else:
            frame["midpoint"] = _center(self.protein, box)
        if self.has_membrane:
            anchors = self.tracker.positions()
            leaf, changed = aligned_leaflets(anchors[:, 2], box[2], self.initial_leaf)
            upper_z = lower_z = mid_z = None
            if self.needs_surface:
                upper_z = circular_axis_mean(anchors[leaf & self.surface_mask, 2], box[2])
                lower_z = circular_axis_mean(anchors[~leaf & self.surface_mask, 2], box[2])
                mid_z = lower_z + .5 * _vector([0., 0., lower_z], [0., 0., upper_z], box)[2]
            dxy = minimize_vectors(anchors - frame["midpoint"], box)[:, :2]
            frame.update(anchors=anchors, leaf=leaf, upper_z=upper_z, lower_z=lower_z,
                         mid_z=mid_z, dxy=dxy, local=np.linalg.norm(dxy, axis=1) <= self.local_A)
        else:
            changed = 0
        if self.interprotomer is not None:
            pairs, residues = self.interprotomer.frame(box, t)
            frame["pair_frame"] = pairs
            self.rows["interprotomer_pairs"].append(pairs)
            self.rows["interprotomer_residues"].append(residues)
        all_values = {"time_ps": t}
        # Motif contacts precede the molecular reducer so the expensive query is reused.
        for name in ("helix_geometry", "protein_interface", "glycan_conformation",
                     "residue_environment", "motif_environment", "local_membrane",
                     "molecular_contacts", "molecular_distributions"):
            if name not in self.names:
                continue
            row = {"time_ps": t}
            if name == "residue_environment":
                self.rows["residue_occlusion"].append(self.residue_occlusion.frame(box))
            else:
                MEASURE[name](self, frame, row)
            if name == "molecular_distributions":
                row["sdc4_lipid_leaflet_changes"] = changed
            self.component_rows[name].append(row)
            all_values.update(row)
        self.rows["timeseries"].append(all_values if self.legacy else {"time_ps": t})
        self.frame_count += 1
        self.timings["compute"] += time.perf_counter() - started

    def directory(self, name):
        return self.repout / "extensions" / name

    def flush(self, part):
        started = time.perf_counter()
        times = [row["time_ps"] for row in self.rows["timeseries"]]
        if not times:
            return
        for name in self.names:
            folder = ensure_dir(self.cache / name)
            atomic_parquet(folder / f"part-{part:06d}.parquet", pd.DataFrame(self.component_rows[name]))
            self.component_rows[name].clear()
            if name == "residue_environment":
                atomic_parquet(folder / f"residue-occlusion-{part:06d}.parquet",
                               self.residue_occlusion.table(times, self.rows["residue_occlusion"]))
                self.rows["residue_occlusion"].clear()
            elif name == "protein_interface" and self.interprotomer is not None:
                for key, prefix in (("interprotomer_pairs", "interprotomer-pairs"),
                                    ("interprotomer_residues", "interprotomer-residues")):
                    atomic_parquet(folder / f"{prefix}-{part:06d}.parquet", pd.concat(self.rows[key], ignore_index=True))
                    self.rows[key].clear()
            elif name == "molecular_contacts" and self.motif_lipid_residence_enabled:
                schemas = {
                    "residue-contacts": ("lipid_residue_contacts", ["time_ps", "region", "topology_residue_index", "lipid_molecule_id", "species", "leaflet"]),
                    "specificity": ("lipid_specificity", ["time_ps", "region", "species", "leaflet", "moiety", "contacted_molecules", "locally_contacted_molecules", "available_molecules", "locally_available_molecules", "local_accessible_area_nm2", "local_number_density_per_nm2", "min_contact_distance_A", "contact_fraction"]),
                    "residence": ("lipid_residence", ["time_ps", "motif", "molecule_id", "species"]),
                }
                for prefix, (key, columns) in schemas.items():
                    atomic_parquet(folder / f"{prefix}-{part:06d}.parquet", pd.DataFrame(self.rows[key], columns=columns))
                    self.rows[key].clear()
            elif name == "molecular_distributions":
                atomic_npz(folder / f"map-{part:06d}.npz", counts=self.map_counts,
                           baselines=self.map_baselines, nframes=np.asarray(self.map_frames, int))
                self.map_counts.fill(0); self.map_baselines.fill(0); self.map_frames = 0
        self.rows["timeseries"].clear()
        self.timings["chunk_write"] += time.perf_counter() - started

    def prune_from(self, part):
        for name in self.names:
            for path in (self.cache / name).glob("*"):
                match = re.search(r"-(\d+)\.(?:parquet|npz)$", path.name)
                if match and int(match.group(1)) >= part:
                    path.unlink()

    def finalize(self):
        started = time.perf_counter()
        result = {}
        for name in self.names:
            folder = self.cache / name
            parts = sorted(folder.glob("part-*.parquet"))
            if not parts:
                raise ValueError(f"No {name} frames were processed")
            df = pd.concat((pd.read_parquet(p) for p in parts), ignore_index=True)
            if df.empty or not np.isfinite(df.time_ps).all() or not df.time_ps.is_unique or not df.time_ps.is_monotonic_increasing:
                raise ValueError(f"{name}: invalid sampled time grid")
            # Companions are prepared first; the primary is the completion boundary.
            with TemporaryDirectory(dir=ensure_dir(self.repout), prefix=f".publish-{name}-") as scratch:
                out = Path(scratch)
                if name == "protein_interface" and self.interprotomer is not None:
                    summarize_interprotomer_contacts(out,
                        [folder / p.name.replace("part-", "interprotomer-pairs-") for p in parts],
                        [folder / p.name.replace("part-", "interprotomer-residues-") for p in parts], df.time_ps.to_numpy())
                elif name == "residue_environment":
                    companions = [folder / p.name.replace("part-", "residue-occlusion-") for p in parts]
                    for part, companion in zip(parts, companions):
                        data = pd.read_parquet(companion)
                        times = pd.read_parquet(part).time_ps.to_numpy()
                        if (not np.array_equal(data.time_ps, np.repeat(times, len(self.residue_occlusion.resindices)))
                                or not np.array_equal(data.topology_residue_index, np.tile(self.residue_occlusion.resindices, len(times)))):
                            raise ValueError("Residue environment chunks disagree on frame/residue identities")
                    atomic_parquet_parts(out / "residue_occlusion.parquet", companions)
                elif name == "molecular_distributions":
                    counts, baselines, nframes = np.zeros_like(self.map_counts), np.zeros_like(self.map_baselines), 0
                    for path in sorted(folder.glob("map-*.npz")):
                        with np.load(path, allow_pickle=False) as data:
                            counts += data["counts"]; baselines += data["baselines"]; nframes += int(data["nframes"])
                    if nframes != len(df):
                        raise ValueError("Lipid density map frame count disagrees with scalar timeseries")
                    density = counts / nframes / (self.edges[1]-self.edges[0])**2 * 100.
                    bulk = baselines / nframes * 100.
                    fold = np.divide(density, bulk[:, None, None], out=np.full_like(density, np.nan), where=bulk[:, None, None] > 0)
                    atomic_npz(out / "lipid_density_maps.npz", counts=counts, density_per_nm2=density,
                               enrichment_fold=fold, bulk_density_per_nm2=bulk,
                               species=np.asarray([x[0] for x in self.map_names], str),
                               leaflet=np.asarray([x[1] for x in self.map_names], str),
                               x_edges_A=self.edges, y_edges_A=self.edges, nframes=np.asarray(nframes, int))
                elif name == "glycan_conformation":
                    conditioned = []
                    for chain in self.hs:
                        prefix = f"sdc4_hs_{chain}_"
                        for state, sub in df.groupby(prefix + "membrane_contact_state"):
                            item = dict(hs_chain=chain, membrane_contact_state=int(state), frames=len(sub),
                                        hydration_water_per_heavy_atom_mean=float(sub[prefix+"hydration_water_per_heavy_atom"].mean()))
                            item.update({f"ion_{ion}_count_mean": float(sub[prefix+f"ion_{ion}_count"].mean()) for ion in self.ions})
                            conditioned.append(item)
                    atomic_parquet(out / "hs_conditioned_solvation.parquet", pd.DataFrame(conditioned, columns=[
                        "hs_chain", "membrane_contact_state", "frames", "hydration_water_per_heavy_atom_mean",
                        *[f"ion_{ion}_count_mean" for ion in self.ions]]))
                elif name == "motif_environment":
                    df = motif_environment.add_saved_sasa(df, self.repout, self.spec, self.motifs)
                elif name == "local_membrane":
                    identities = [col for col in df if col.endswith(("_nearest_lipid_atom_index", "_nearest_lipid_molecule_id", "_nearest_lipid_species"))]
                    if identities:
                        atomic_parquet(out / "residue_surface_sites.parquet", df[["time_ps", *[c for c in df if c.startswith("sdc4_surface_site_")]]])
                        df = df.drop(columns=identities)
                elif name == "molecular_contacts" and self.motif_lipid_residence_enabled:
                    self.finalize_contacts(out, folder, df.time_ps.to_numpy())
                atomic_json(out / "selection_audit.json", {**self.audit, "analysis": name, "settings": self.spec, "identity": measurement_identity(self.cfg, name), "schema_version": 1})
                atomic_parquet(out / "timeseries.parquet", df)
                with publish_directory(out, self.directory(name),
                                       self.repout / ".archives/mechanisms", name):
                    pass
            result[name] = {"frames": len(df)}
        self.timings["finalize"] += time.perf_counter() - started
        if self.legacy:
            self.publish_legacy()
        return result

    def finalize_contacts(self, out, folder, times):
        events = pd.concat((pd.read_parquet(p) for p in sorted(folder.glob("residence-*.parquet"))), ignore_index=True)
        atomic_parquet(out / "motif_lipid_contact_events.parquet", events)
        atomic_parquet(out / "motif_lipid_residence.parquet", summarize_lipid_residence(events, times))
        atomic_parquet(out / "motif_lipid_residence_intermittent.parquet", summarize_intermittent_residence(events, times, gap_frames=1))
        data = pd.concat((pd.read_parquet(p) for p in sorted(folder.glob("specificity-*.parquet"))), ignore_index=True)
        data["local_composition_enrichment"] = _composition_enrichment(data, "locally_available_molecules")
        data["matched_local_composition_enrichment"] = _composition_enrichment(data, "locally_available_molecules", contact_column="locally_contacted_molecules")
        numerator, denominator = data.locally_contacted_molecules.to_numpy(float), data.locally_available_molecules.to_numpy(float)
        data["matched_local_contact_fraction"] = np.divide(numerator, denominator, out=np.full(len(data), np.nan), where=denominator > 0)
        if np.any(numerator > denominator):
            raise ValueError("Local contact count exceeds matched local population")
        data["composition_enrichment"] = _composition_enrichment(data, "available_molecules")
        atomic_parquet(out / "lipid_region_specificity.parquet", data)
        if cohort_comparisons_requested(self.spec):
            atomic_parquet(out / "ceramide_scaffold_pooled.parquet", pool_molecular_cohorts(data, cohorts=self.spec.get("cohorts"), moieties=self.spec.get("cohort_moieties")))
        atomic_parquet_parts(out / "lipid_residue_contacts.parquet", sorted(folder.glob("residue-contacts-*.parquet")))

    def publish_legacy(self):
        """Public legacy YAML/output adapter; numerical work has independent owners."""
        out = ensure_dir(self.repout / "extensions/sdc4_mechanisms")
        tables = []
        for name in self.names:
            directory = self.directory(name)
            tables.append(pd.read_parquet(directory / "timeseries.parquet"))
            for filename in (*MECHANISM_COMPANIONS[name], "residue_surface_sites.parquet", "ceramide_scaffold_pooled.parquet"):
                path = directory / filename
                if path.is_file():
                    copy2(path, out / filename)
        frame = tables[0]
        for table in tables[1:]:
            frame = frame.merge(table, on="time_ps", validate="one_to_one")
        atomic_parquet(out / "timeseries.parquet", frame)
        atomic_json(out / "selection_audit.json", self.audit)
        atomic_json(out / "timings.json", {"frames_this_invocation": self.frame_count, "compute_seconds": dict(self.timings)})


def build_mechanism_observers(universe, cfg, repout, *, names=None, cache_dir=None):
    """Share preparation and intermediate queries only for identical effective settings."""
    names = mechanism_names(cfg) if names is None else tuple(names)
    groups = {}
    for name in names:
        spec = mechanism_settings(cfg, name)
        key = json.dumps(spec, sort_keys=True)
        groups.setdefault(key, []).append(name)
    observers = []
    for index, (key, members) in enumerate(groups.items()):
        effective = dict(cfg)
        effective["selections"] = {**cfg.get("selections", {}), "mechanisms": json.loads(key)}
        # One group receives only its requested work, never disabled siblings.
        observer = FusedMechanisms(universe, effective if not legacy_mechanisms(cfg) else cfg, repout,
                                   names=members, cache_dir=(Path(cache_dir) / str(index) if cache_dir is not None else None))
        observers.append(observer)
    return observers


def run_mechanisms(rep, cfg, repout):
    """Standalone fallback with scratch chunks independent of stream checkpoints."""
    if not mechanism_names(cfg):
        return {}
    u = mda.Universe(str(rep.topology), str(rep.trajectory))
    try:
        tr = cfg["trajectory"]
        start = 0 if tr.get("start") is None else int(tr["start"])
        u.trajectory[start]
        chunk = max(1, int(tr.get("chunk_frames", 1000)))
        with TemporaryDirectory(dir=ensure_dir(Path(repout)), prefix=".sdc4-recovery-") as scratch:
            observer = FusedMechanisms(u, cfg, repout, cache_dir=scratch)
            observer.prune_from(0)
            frames = u.trajectory[slice(tr.get("start"), tr.get("stop"), int(tr["stride"]))]
            count = 0
            for count, ts in enumerate(track(
                frames, total=len(frames), desc=f"{rep.system}/{rep.label}: SDC4 mechanisms",
                enabled=cfg.get("progress", {}).get("enabled", True),
            ), start=1):
                observer.update(ts, count - 1)
                if count % chunk == 0:
                    observer.flush((count - 1) // chunk)
            if count % chunk:
                observer.flush(count // chunk)
            return observer.finalize()


    finally:
        u.trajectory.close()


def complete_residue_occlusion(rep, cfg, repout):
    """Replay the saved SDC4 frame grid for the new observable only."""
    if not mechanism_names(cfg):
        raise ValueError("Residue occlusion requires an enabled sdc4_mechanisms configuration")
    out = Path(repout) / "extensions/sdc4_mechanisms"
    path = out / OCCLUSION_FILE
    spec = cfg["analyses"]["sdc4_mechanisms"]
    if not residue_environment_pending(path, spec):
        raise FileExistsError(f"Residue environment already exists: {path}")
    existing = pd.read_parquet(path) if path.exists() else None
    expected = pd.read_parquet(out / "timeseries.parquet", columns=["time_ps"])["time_ps"]
    u = mda.Universe(str(rep.topology), str(rep.trajectory))
    try:
        tr = cfg["trajectory"]
        frames = u.trajectory[slice(tr.get("start"), tr.get("stop"), int(tr["stride"]))]
        if not len(frames) or len(frames) != len(expected):
            raise ValueError("Trajectory frame count does not match the saved SDC4 timeseries")
        frames[0]
        observer = FusedMechanisms(u, cfg, repout, names=("residue_environment",)).residue_occlusion
        fractions = []
        collect = observer.frame if existing is None else observer.water_frame
        for index, ts in enumerate(track(
            frames, total=len(frames), desc=f"{rep.system}/{rep.label}: residue occlusion",
            enabled=cfg.get("progress", {}).get("enabled", True),
        )):
            if time_ps(ts, index, cfg) != expected.iat[index]:
                raise ValueError("Trajectory times do not match the saved SDC4 timeseries")
            fractions.append(collect(_box(u)))
        if existing is None:
            existing = observer.table(expected, fractions)
        else:
            residues = len(observer.resindices)
            if (not np.array_equal(existing["time_ps"], np.repeat(expected, residues))
                    or not np.array_equal(existing["topology_residue_index"],
                                          np.tile(observer.resindices, len(expected)))
                    or not existing["contact_cutoff_A"].eq(observer.cutoff).all()):
                raise ValueError("Saved residue occlusion has a different frame grid, residue selection or cutoff")
            observer.add_water(existing, np.concatenate(fractions))
        atomic_parquet(path, existing)
        canonical = Path(repout) / "extensions/residue_environment" / OCCLUSION_FILE
        if canonical.is_file() and canonical != path:
            atomic_parquet(canonical, existing)
        return path

    finally:
        u.trajectory.close()


class MechanismObservers:
    """Lifecycle composition for compatible groups with distinct option overrides."""
    def __init__(self, universe, cfg, repout):
        self.observers = build_mechanism_observers(universe, cfg, repout)

    def update(self, ts, frame_index):
        for observer in self.observers:
            observer.update(ts, frame_index)

    def flush(self, part):
        for observer in self.observers:
            observer.flush(part)

    def prune_from(self, next_part):
        for observer in self.observers:
            observer.prune_from(next_part)

    def finalize(self):
        result = {}
        for observer in self.observers:
            result.update(observer.finalize())
        return result
