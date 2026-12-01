"""Fused water coordination of glycan sugars, protein residues and membrane sites."""

from ..config.mechanisms import mechanism_settings
from pathlib import Path

import numpy as np
import pandas as pd
from MDAnalysis.lib.distances import capped_distance

from ..contracts.outputs import (
    GLYCAN_ATTACHMENTS_FILE,
    HYDRATION_AGGREGATE_COLUMNS,
    HYDRATION_ATTACHMENT_COLUMNS,
    HYDRATION_COUNT_COLUMNS,
    HYDRATION_TARGET_COLUMNS,
)
from ..core.glycans import glycan_definition, glycan_sugars
from ..core.persistence import atomic_parquet, atomic_parquet_parts
from ..core.sequence import sequence_chain_label
from .solvation import unique_target_solvent_pairs

ATTACHMENTS = GLYCAN_ATTACHMENTS_FILE


def temporal_hydration_profiles(repout, cfg, expected_times=None):
    """Per-sugar unique-water profiles from the independently selected glycans."""
    spec = cfg.get("analyses", {}).get("hydration", {})
    compartments = spec.get("glycans") or []
    if not spec.get("enabled") or not compartments:
        return {}
    directory = Path(repout) / "extensions/hydration"
    rows = pd.read_parquet(directory / "counts.parquet")
    metadata = pd.read_parquet(directory / "target_metadata.parquet")
    metadata = metadata.loc[metadata.compartment.isin(compartments)]
    if set(metadata.compartment) != set(compartments) or not metadata.water_cutoff_A.eq(float(spec.get("cutoff_A", 3.5))).all():
        raise ValueError("Hydration glycan populations or cutoffs changed")
    keys = ["compartment", "target_id"]
    rows = rows.loc[rows.compartment.isin(compartments)]
    expected_targets = pd.MultiIndex.from_frame(metadata[keys])
    observed_targets = pd.MultiIndex.from_frame(rows[keys].drop_duplicates())
    if (metadata.duplicated(keys).any() or rows.empty
            or len(expected_targets.difference(observed_targets))
            or len(observed_targets.difference(expected_targets))
            or rows.duplicated(["time_ps", *keys]).any()):
        raise ValueError("Incomplete or duplicate hydration glycan target coverage")
    if not rows.water_cutoff_A.eq(float(spec.get("cutoff_A", 3.5))).all():
        raise ValueError("Hydration measurement cutoffs disagree with configuration/metadata")
    times = np.sort(rows.time_ps.unique()).astype(float)
    if (not np.isfinite(times).all()
            or (expected_times is not None and not np.array_equal(times, expected_times))
            or rows.groupby(keys).size().ne(len(times)).any()):
        raise ValueError("Incomplete hydration glycan frame/target coverage")
    rows = rows.merge(metadata[[*keys, "chain", "sugar_position", "resname"]],
                      on=keys, how="left", validate="many_to_one")
    out = {}
    for compartment in compartments:
        selected = rows.loc[rows.compartment.eq(compartment)]
        for chain in selected.chain.unique():
            group = selected.loc[selected.chain.eq(chain)]
            matrix = group.pivot(index="time_ps", columns=["sugar_position", "resname"], values="water_count").sort_index(axis=1)
            times, values = matrix.index.to_numpy(float), matrix.to_numpy(float)
            if (not len(times) or not np.isfinite(times).all() or not np.isfinite(values).all()
                    or np.any(values < 0) or np.any(np.diff(times) <= 0)
                    or (expected_times is not None and not np.array_equal(times, expected_times))):
                raise ValueError("Invalid hydration glycan frame grid or counts")
            out[f"hydration_water_by_position__{compartment}__{chain}"] = {
                "times": times, "values": values, "reducer": "mean",
                "positions": np.asarray([pos for pos, _ in matrix.columns]),
                "labels": np.asarray([f"{pos}:{kind}" for pos, kind in matrix.columns]),
            }
            types = matrix.columns.get_level_values("resname")
            labels = sorted(set(types))
            out[f"hydration_water_by_sugar_type__{compartment}__{chain}"] = {
                "times": times, "reducer": "mean", "positions": np.arange(len(labels)),
                "values": np.column_stack([matrix.loc[:, types == kind].mean(axis=1) for kind in labels]),
                "labels": np.asarray([f"{kind} ({','.join(str(pos) for pos, name in matrix.columns if name == kind)})" for kind in labels]),
            }
    return out


class HydrationObserver:
    """Fused, restartable hydration counts for HS, protein, and membrane sites.

    A target is an individual HS sugar, protein residue or selected membrane
    residue. Aggregate counts are unions of water identities, never sums of
    target counts. All distances are in Å and frame times in ps.
    """

    TARGET_COLUMNS = HYDRATION_TARGET_COLUMNS
    COUNT_COLUMNS = HYDRATION_COUNT_COLUMNS
    AGGREGATE_COLUMNS = HYDRATION_AGGREGATE_COLUMNS
    ATTACHMENT_COLUMNS = HYDRATION_ATTACHMENT_COLUMNS

    def __init__(self, universe, cfg, repout, *, cache_dir=None):
        self.u, self.cfg, self.repout = universe, cfg, Path(repout)
        self.cache = Path(cache_dir) if cache_dir is not None else self.repout / "cache" / "hydration"
        analyses = cfg.get("analyses", {})
        spec = analyses.get("hydration", {})
        hs_spec = mechanism_settings(cfg)
        if not spec.get("enabled", False):
            raise ValueError("HydrationObserver requires an enabled hydration analysis")
        water_sel = (spec.get("water_oxygen_selection")
                     or hs_spec.get("water_oxygen_selection")
                     or analyses.get("solvation", {}).get("water_selection"))
        if not water_sel:
            raise ValueError("Hydration requires water_oxygen_selection")
        self.water = universe.select_atoms(water_sel)
        if not len(self.water) or len(np.unique(self.water.resindices)) != len(self.water):
            raise ValueError("Hydration requires exactly one oxygen per water molecule")
        self.targets = []
        self.site_indices = []
        self.site_owner = []
        self.groups = {}
        cutoff = float(spec.get("cutoff_A", 3.5))
        if not np.isfinite(cutoff) or cutoff <= 0:
            raise ValueError("hydration.cutoff_A must be finite and positive")
        definitions = cfg.get("selections", {}).get("glycans", {})
        glycans = [(name, glycan_definition(definitions, name), cutoff)
                   for name in spec.get("glycans") or ()]
        self.attachments = []
        for compartment, definition, glycan_cutoff in glycans:
            sugars, sites, owners, attachments = glycan_sugars(universe, definition)
            for i, row in sugars.iterrows():
                position = int(row.sugar_position)
                target = self._add(compartment, f"{row.chain}:{position}", row.chain,
                                   position, row.sugar_type, int(row.sugar_resid),
                                   int(row.topology_residue_index),
                                   sites.indices[owners == i], glycan_cutoff)
                self._group(compartment, "chain", row.chain, target)
                self._group(compartment, "sugar_type", f"{row.chain}:{row.sugar_type}", target)
                self._group(compartment, "total", "all", target)
            for chain, atom in sorted((chain, atoms[0]) for chain, atoms in attachments.items()):
                residues = sugars.loc[sugars.chain.eq(chain)]
                self.attachments.append(dict(
                    compartment=compartment, chain=chain,
                    protein_chain=sequence_chain_label(atom), protein_resid=int(atom.resid),
                    protein_resname=str(atom.resname), protein_atom=str(atom.name),
                    protein_atom_index=int(atom.index),
                    protein_topology_residue_index=int(atom.resindex),
                    n_sugars=len(residues),
                    sugar_types=",".join(residues.sugar_type.astype(str))))

        if spec.get("include_protein", True):
            protein_sel = spec.get("protein_selection") or cfg.get("selections", {}).get("protein", "protein")
            protein = universe.select_atoms(protein_sel).select_atoms("not name H*")
            if not len(protein):
                raise ValueError("Hydration protein selection has no heavy atoms")
            for res in protein.residues:
                atoms = protein[protein.resindices == res.ix]
                target = self._add("protein", str(res.ix), "", -1, res.resname,
                                   int(res.resid), int(res.ix), atoms.indices, cutoff)
                self._group("protein", "total", "all", target)
        membrane_sel = (spec.get("membrane_selection")
                        or hs_spec.get("lipid_contact_selection")
                        or analyses.get("membrane", {}).get("headgroup_selection"))
        if spec.get("include_membrane", True) and membrane_sel:
            membrane = universe.select_atoms(membrane_sel).select_atoms("not name H*")
            if not len(membrane):
                raise ValueError("Hydration membrane selection has no heavy atoms")
            for res in membrane.residues:
                atoms = membrane[membrane.resindices == res.ix]
                target = self._add("membrane", str(res.ix), "", -1, res.resname,
                                   int(res.resid), int(res.ix), atoms.indices, cutoff)
                self._group("membrane", "lipid_type", res.resname, target)
                self._group("membrane", "total", "all", target)
        if not self.targets:
            raise ValueError("Hydration selected no targets")
        # Selecting glycans as membrane residues, or one chain in two glycan
        # definitions, would corrupt totals: compartments must be disjoint.
        compartment_of_atom = {}
        for atom, owner in zip(self.site_indices, self.site_owner):
            compartment = self.targets[owner]["compartment"]
            previous = compartment_of_atom.setdefault(atom, compartment)
            if previous != compartment:
                raise ValueError(
                    "Hydration glycan, protein and membrane target selections overlap")
        if set(self.water.indices).intersection(self.site_indices):
            raise ValueError("Hydration targets overlap water selection")
        self.sites = universe.atoms[self.site_indices]
        self.owner = np.asarray(self.site_owner, dtype=np.intp)
        self.cutoffs = np.asarray([r["water_cutoff_A"] for r in self.targets], float)
        self.rows, self.aggregate_rows = [], []
        self.frames = 0
        self.last_time = None

    def _add(self, compartment, identity, chain, position, resname, resid,
             resindex, indices, cutoff):
        if not len(indices):
            raise ValueError(f"Hydration target {compartment}/{identity} is empty")
        target = len(self.targets)
        self.targets.append(dict(compartment=compartment, target_id=str(identity),
            chain=str(chain), sugar_position=int(position), resname=str(resname),
            resid=int(resid), topology_residue_index=int(resindex),
            n_sites=len(indices), water_cutoff_A=float(cutoff)))
        self.site_indices.extend(map(int, indices))
        self.site_owner.extend([target] * len(indices))
        return target

    def _group(self, compartment, level, group_id, target):
        self.groups.setdefault((compartment, level, str(group_id)), []).append(target)

    def update(self, ts, frame_index, time_ps):
        box = ts.dimensions
        if (box is None or np.asarray(box).shape != (6,)
                or not np.isfinite(box).all() or np.any(np.asarray(box) <= 0)):
            raise ValueError(f"Invalid hydration periodic box at frame {ts.frame}")
        if not np.isfinite(time_ps) or (
                self.last_time is not None and time_ps <= self.last_time):
            raise ValueError("Hydration requires finite, increasing sampled frame times")
        self.last_time = float(time_ps)
        pairs, distances = capped_distance(
            self.sites.positions, self.water.positions, float(self.cutoffs.max()),
            box=box, method="nsgrid", return_distances=True)
        if len(pairs):
            owners = self.owner[pairs[:, 0]]
            valid = distances <= self.cutoffs[owners]
            target_ids = owners[valid]
            water_ids = pairs[valid, 1]
        else:
            target_ids = np.empty(0, dtype=np.intp)
            water_ids = np.empty(0, dtype=np.intp)
        counts, unique_pairs = unique_target_solvent_pairs(
            target_ids, water_ids, len(self.targets))
        frame = int(frame_index)
        t = float(time_ps)
        self.rows.extend((frame, t, target["compartment"], target["target_id"],
                          int(counts[i]), target["water_cutoff_A"], target["n_sites"],
                          float(counts[i]) / target["n_sites"])
                         for i, target in enumerate(self.targets))
        for (compartment, level, label), indices in self.groups.items():
            # A water shared by two targets belongs to the union only once.
            mask = np.isin(unique_pairs[:, 0], indices)
            n_unique = len(np.unique(unique_pairs[mask, 1]))
            n_sites = sum(self.targets[i]["n_sites"] for i in indices)
            self.aggregate_rows.append(
                (frame, t, compartment, level, label, len(indices),
                 n_unique, float(self.cutoffs[indices[0]]), n_sites,
                 n_unique / n_sites))
        self.frames += 1

    def flush(self, part):
        from ..core.persistence import ensure_dir
        cache = ensure_dir(self.cache)
        for name, rows, columns in (
            ("counts", self.rows, self.COUNT_COLUMNS),
            ("aggregates", self.aggregate_rows, self.AGGREGATE_COLUMNS),
        ):
            if rows:
                atomic_parquet(cache / f"{name}-{part:06d}.parquet",
                               pd.DataFrame(rows, columns=columns))
                rows.clear()

    def prune_from(self, part):
        cache = self.cache
        for path in cache.glob("*.parquet"):
            try:
                number = int(path.stem.rsplit("-", 1)[1])
            except (IndexError, ValueError):
                continue
            if number >= part:
                path.unlink()

    def finalize(self):
        cache = self.cache
        dest = self.repout / "extensions" / "hydration"
        products = [(dest / output, sorted(cache.glob(f"{name}-*.parquet")))
                    for name, output in (("counts", "counts.parquet"),
                                         ("aggregates", "aggregate_counts.parquet"))]
        for output, parts in products:
            if not parts:
                raise ValueError(f"Missing hydration cache chunks for {output}")
        for output, parts in products:
            atomic_parquet_parts(output, parts)
        atomic_parquet(dest / "target_metadata.parquet",
                       pd.DataFrame(self.targets, columns=self.TARGET_COLUMNS))
        if self.attachments:
            atomic_parquet(dest / ATTACHMENTS, pd.DataFrame(
                self.attachments, columns=self.ATTACHMENT_COLUMNS))
        return {"frames": self.frames, "fused": True,
                "targets": len(self.targets)}
