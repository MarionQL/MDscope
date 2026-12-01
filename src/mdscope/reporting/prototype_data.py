"""Prepare the #321 review compositions from saved statistics and topology."""

import json
from collections import OrderedDict
from contextlib import contextmanager
from contextvars import ContextVar

_READ_SESSION = ContextVar("figure_read_session", default=None)


@contextmanager
def saved_read_session(max_bytes=64 * 1024 * 1024):
    """Bound repeated table reads within one selected catalog generation."""
    session = {"cache": OrderedDict(), "bytes": 0, "reads": 0, "hits": 0,
               "max_bytes": max_bytes, "sources": {}}
    token = _READ_SESSION.set(session)
    try:
        yield session
    finally:
        _READ_SESSION.reset(token)


import numpy as np
import pandas as pd

def register_catalog_sources(products):
    """Enforce a single generation across separately rendered catalog compositions."""
    session = _READ_SESSION.get()
    if session is None:
        return
    sources = session["sources"]
    for relative, expected in products.digests.items():
        path = (products.folder / relative).resolve()
        if path in sources and sources[path] != expected:
            raise ValueError(f"Saved catalog input changed between compositions: {path}")
        sources[path] = expected


def verify_catalog_sources(session):
    """Refuse publication if any source changed after its last composition."""
    from pathlib import Path
    from ..statistics.evidence import file_digest

    for path, expected in session["sources"].items():
        source = Path(path)
        current = file_digest(source) if source.is_file() else None
        if current != expected:
            raise ValueError(f"Saved catalog input changed during rendering: {source}")


from ..contracts.evidence import interval_result
from ..contracts.sequence_annotations import sequence_annotations

STATES = ("helix", "sheet", "coil")
D = "difference_system2_minus_system1"
LOW, HIGH = "difference_ci_low", "difference_ci_high"
PAIR = ["species_a", "species_b"]
AXIS = ["system", "chain", "topology_residue_index", "residue"]


class SavedProducts:
    """Read one statistics generation and track exactly which tables were consumed."""

    def __init__(self, folder, *, synthetic=False):
        from pathlib import Path

        self.folder = Path(folder)
        self.digests = {}
        self.synthetic = synthetic
        self._evidence_manifest = None
        self._figure_input_receipts = set()

    def validate_evidence(self):
        """Admit current evidence once and retain the receipt's exact dependencies."""
        from ..statistics.evidence import file_digest, validate_evidence

        path = "evidence/manifest.json"
        receipt = self.folder / path
        if not receipt.is_file():
            if not self.synthetic:
                raise ValueError("Review requires a saved evidence manifest")
            self.digests[path] = None
            return
        digest = file_digest(receipt)
        manifest = validate_evidence(self.folder)
        if file_digest(receipt) != digest:
            raise ValueError("Evidence manifest changed during read")
        dependencies = {path: digest}
        if manifest["status"] == "complete":
            dependencies["manifest.json"] = manifest["statistics_manifest_sha256"]
            dependencies.update({item["path"]: item["sha256"] for item in manifest["sources"]})
            dependencies.update({"evidence/" + name: value for name, value in manifest["products"].items()})
        for name, value in dependencies.items():
            if name in self.digests and self.digests[name] != value:
                raise ValueError(f"Saved evidence source changed: {name}")
        self.digests.update(dependencies)
        self._evidence_manifest = manifest

    def validate_figure_inputs(self, family):
        """Verify the saved derived generation without opening trajectories or source replicas."""
        from ..statistics.dependencies import output_receipt
        from ..statistics.evidence import file_digest

        if family in self._figure_input_receipts:
            return
        relative = f"figure_inputs/{family}/dependencies.json"
        receipt = self.folder / relative
        if not receipt.is_file():
            if not self.synthetic:
                raise ValueError(f"Missing figure-input receipt: {family}")
            self.digests[relative] = None
            self._figure_input_receipts.add(family)
            return
        digest = file_digest(receipt)
        record = json.loads(receipt.read_text())
        outputs = record.get("outputs")
        if (not isinstance(record.get("dependencies"), dict)
                or not isinstance(outputs, dict)
                or outputs != output_receipt(receipt.parent)):
            raise ValueError(f"Invalid figure-input receipt: {family}")
        if file_digest(receipt) != digest:
            raise ValueError(f"Figure-input receipt changed: {family}")
        recorded = record["dependencies"]
        sources = recorded.get("inputs")
        if not self.synthetic and (
                recorded.get("schema_version") != 2 or not isinstance(sources, list)):
            raise ValueError(f"Missing source provenance in figure-input receipt: {family}")
        dependencies = {relative: digest, **{
            f"figure_inputs/{family}/{name}": value for name, value in outputs.items()
        }}
        if sources is not None:
            if not isinstance(sources, list):
                raise ValueError(f"Invalid source provenance in figure-input receipt: {family}")
            import os
            project_root = self.folder.parent.parent.resolve()
            for source in sources:
                if (not isinstance(source, (list, tuple)) or len(source) != 4
                        or not all(isinstance(item, str) for item in source[:3])
                        or (source[3] is not None and not isinstance(source[3], str))):
                    raise ValueError(f"Invalid source provenance in figure-input receipt: {family}")
                system, replicate, relative_source, expected_sha = source
                path = (project_root / relative_source).resolve()
                if (not path.is_relative_to(project_root)
                        or system not in path.relative_to(project_root).parts
                        or replicate not in path.relative_to(project_root).parts):
                    raise ValueError(f"Invalid figure-input source identity: {relative_source}")
                current_sha = file_digest(path) if path.is_file() else None
                if current_sha != expected_sha:
                    raise ValueError(f"Stale figure-input source: {relative_source}")
                name = os.path.relpath(path, self.folder)
                if name in dependencies and dependencies[name] != expected_sha:
                    raise ValueError(f"Conflicting figure-input source: {relative_source}")
                dependencies[name] = expected_sha
        for name, value in dependencies.items():
            if name in self.digests and self.digests[name] != value:
                raise ValueError(f"Saved figure input changed: {name}")
        self.digests.update(dependencies)
        self._figure_input_receipts.add(family)

    def read(self, path, *, optional=False):
        from ..statistics.evidence import file_digest

        source = self.folder / path
        if path.startswith("figure_inputs/"):
            self.validate_figure_inputs(path.split("/")[1])
        if path.startswith("evidence/") and self._evidence_manifest is None:
            self.validate_evidence()
        if path.startswith("evidence/") and self._evidence_manifest is not None:
            manifest = self._evidence_manifest
            if manifest["status"] == "disabled":
                if source.exists():
                    raise ValueError(f"Unexpected evidence in disabled generation: {path}")
            elif source.exists() and path.removeprefix("evidence/") not in manifest["products"]:
                raise ValueError(f"Unreceipted saved evidence: {path}")
        if optional and not source.is_file():
            if self.digests.get(path) is not None:
                raise ValueError(f"Saved product disappeared: {path}")
            self.digests[path] = None
            return pd.DataFrame()
        digest = file_digest(source)
        if path in self.digests and self.digests[path] != digest:
            raise ValueError(f"Saved product changed during read: {path}")
        session = _READ_SESSION.get()
        key = (str(source.resolve()), digest)
        if session is not None and key in session["cache"]:
            table = session["cache"].pop(key)
            session["cache"][key] = table
            session["hits"] += 1
        else:
            table = pd.read_parquet(source)
            if session is not None:
                session["reads"] += 1
                size = int(table.memory_usage(deep=True).sum())
                if size <= session["max_bytes"]:
                    while session["bytes"] + size > session["max_bytes"] and session["cache"]:
                        _, removed = session["cache"].popitem(last=False)
                        session["bytes"] -= int(removed.memory_usage(deep=True).sum())
                    session["cache"][key] = table
                    session["bytes"] += size
        if file_digest(source) != digest:
            raise ValueError(f"Saved product changed during read: {path}")
        self.digests[path] = digest
        return table.assign(source_path=path, source_row=np.arange(len(table)))


def absolute_profile_intervals(rows):
    """Prepare display bounds for supported condition estimates without altering source values."""
    table = rows.copy()
    table["low"] = table["mean_ci_low"]
    table["high"] = table["mean_ci_high"]
    valid = (np.isfinite(table["mean"]) & np.isfinite(table.low) & np.isfinite(table.high)
             & table.ci_level.between(0, 1, inclusive="neither"))
    if table.low.gt(table.high).any():
        raise ValueError("Reversed saved absolute CI bounds")
    if "incomplete_replica_support" in table:
        valid &= ~table.incomplete_replica_support.eq(True)
    if "ci_status" in table:
        valid &= table.ci_status.isna()
    table[["low", "high"]] = table[["low", "high"]].where(valid, axis=0)
    table["evidence_status"] = np.where(valid, "includes_zero", "no_ci")
    return table


def contrast(rows, systems, keys, prefix=""):
    """Select one comparison and orient only the display fields and bounds."""
    first, second = systems
    forward = rows.system_1.eq(first) & rows.system_2.eq(second)
    reverse = rows.system_1.eq(second) & rows.system_2.eq(first)
    table = rows.loc[forward | reverse].copy()
    if table.duplicated(keys).any():
        raise ValueError(f"Ambiguous saved contrast identity: {keys}")
    direction = np.where(forward.loc[table.index], 1, -1)
    table["display_system_1"], table["display_system_2"] = systems
    table["effect"] = direction * table[prefix + D]
    table["low"] = np.where(direction == 1, table[prefix + LOW], -table[prefix + HIGH])
    table["high"] = np.where(direction == 1, table[prefix + HIGH], -table[prefix + LOW])
    if table.low.gt(table.high).any():
        raise ValueError("Reversed saved CI bounds")
    valid = (np.isfinite(table.effect) & np.isfinite(table.low) & np.isfinite(table.high)
             & table.ci_level.between(0, 1, inclusive="neither"))
    if "ci_status" in table:
        valid &= table.ci_status.isna()
    table[["low", "high"]] = table[["low", "high"]].where(valid, axis=0)
    table["evidence_status"] = "missing"
    table.loc[np.isfinite(table.effect), "evidence_status"] = "no_ci"
    table.loc[valid, "evidence_status"] = [
        ("negative" if hi < 0 else "positive") if interval_result(lo, hi) == "excludes_reference"
        else "includes_zero" for lo, hi in zip(table.low[valid], table.high[valid])
    ]
    return table


def attach_adjusted(table, evidence, identity, estimator):
    """Use the saved evidence flag and its identity without deriving a new test."""
    if evidence.empty:
        return table.assign(adjusted=False)
    evidence = evidence.loc[evidence.record_type.eq("contrast") & evidence.estimator.eq(estimator)
                            & evidence.source_table.isin(table.source_path.dropna())].copy()
    evidence["source_row"] = evidence.observable.map(json.loads).map(
        lambda record: tuple(record.get(key) for key in identity))
    flags = ["system_1", "system_2", "source_row"]
    lookup = evidence.set_index(flags)[["adjusted_supported", "evidence_id"]]
    keys = table[["system_1", "system_2", *identity]].astype(object)
    keys = keys.where(keys.notna(), None)
    if "group" in identity:
        keys["group"] = keys.group.fillna("")
    keys["source_row"] = list(keys[identity].itertuples(index=False, name=None))
    matched = lookup.reindex(pd.MultiIndex.from_frame(keys[flags]))
    return table.assign(adjusted=matched.adjusted_supported.eq(True).to_numpy(),
                        evidence_id=matched.evidence_id.to_numpy())


def bilayer(products, systems, species_order=()):
    rows = products.read("time_series/system_comparisons.parquet")
    keys = ["group", "metric"]
    rows = rows.loc[rows.metric.str.fullmatch(r"bilayer_normal_(?:.+_)?(?:upper|lower)_(?:mean|sd)_deg")]
    table = contrast(rows, systems, keys, "mean_")
    evidence = products.read("evidence/families/bilayer_normal.parquet", optional=True)
    table = attach_adjusted(table, evidence, keys, "mean")
    conditions = products.read("time_series/system_statistics.parquet", optional=True)
    if not conditions.empty:
        eligible = conditions.loc[conditions.system.isin(systems) & conditions.metric.isin(
            conditions.metric[conditions.metric.str.fullmatch(
                r"bilayer_normal_(?:.+_)?(?:upper|lower)_(?:mean|sd)_deg")])]
        absent = ~pd.MultiIndex.from_frame(eligible[keys]).isin(pd.MultiIndex.from_frame(table[keys]))
        missing = eligible.loc[absent, [*keys, "source_path", "source_row"]].drop_duplicates(keys)
        if not missing.empty:
            missing = missing.assign(display_system_1=systems[0], display_system_2=systems[1],
                                     evidence_status="missing", adjusted=False)
            table = pd.concat([table, missing], ignore_index=True)
    parts = [metric.removeprefix("bilayer_normal_")[:-4].rsplit("_", 2) for metric in table.metric]
    table["panel"] = ["Overall" if len(part) == 2 else "Lipid-specific" for part in parts]
    table["label"] = [
        " · ".join([part[-2].capitalize(), "Mean" if part[-1] == "mean" else "Angle SD"]
                   if len(part) == 2 else [part[0], part[-2], "Angle SD"] if part[-1] == "sd" else [part[0], part[-2], "Mean"])
        + (f" ({group})" if pd.notna(group) else "")
        for part, group in zip(parts, table.group)
    ]
    table["units"] = "degrees"
    rank = {name: position for position, name in enumerate(species_order)}
    table["_order"] = [
        (0 if part[-1] == "mean" else 2) + (part[-2] == "lower")
        if len(part) == 2 else rank.get(part[0], len(rank))
        for part in parts
    ]
    return table.sort_values(["panel", "_order", "metric", "group"],
                             ascending=[False, True, True, True]).drop(columns="_order")


def dssp_axis(diversity, plots):
    """Validate a shared residue order and opt-in topology overlays."""
    axis = diversity[[*AXIS, "source_path", "source_row"]].rename(
        columns={"source_path": "axis_source_path", "source_row": "axis_source_row"})
    if axis.empty or axis.duplicated(["system", "residue"]).any():
        raise ValueError("Missing or ambiguous DSSP topology axis")
    start = axis.groupby(["system", "chain"]).topology_residue_index.transform("min")
    axis["sequence_position"] = axis.topology_residue_index - start + 1
    shared = axis[["chain", "residue", "sequence_position"]].drop_duplicates()
    if (shared.duplicated(["chain", "sequence_position"]).any()
            or shared.residue.duplicated().any()):
        raise ValueError("Incompatible DSSP sequence axes across selected conditions")
    for item in sequence_annotations(plots):
        scope = shared.loc[shared.chain.eq(item["chain"]), "sequence_position"]
        left = item.get("position", item.get("start"))
        right = item.get("position", item.get("end"))
        if not set(range(left, right + 1)).issubset(set(scope)):
            raise ValueError(f"Sequence annotation outside saved DSSP topology: {item['label']}")
    return axis, shared


def dssp(products, systems, plots):
    diversity = products.read("figure_inputs/dssp/condition_diversity.parquet")
    diversity = diversity.loc[diversity.system.isin(systems)]
    axis, shared = dssp_axis(diversity, plots)

    def profiles(path):
        table = products.read(path)
        return table.loc[table.profile.isin([f"dssp_{state}_occupancy" for state in STATES])]

    means = profiles("profiles/system_profiles.parquet")
    means = means.loc[means.system.isin(systems)]
    means = means.merge(axis, left_on=["system", "position_label"], right_on=["system", "residue"],
                        how="left", validate="many_to_one")
    if means.chain.isna().any() or means.duplicated(["system", "profile", "residue"]).any():
        raise ValueError("Unmapped or duplicate saved DSSP condition profile")
    support = diversity.set_index(["system", "residue"])
    complete = support.n_replicates_observed.eq(support.n_replicates_expected)
    means["display_mean"] = means["mean"].where([
        complete.get((system, residue), False) for system, residue in zip(means.system, means.residue)
    ])
    keys = ["profile", "position_label"]
    comparisons = contrast(profiles("profiles/system_comparisons.parquet"), systems, keys)
    comparisons = comparisons.merge(shared, left_on="position_label", right_on="residue",
                                    how="left", validate="many_to_one")
    if comparisons.chain.isna().any():
        raise ValueError("Unmapped saved DSSP contrast profile")
    supported = comparisons.residue.map(lambda residue: all(complete.get((s, residue), False) for s in systems))
    comparisons.loc[~supported, ["effect", "low", "high"]] = np.nan
    comparisons.loc[~supported, "evidence_status"] = "missing"
    evidence = products.read("evidence/families/dssp.parquet", optional=True)
    comparisons = attach_adjusted(comparisons, evidence, keys, "saved")
    comparisons["adjusted"] &= supported
    patterns = products.read("evidence/patterns.parquet", optional=True)
    return means, comparisons, axis, dssp_regions(patterns, axis, comparisons, systems)


def dssp_regions(patterns, axis, comparisons, systems):
    columns = ["chain", "profile", "start", "end", "direction", "pattern_id", "source_path", "source_row"]
    records = []
    if patterns.empty:
        return pd.DataFrame(columns=columns)
    for row in patterns.loc[patterns.pattern.eq("contiguous_residue_response")].itertuples():
        saved_order = (row.system_1, row.system_2)
        if set(saved_order) != set(systems):
            continue
        identity = json.loads(row.identity)
        indices = identity.get("topology_indices_1")
        if not indices or identity["metric"] not in set(comparisons.profile):
            continue
        mapped = axis.loc[axis.system.eq(row.system_1) & axis.chain.eq(identity["chain"])]
        positions = sorted(mapped.loc[mapped.topology_residue_index.isin(indices), "sequence_position"])
        if len(positions) != len(indices) or positions != list(range(positions[0], positions[-1] + 1)):
            continue
        direction = identity["direction"] * (1 if saved_order == systems else -1)
        members = comparisons.loc[comparisons.chain.eq(identity["chain"])
                                  & comparisons.profile.eq(identity["metric"])
                                  & comparisons.sequence_position.isin(positions)]
        if len(members) == len(indices) and members.evidence_status.eq(
                "positive" if direction > 0 else "negative").all():
            records.append((identity["chain"], identity["metric"], positions[0], positions[-1],
                            direction, row.pattern_id, row.source_path, row.source_row))
    return pd.DataFrame(records, columns=columns)


def lipid(products, systems, level="species", *, metric="enrichment"):
    return lipid_rows(
        products.read("lipid_contacts/system_statistics.parquet"),
        products.read("lipid_contacts/system_comparisons.parquet"),
        products.read("evidence/families/lipid_contacts.parquet", optional=True),
        systems, level, metric,
    )


def lipid_rows(absolute, differences, evidence, systems, level, metric):
    """Keep directed neighbor counts distinct from symmetric counts and enrichment."""
    means = absolute.loc[absolute.metric.eq(metric) & absolute.level.eq(level) & absolute.system.isin(systems)].copy()
    if means["mean"].lt(0).any():
        raise ValueError("Negative absolute lipid-contact value")
    keys = ["leaflet", *PAIR]
    if means.duplicated(["system", *keys]).any():
        raise ValueError("Duplicate saved lipid-contact cell")
    selected = differences.loc[differences.metric.eq(metric) & differences.level.eq(level)]
    comparisons = contrast(selected, systems, keys)
    comparisons = attach_adjusted(comparisons, evidence, ["level", *keys, "metric"], "saved")
    if metric == "neighbors_per_molecule":
        return means, comparisons
    for table, identities, values in [
        (means, ["system", "leaflet"], ["mean", "mean_ci_low", "mean_ci_high", "ci_level"]),
        (comparisons, ["leaflet"], ["effect", "low", "high", "ci_level", "adjusted"]),
    ]:
        validate_symmetric(table, identities, values)
    return means, comparisons


def validate_symmetric(table, identities, values):
    names = identities + PAIR
    definitions = [column for column in ("ci_method", "ci_status") if column in table]
    original = table.set_index(names)[values + definitions].sort_index()
    if not original.index.is_unique:
        raise ValueError("Duplicate saved lipid enrichment cell")
    mirrored = table.rename(columns=dict(zip(PAIR, reversed(PAIR)))).set_index(names)[values + definitions].sort_index()
    # The canonical producer saves both orientations. Compare exact identities,
    # including missing cells, and allow only floating point roundoff in CIs.
    if (not original.index.equals(mirrored.index)
            or not original[definitions].equals(mirrored[definitions])
            or not np.allclose(original[values].to_numpy(float), mirrored[values].to_numpy(float),
                               atol=1e-12, rtol=1e-12, equal_nan=True)):
        raise ValueError("Asymmetric saved lipid enrichment matrix")


def replicas(products, systems, forest, axis):
    """Select saved replica points for the same exact composition identities."""
    points = products.read("time_series/replicate_statistics.parquet")
    keys = ["group", "metric"]
    points = points.loc[points.system.isin(systems)].merge(
        forest[[*keys, "label", "panel"]], on=keys, validate="many_to_one")
    profiles = products.read("profiles/replicate_profiles.parquet")
    profiles = profiles.loc[profiles.system.isin(systems)
                            & profiles.profile.isin([f"dssp_{state}_occupancy" for state in STATES])]
    profiles = profiles.merge(axis, left_on=["system", "position_label"], right_on=["system", "residue"],
                              validate="many_to_one", how="left")
    if profiles.chain.isna().any():
        raise ValueError("Unmapped saved DSSP replica profile")
    # The diversity writer verifies the complete frame grid per replica.
    coverage = products.read("figure_inputs/dssp/replica_diversity.parquet")
    coverage = coverage.loc[coverage.system.isin(systems)]
    complete = coverage.set_index(["system", "replicate", "residue"])
    valid = complete.n_frames_observed.eq(complete.n_frames) & complete.n_frames.gt(0)
    profiles["display_value"] = profiles.value.where([
        valid.get(key, False) for key in zip(profiles.system, profiles.replicate, profiles.residue)
    ])
    pairs = products.read("lipid_contacts/replicate_statistics.parquet")
    pairs = pairs.loc[pairs.system.isin(systems) & pairs.metric.eq("enrichment")
                      & pairs.level.eq("species")]
    validate_symmetric(pairs, ["system", "replicate", "leaflet"], ["mean", "mean_ci_low", "mean_ci_high"])
    return points, profiles, pairs
