"""Receipt-bound reads for the canonical saved scalar products."""

import hashlib
import json
from pathlib import Path

from ..contracts.measurements import MeasurementKey
from ..contracts.outputs import ObservationState, PhysicalWindow
from ..contracts.statistics import LEGACY_RESAMPLING_ALGORITHM, RESAMPLING_ALGORITHM, StatisticalRecord

# Resampling recipe recorded by each readable statistics receipt version.
# Version 2 records none, and two recipes wrote it: the identity-seeded
# sequential PCG64 recipe of #382–#389 and earlier drafts of the
# coordinate-keyed Philox recipe. Its draws are therefore never labelled from
# the version: a reader attests the recipe of one exact generation, by its
# manifest digest, or that generation's supported intervals are refused. Its
# point-only rows, which have no draws, stay readable. Files are never
# rewritten.
_RECIPES = {2: None, 3: RESAMPLING_ALGORITHM}
_KNOWN_RECIPES = (LEGACY_RESAMPLING_ALGORITHM, RESAMPLING_ALGORITHM)


def read_statistics_inventory(root, *, budget_bytes, attestation=None):
    """Admit scalar range receipts before opening a numerical record file.

    Each range carries its generation's resampling recipe and how it is
    known: ``recorded`` by a version 3 receipt, ``attested`` for a version 2
    generation by ``attestation`` = ``(manifest_sha256, recipe)``, which must
    name this exact manifest and a known recipe, or ``unattested``, whose
    supported intervals ``iter_statistical_records`` refuses.
    """
    root = Path(root)
    with (root / "manifest.json").open("rb") as stream:
        raw = stream.read(budget_bytes // 8 + 1)
    if not raw or len(raw) > budget_bytes // 8:
        raise ValueError("Statistics inventory exceeds the metadata budget")
    receipt = json.loads(raw)
    version = receipt.get("version")
    if (type(version) is not int or version not in _RECIPES or receipt.get("complete") is not True
            or receipt["bytes"] != (root / "records.jsonl").stat().st_size):
        raise ValueError("Invalid statistics receipt")
    digest = hashlib.sha256(raw).hexdigest()
    recipe, source = _RECIPES[version], "recorded"
    if version == 2:
        if "resampling_algorithm" in receipt:
            raise ValueError("Statistics receipt version 2 does not record a resampling recipe")
        source = "unattested"
        if attestation is not None:
            if (type(attestation) is not tuple or len(attestation) != 2 or attestation[0] != digest
                    or attestation[1] not in _KNOWN_RECIPES):
                raise ValueError("A resampling attestation must name this statistics manifest digest and a "
                                 f"known recipe {_KNOWN_RECIPES}")
            recipe, source = attestation[1], "attested"
    elif attestation is not None:
        raise ValueError(f"Statistics receipt version {version} records its recipe; it takes no attestation")
    elif receipt.get("resampling_algorithm") != recipe:
        raise ValueError(f"Statistics receipt version {version} does not record the {recipe} resampling recipe")
    inventory = {}
    offset = rows = 0
    for item in receipt["scalars"]:
        key = (MeasurementKey(**item["measurement"]), tuple(item["group"]), tuple(item["coordinate"]))
        if (key in inventory or item["offset"] != offset or type(item["bytes"]) is not int
                or item["bytes"] < 1 or type(item["rows"]) is not int or item["rows"] < 1):
            raise ValueError("Invalid scalar range inventory")
        if "pair_features" in item:
            item["pair_features"] = _pair_features(item["pair_features"])
        inventory[key] = {**item, "resampling_algorithm": recipe, "resampling_source": source}
        offset += item["bytes"]
        rows += item["rows"]
    if not inventory or (offset, rows) != (receipt["bytes"], receipt["rows"]):
        raise ValueError("Incomplete scalar range inventory")
    return digest, receipt["sha256"], inventory


def iter_statistical_records(root, inventory, plan, *, budget_bytes):
    """Read and validate only the exact ranges requested by one scalar plan."""
    size = sum(inventory[key]["bytes"] for key in plan.record_keys)
    if size > budget_bytes // 8:
        raise ValueError("Scalar plan exceeds the numerical record budget")
    with (Path(root) / "records.jsonl").open("rb") as stream:
        for key in plan.record_keys:
            item = inventory[key]
            stream.seek(item["offset"])
            payload = stream.read(item["bytes"])
            if hashlib.sha256(payload).hexdigest() != item["sha256"]:
                raise ValueError("Saved statistical record digest differs from receipt")
            lines = payload.splitlines()
            if len(lines) != item["rows"]:
                raise ValueError("Saved statistical row count differs from receipt")
            for line in lines:
                record = _decode_record(json.loads(line), item["resampling_algorithm"], item["resampling_source"])
                if ((record.measurement, record.group, record.metric_coordinate) != key
                        or record.pair_features != item.get("pair_features")
                        or record.units != item["units"] or record.window != PhysicalWindow(**item["window"])):
                    raise ValueError("Saved scalar record identity differs from its range receipt")
                yield record


def _pair_features(value):
    if not isinstance(value, list) or len(value) != 2:
        raise ValueError("A saved feature pair needs two exact endpoint identities")
    features = []
    for item in value:
        if (not isinstance(item, list) or len(item) != 2 or not isinstance(item[0], dict)
                or not isinstance(item[1], list) or not item[1]
                or any(not isinstance(part, str) or not part for part in item[1])):
            raise ValueError("Invalid saved feature endpoint identity")
        key = MeasurementKey(**item[0])
        if any(not isinstance(part, str) or not part for part in (key.estimator_id, key.run_id, key.scientific_id)):
            raise ValueError("Invalid saved feature measurement identity")
        features.append((key, tuple(item[1])))
    return tuple(features)


def _decode_record(row, recipe, source):
    if "pair_features" in row:
        row["pair_features"] = _pair_features(row["pair_features"])
    # Version 2 rows have no recipe field; a recorded recipe must be its generation's.
    if source == "recorded":
        if "resampling_algorithm" not in row:
            raise ValueError("Saved record lacks its generation's resampling recipe")
        if row["resampling_algorithm"] not in ((recipe,) if row.get("bootstrap_draws") else (None,)):
            raise ValueError("Saved record resampling recipe differs from its generation")
    elif "resampling_algorithm" in row:
        raise ValueError("Saved record resampling recipe differs from its generation")
    elif row.get("bootstrap_draws") and source == "unattested":
        raise ValueError("Saved version 2 intervals do not record their resampling recipe (legacy sequential "
                         "PCG64 or a draft coordinate-keyed Philox generation); attest it for this statistics "
                         "manifest digest or regenerate the statistics")
    else:
        row["resampling_algorithm"] = recipe if row.get("bootstrap_draws") else None
    row["measurement"] = MeasurementKey(**row["measurement"])
    row["window"] = PhysicalWindow(**row["window"])
    row["observation_status"] = ObservationState(row["observation_status"])
    for name in ("group", "metric_coordinate", "system", "replica", "reference_system",
                 "confidence_interval", "block_lengths", "coverage_receipts", "scientific_evidence_receipts",
                 "effective_observations"):
        if row.get(name) is not None:
            row[name] = tuple(row[name])
    for name in ("expected_replicas", "contributing_replicas", "sample_windows_ps"):
        if name in row:
            row[name] = tuple(tuple(entry) if entry is not None else None for entry in row[name])
    if fit := row.get("diffusion_fit"):
        from ..contracts.statistics import DiffusionFit

        row["diffusion_fit"] = DiffusionFit(**{**fit, "interval_ps": tuple(fit["interval_ps"])})
    if support := row.get("episode_support"):
        from ..contracts.statistics import EpisodeSupport, SurvivalStep

        row["episode_support"] = EpisodeSupport(**{**support, "steps": tuple(
            SurvivalStep(**step) for step in support.get("steps", ()))})
    if support := row.get("conditional_support"):
        from ..contracts.statistics import ConditionalSupport

        row["conditional_support"] = ConditionalSupport(**support)
    return StatisticalRecord(**row)
