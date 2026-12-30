"""Receipt-bound reads for the canonical saved scalar products."""

from dataclasses import dataclass
import hashlib
import json
from pathlib import Path

from ..contracts.measurements import MeasurementKey
from ..contracts.outputs import ObservationState, PhysicalWindow, valid_replica
from ..contracts.statistics import RESAMPLING_ALGORITHM, SCREEN_FREE, STATISTICS_VERSION, StatisticalRecord
from ..errors import ResourceRefusal, needs


def _panel_windows(windows):
    """A range's ``{(system, reference_system): PhysicalWindow}``: one window per system or contrast panel."""
    if not isinstance(windows, list) or not windows:
        raise ValueError("Invalid scalar range windows")
    panels = {}
    for window in windows:
        if (not isinstance(window, dict) or set(window) != {"system", "reference_system", "start_ps", "stop_ps"}
                or not isinstance(window["system"], str)
                or not (window["reference_system"] is None or isinstance(window["reference_system"], str))):
            raise ValueError("Invalid scalar range windows")
        panel = window["system"], window["reference_system"]
        if panel in panels:
            raise ValueError("Invalid scalar range windows")
        panels[panel] = PhysicalWindow(window["start_ps"], window["stop_ps"])
    return panels


def panel_windows_agree(items):
    """Whether every system or contrast panel has one window across ``items`` (inventory ranges)."""
    seen = {}
    return all(seen.setdefault(panel, window) == window
               for item in items for panel, window in item["windows"].items())


def read_statistics_inventory(root, *, budget_bytes, named_contrasts=False):
    """Admit scalar range receipts before opening a numerical record file.

    Only the current statistics version is read: its records key replicas by
    ``(system, replica)`` and record the ``RESAMPLING_ALGORITHM`` of their
    draws. Earlier generations stay verifiable archives and are refused here,
    never relabelled, redrawn or rewritten. With ``named_contrasts`` the
    receipt's ``{name: (reference, target)}`` is returned too, from the same
    admitted bytes. A range's ``systems``, when recorded, names the systems
    whose records it holds.
    """
    root = Path(root)
    with (root / "manifest.json").open("rb") as stream:
        raw = stream.read(budget_bytes // 8 + 1)
    if not raw or len(raw) > budget_bytes // 8:
        raise ValueError("Statistics inventory exceeds the metadata budget; run with more memory")
    receipt = json.loads(raw)
    version = receipt.get("version")
    if type(version) is int and version != STATISTICS_VERSION:
        raise ValueError(f"Statistics generation version {version} predates the current version "
                         f"{STATISTICS_VERSION} identities; run mdscope statistics to write a new generation")
    if (version != STATISTICS_VERSION or receipt.get("complete") is not True
            or receipt["bytes"] != (root / "records.jsonl").stat().st_size):
        raise ValueError("Invalid statistics receipt")
    if receipt.get("resampling_algorithm") != RESAMPLING_ALGORITHM:
        raise ValueError(f"Statistics receipt does not record the {RESAMPLING_ALGORITHM} resampling recipe")
    digest = hashlib.sha256(raw).hexdigest()
    inventory = {}
    offset = rows = 0
    for item in receipt["scalars"]:
        key = (MeasurementKey(**item["measurement"]), tuple(item["group"]), tuple(item["coordinate"]))
        if (key in inventory or item["offset"] != offset or type(item["bytes"]) is not int
                or item["bytes"] < 1 or type(item["rows"]) is not int or item["rows"] < 1):
            raise ValueError("Invalid scalar range inventory")
        if "pair_features" in item:
            item["pair_features"] = _pair_features(item["pair_features"])
        item["windows"] = _panel_windows(item.get("windows"))
        if "systems" in item and (not isinstance(item["systems"], list) or not item["systems"]
                                  or len(set(item["systems"])) != len(item["systems"])
                                  or not all(isinstance(system, str) and system for system in item["systems"])):
            raise ValueError("Invalid scalar range systems")
        inventory[key] = item
        offset += item["bytes"]
        rows += item["rows"]
    if not inventory or (offset, rows) != (receipt["bytes"], receipt["rows"]):
        raise ValueError("Incomplete scalar range inventory")
    if named_contrasts:
        return digest, receipt["sha256"], inventory, _named_contrasts(receipt.get("contrasts", {}))
    return digest, receipt["sha256"], inventory


@dataclass(frozen=True)
class RecordSelection:
    """The saved records one publication draws: its systems and its ordered contrasts.

    A replica or system record is drawn when its system is published, and a
    contrast record when both its systems are published and, when contrasts
    are selected by name (``contrasts`` is not None), its ordered
    ``(reference, target)`` pair is selected. Selection only omits records
    from figures; the saved generation and its exact export are unchanged.
    """

    systems: frozenset
    contrasts: frozenset | None = None

    def admits(self, record):
        if record.record_kind == "contrast":
            pair = (record.reference_system, record.system)
            return set(pair) <= self.systems and (self.contrasts is None or pair in self.contrasts)
        return record.system in self.systems


def _named_contrasts(named):
    if not isinstance(named, dict) or any(
            not isinstance(name, str) or not isinstance(pair, dict) or set(pair) != {"reference", "target"}
            or not all(isinstance(pair[side], str) and pair[side] for side in pair)
            or pair["reference"] == pair["target"] for name, pair in named.items()):
        raise ValueError("Invalid named contrasts in the statistics receipt")
    return {name: (pair["reference"], pair["target"]) for name, pair in named.items()}


def record_selection(systems, named, chosen=None):
    """Resolve the published systems and contrast names against the generation's named contrasts.

    ``chosen`` lists contrast names; omitted (None), every saved contrast whose
    two systems are published is drawn. A named contrast needs both systems
    published. Names of one ordered pair draw it once. Returns the selection
    and the drawn ``{name: (reference, target)}``.
    """
    systems = frozenset(systems)
    if chosen is None:
        drawn = {name: pair for name, pair in named.items() if set(pair) <= systems}
        return RecordSelection(systems), drawn
    if len(set(chosen)) != len(chosen):
        raise ValueError("publication.contrasts repeats a name")
    unknown = [name for name in chosen if name not in named]
    if unknown:
        raise ValueError(f"publication.contrasts names {', '.join(map(repr, unknown))}, which the statistics "
                         f"generation does not hold; it names {', '.join(named) or 'no contrasts'}")
    drawn = {name: named[name] for name in chosen}
    for name, (reference, target) in drawn.items():
        missing = [system for system in (reference, target) if system not in systems]
        if missing:
            raise ValueError(f"publication.contrasts selects {name} ({target} minus {reference}), but "
                             f"publication.systems omits {', '.join(missing)}")
    return RecordSelection(systems, frozenset(drawn.values())), drawn


def _range_records(stream, key, item):
    """Every record of one range, each checked against its range receipt, then the range's recorded systems."""
    stream.seek(item["offset"])
    payload = stream.read(item["bytes"])
    if hashlib.sha256(payload).hexdigest() != item["sha256"]:
        raise ValueError("Saved statistical record digest differs from receipt")
    lines = payload.splitlines()
    if len(lines) != item["rows"]:
        raise ValueError("Saved statistical row count differs from receipt")
    held = {}
    for line in lines:
        record = _decode_record(json.loads(line))
        if ((record.measurement, record.group, record.metric_coordinate) != key
                or record.pair_features != item.get("pair_features")
                or record.units != item["units"]
                or item["windows"].get((record.system, record.reference_system)) != record.window):
            raise ValueError("Saved scalar record identity differs from its range receipt")
        held.update(dict.fromkeys(system for system in (record.reference_system, record.system) if system))
        yield record
    _check_range_systems(item, held)


def _verified_rows(stream, item, budget_bytes):
    """One range's decoded rows, read one at a time; exhausting them checks the range digest."""
    digest = hashlib.sha256()
    stream.seek(item["offset"])
    for _ in range(item["rows"]):
        line = stream.readline(budget_bytes + 1)
        if len(line) > budget_bytes:
            raise ResourceRefusal(f"A saved statistical row is longer than the {budget_bytes:,} bytes it may "
                                  "use; run with more memory")
        digest.update(line)
        yield json.loads(line)
    if stream.tell() != item["offset"] + item["bytes"] or digest.hexdigest() != item["sha256"]:
        raise ValueError("Saved statistical record digest differs from receipt")


def _verified_systems(stream, item, budget_bytes):
    """The systems one range's rows record, in the order its receipt lists them."""
    return dict.fromkeys(row[name] for row in _verified_rows(stream, item, budget_bytes)
                         for name in ("reference_system", "system") if row.get(name))


def iter_statistical_records(root, inventory, plan, *, budget_bytes, selection=None):
    """Read and validate only the exact ranges requested by one scalar plan.

    Every row of a range is read and verified; with a ``selection`` only its
    admitted rows are yielded. The read bound is the whole range's.
    """
    size = sum(inventory[key]["bytes"] for key in plan.record_keys)
    # Decoded rows and their objects take about eight times their JSON bytes (``prepare.saved_row_charge``).
    if 8 * size > budget_bytes:
        raise ResourceRefusal(needs("A scalar figure's saved records", 8 * size, budget_bytes)
                              + "; narrow the selection or run with more memory")
    with (Path(root) / "records.jsonl").open("rb") as stream:
        for key in plan.record_keys:
            yield from (record for record in _range_records(stream, key, inventory[key])
                        if selection is None or selection.admits(record))


def verify_range_systems(root, inventory, keys, *, budget_bytes):
    """Verify the ranges that publication leaves unplanned by their recorded ``systems``.

    Each row is read and verified one at a time, so a range is not held
    whole; recorded systems that differ from the range's records are
    refused, so wrong metadata cannot silently leave a figure out.
    """
    with (Path(root) / "records.jsonl").open("rb") as stream:
        for key in keys:
            item = inventory[key]
            _check_range_systems(item, _verified_systems(stream, item, budget_bytes))


def screened_measurements(root, inventory, *, budget_bytes):
    """The measurements whose saved records carry the pair occupancy screen, whatever its outcome.

    Inference applies the screen to a whole request or not at all
    (``statistics.pairwise.pair_shaped``), so the first range of each
    measurement decides. It is read and verified one row at a time.
    """
    first = {}
    for key, item in inventory.items():
        first.setdefault(key[0], item)
    with (Path(root) / "records.jsonl").open("rb") as stream:
        return frozenset(
            measurement for measurement, item in first.items()
            if not {row["screening_status"] for row in _verified_rows(stream, item, budget_bytes)} <= SCREEN_FREE)


def _check_range_systems(item, held):
    if "systems" in item and list(held) != item["systems"]:
        raise ValueError(f"A statistical range records systems {item['systems']}, but its records hold {list(held)}")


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


def _decode_record(row):
    if "pair_features" in row:
        row["pair_features"] = _pair_features(row["pair_features"])
    if row.get("resampling_algorithm") != (RESAMPLING_ALGORITHM if row.get("bootstrap_draws") else None):
        raise ValueError("Saved record resampling recipe differs from its generation")
    row["measurement"] = MeasurementKey(**row["measurement"])
    row["window"] = PhysicalWindow(**row["window"])
    row["observation_status"] = ObservationState(row["observation_status"])
    for name in ("group", "metric_coordinate", "replica",
                 "confidence_interval", "block_lengths", "coverage_receipts", "scientific_evidence_receipts",
                 "effective_observations"):
        if row.get(name) is not None:
            row[name] = tuple(row[name])
    for name in ("expected_replicas", "contributing_replicas", "sample_windows_ps"):
        if name in row:
            row[name] = tuple(tuple(entry) if entry is not None else None for entry in row[name])
    if (not isinstance(row.get("system"), str) or not row["system"]
            or row.get("reference_system") is not None and not isinstance(row["reference_system"], str)
            or row.get("replica") is not None and not valid_replica(row["replica"])
            or any(not valid_replica(item) for name in ("expected_replicas", "contributing_replicas")
                   for item in row.get(name, ()))):
        raise ValueError("Saved record system or replica identity is not a (system, replica) identity")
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
    if precision := row.get("bootstrap_precision"):
        from ..contracts.statistics import BootstrapPrecision

        errors = precision.get("endpoint_errors")
        row["bootstrap_precision"] = BootstrapPrecision(**{**precision, "endpoint_errors":
                                                          tuple(errors) if errors is not None else None})
    return StatisticalRecord(**row)
