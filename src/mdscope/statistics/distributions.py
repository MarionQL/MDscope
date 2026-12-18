"""Saved Cartesian and radial inference using canonical moving-block draws."""

from dataclasses import asdict
import json
from math import prod

import numpy as np

from ..core.resources import available_bytes
from ..core.resources import SCRATCH_CAP
from ..errors import needs
from ..contracts.measurements import profile_criteria_bytes
from ..contracts.outputs import ObservationState, density_profile_groups, validate_profile_streams
from ..contracts.statistics import InferencePolicy
from ..core.evidence_io import iter_evidence, profile_manifest_read_bytes
from .common import covered_contrasts, admit_input, check_contrasts, system_windows, contrast_record_bytes, validate_policy
from .scalar import infer_scalar


def rdf_from_counts(rows):
    """Historical ordered-pair normalization with the shell exposure already retained."""
    counts, exposure = np.sum(rows, axis=0)
    return float(counts / exposure) if exposure > 0 else np.nan


def _radial_influence(rows):
    """Dependence diagnostic for a pooled count/exposure quotient."""
    if not np.isfinite(rows).all():
        return (np.full(len(rows), np.nan),)
    value = rdf_from_counts(rows)
    return ((rows[:, 0] - value * rows[:, 1]) / rows[:, 1].mean(),)


def _tile(manifest, root, window, group, roles, start, stop, byte_budget):
    """Read bounded stripes into one bin tile. Preserve each replica's own times and support."""
    present = any(stream.group == group for stream in manifest.streams)
    if not present and (manifest.binding.key.estimator_id == "rdf" or group in density_profile_groups(manifest.binding)):
        raise ValueError(f"Missing required distribution group {group!r} for {manifest.replica}")
    n = manifest.frames.stop - manifest.frames.start
    times = np.empty(n)
    state = np.full((n, stop - start), ObservationState.ABSENT_POPULATION, dtype=np.uint8)
    values = np.full((n, stop - start, 2), np.nan)
    source_group = group if present else manifest.streams[0].group
    offsets = dict.fromkeys(roles, 0)
    for batch in iter_evidence(manifest, root, replica=manifest.replica, key=manifest.binding.key, window=window,
                               groups=(source_group,), roles=roles if present else (roles[0],),
                               budget_bytes=byte_budget):
        size = len(batch.grid.time_ps)
        first = offsets[batch.role]
        end = offsets[batch.role] = first + size
        times[first:end] = batch.grid.time_ps
        if present:
            support = batch.state[:, 0].reshape(size, -1)[:, start:stop]
            np.copyto(values[first:end, :, roles.index(batch.role)],
                      batch.values.data[:, 0].reshape(size, -1)[:, start:stop],
                      where=support == ObservationState.OBSERVED)
            state[first:end] = support
        else:
            # The group belongs to another system's binding. Globally invalid
            # frames remain missing even when this replica lacks that species.
            state[first:end] = np.where(batch.grid.valid[:, None], ObservationState.ABSENT_POPULATION,
                                        ObservationState.MISSING_OBSERVATION)
        del batch
    used = offsets[roles[0]]
    if not used or present and offsets[roles[1]] != used:
        raise ValueError(f"Replica {manifest.replica} has incomplete profile coverage in {window}")
    return times[:used], values[:used], state[:used]


def infer_distributions(request, sources, policy=InferencePolicy(), *, contrasts=(), budget_bytes=None,
                        incompatible=None):
    """Yield time-matched, pointwise records with physical bin centers in Å.

    Cartesian density averages the frame weight/measure ratios. RDF pools
    observed pair counts and expected pairs within each replica and repeats
    that quotient on the same matched frames in each bootstrap draw.
    """
    budget_bytes = available_bytes(budget_bytes)
    rdf = request.key.estimator_id == "rdf"
    if not rdf and request.key.estimator_id not in {"density_1d", "density_2d", "density_3d"}:
        raise ValueError("Distribution inference needs an exact density or RDF request")
    if type(budget_bytes) is not int or budget_bytes < 1:
        raise ValueError("Invalid distribution inference byte budget")
    validate_policy(policy)
    metadata = profile_criteria_bytes(request.criterion_values)
    for source in sources.values():
        metadata += profile_manifest_read_bytes(source.root)
        if metadata >= budget_bytes:
            raise ValueError(needs("Distribution inference metadata", metadata, budget_bytes)
                             + "; run with more memory or use fewer bins")
    remaining = budget_bytes - metadata
    if remaining <= 0:
        raise ValueError(needs("Distribution inference metadata", metadata, budget_bytes)
                         + "; run with more memory or use fewer bins")
    options = {key: json.loads(value) for key, value in request.criterion_values}
    manifests, systems, read_budget, available = admit_input(request, sources, remaining, manifests_reserved=True)
    contrasts = check_contrasts(contrasts, systems)
    for manifest in manifests.values():
        validate_profile_streams(request, manifest.streams, budget_bytes=metadata)
    frames = sum(m.frames.stop - m.frames.start for m in manifests.values())
    engine = (192 * frames + 64 * policy.draws * (len(systems) + 2) + 512 * len(manifests) ** 2 + 8192
              + contrast_record_bytes(contrasts))
    tile = (available - engine) // (32 * frames)
    if tile < 1:
        raise ValueError(needs("One bin's temporal series and draws", engine + 32 * frames, available)
                         + "; run with more memory")
    # Finer bin tiles cost nothing but read calls, so a large allowance does not widen them past SCRATCH_CAP.
    tile = max(1, min(tile, SCRATCH_CAP // (32 * frames)))
    windows = system_windows(manifests, policy)
    contrasts = covered_contrasts(contrasts, windows, incompatible)
    edges = options.pop("edges_A")
    centers = tuple((edges_i[:-1] + np.diff(edges_i) / 2) for edges_i in map(np.asarray, edges))
    shape = tuple(map(len, centers))
    bins = prod(shape)
    roles = ("radial_pair_count", "radial_expected_pairs") if rdf else ("bin_weight", "bin_measure")
    area = request.key.estimator_id == "density_2d"
    if rdf:
        units = "dimensionless"
    elif options["weighting"] == "mass":
        units = "Da/nm²" if area else "Da/nm³"
    else:
        units = "nm⁻²" if area else "nm⁻³"
    identity = (asdict(request.key), asdict(policy),
                [(r, m.scientific_id, asdict(systems[r[0]])) for r, m in manifests.items()])
    groups = ({stream.group for m in manifests.values() for stream in m.streams} if rdf else
              {group for m in manifests.values() for group in density_profile_groups(m.binding)})
    for group in sorted(groups):
        for start in range(0, bins, tile):
            stop = min(bins, start + tile)
            data = {r: _tile(m, sources[r].root, windows[r[0]], group, roles, start, stop, read_budget)
                    for r, m in manifests.items()}
            for column in range(stop - start):
                coordinate = tuple(float(axis[i]) for axis, i in zip(centers, np.unravel_index(start + column, shape)))

                def series(data=data, column=column):
                    for replica, m in manifests.items():
                        times, values, state = data[replica]
                        pairs = values[:, column]
                        reduced = pairs if rdf else pairs[:, 0] / pairs[:, 1]
                        yield replica, times, reduced, state[:, column], m.grid_sha256, m.scientific_id

                yield from infer_scalar(request.key, group, units, windows, series(), policy, identity, contrasts,
                                        coordinate=coordinate, nonlinear=rdf_from_counts if rdf else None,
                                        diagnostics=_radial_influence if rdf else None)
            del data, series
