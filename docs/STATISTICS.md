# Statistics and evidence

## Residue-response heatmap

The ordinary profile statistics phase now writes
`project_summary/statistics/profiles/residue_response_matrix.parquet` and
`residue_response_regions.parquet` when saved residue-profile contrasts exist.
These are **descriptive, data-selected regions**, not functional sequence
motifs or independently tested region-level confidence intervals.

- Per-residue contrasts retain their original units and the pointwise
  confidence bounds produced by the existing hierarchical bootstrap.
- `standardized_effect` divides each point estimate by the **median
  positive within-residue replica SD** for that profile (pooled across
  systems and positions). Undefined scales remain missing, not zero.
- Neighboring residue fingerprint vectors are joined only within the
  same chain and consecutive residue numbers, with at least two shared
  finite metrics and cosine similarity >= 0.7. Regions require at least
  three residues and two wholly observed metrics.
- The heatmap shades standardized changes (clipped to ±3 for display),
  marks pointwise CI exclusions as dots, and outlines **exploratory**
  contiguous regions. No inference is performed after selecting regions.
- Existing profile exports use residue display labels. Ambiguous duplicate
  labels fail; authoritative cross-system topology-index mappings and
  out-of-sample region validation are follow-ups in #203.

Heatmaps are saved under `project_summary/figures/profiles/residue_response/` (figure ID `profiles:residue_response:heatmap`). Settings: [configuration](#residue-response-discovery).

## Replicate statistics and identity

- `core.sequence.residue_label` uses the residue's first topology atom: nonblank `chainID`, then `segid`, then `?`, followed by `:RESNAMEresid`. Atom and residue callers share this owner. Topology indices remain separate identifiers; repeated residue numbers in PROA/PROB stay distinct.
- Released TPRs have atom chainIDs `PROA`/`PROB` and segids `seg_0_PROA`/`seg_1_PROB`. Rerun trajectory analysis into a fresh output directory after this label correction; mixed historical/new labels are rejected, never reconciled.
- Raw residue correlations join exact saved `(time_ps, topology_residue_index)` observations, validate labels across sources and reject duplicate observations. They run before bootstrap families, use no trajectories or condition inference, and report constant/insufficient series explicitly.
- Unsupported mean/median/quantile slices remain NaN without invoking an empty reduction. Measured zeros remain zero; partial descriptive support does not imply temporal uncertainty. Profile `n_replicates` counts available tables; `n_replicates_observed` counts finite points and `n_replicates_temporal_valid` counts supported temporal series at each position. Full configured-replica support is still required for CIs.

- Condition-level independent units = **simulation replicas**. Paired inference matches replica labels; irregular/missing trajectory frames are not independent resamples.
- Scalar/profile/interactions: block within replica, hierarchy across replicas, exact/Monte Carlo permutations and BH FDR when configured. RDF bins are descriptive mean/SD; shell-integrated RDF and shared-lag diffusion use **replica-level** contrasts.
- Nonfinite/gapped/irregular series retain supported descriptive points but **not** unsupported temporal CIs or ACFs. Missing required replicas/coordinates cannot be silently omitted.
- A 3+3 unpaired two-sided exact permutation has 20 assignments, minimum p = 0.10. A bootstrap percentile CI excluding zero is **not** FDR-significant evidence.
- Compare common units, labels, molecular identities, chemical references, frame windows and normalization before interpreting a difference.

## Deterministic saved-data evidence

`statistics/evidence.py` owns normalization, evidence categories and ranking;
`statistics/patterns.py` owns exploratory pattern detection. Reports and Studio
consume these saved products. Neither synthesis nor rendering performs inference,
opens a trajectory, or uses a language model.

### Statistical inventory and consolidation

The exhaustive machine-readable writer catalog remains
`contracts.statistics.STATISTICS_CANDIDATES`, `CONTRAST_SOURCES` and
`STATISTICS_METRIC_CONTRACTS`. These define actual saved products, rather than
assuming every analysis provides every kind of uncertainty.

| Registered analyses | Canonical statistics | Estimator / uncertainty |
|---|---|---|
| alignment | QC only | No independent scientific hypothesis |
| rmsd, radius_of_gyration | time_series | Replica summaries; temporal blocks, hierarchical condition/contrast CIs; replica permutation, BH |
| rmsf, density_1d | profiles | Saved aligned positional estimates; positional temporal/hierarchical uncertainty; permutation/BH where enabled |
| membrane | time_series, diffusion | APL/thickness scalar statistics; common-lag diffusion per replica; equal-replica absolute and contrast percentile CIs |
| membrane_order, residue_membrane_distance, dssp, sasa | profiles and applicable time_series | Exact saved profile/scalar definitions; no averaging of residue CIs into region CIs |
| bilayer_normal | time_series QC | Validity/leaflet-change diagnostics; descriptive interpretation |
| lipid_enrichment | time_series, saved shell/leaflet products | Explicit shell, denominator, leaflet and species identities; no pooling of distinct definitions |
| lipid_hydrogen_bonds, salt_bridges, ligand_contacts, hydrogen_bonds | interactions | Occupancy, event rates, observed lifetimes; temporal/hierarchical intervals and replica tests |
| helix_geometry, glycan_conformation, motif_environment, local_membrane | time_series and applicable interactions | Existing scalar/interaction estimators, unchanged |
| protein_interface, residue_environment | time_series and profiles | Exact residue labels and scalar metrics; saved uncertainty only |
| molecular_contacts | time_series; ceramide_scaffold descriptive comparisons | Equal-replica cohort means; cohort/region discoveries carry no invented CI/p/q |
| molecular_distributions | time_series and saved spatial distributions | Scalar comparisons where saved; spatial maps remain descriptive without a saved inferential estimator |
| potassium_bridge_audit | time_series / saved audit | Audit and available scalar summaries; no new inferential estimator |
| shared_states | Saved populations and conditioned endpoints | Exploratory fitted-model observations; original intervals retained in source diagnostics, not promoted to joint/selective inference |
| solvation | time_series, solvation_rdfs, applicable interactions | Coordination/bridging and residence use existing infrastructure; RDF bins descriptive; shell-volume-weighted per-replica RDF means and percentile CIs |
| hydration | time_series and profiles | Unique-water / per-site estimates use existing temporal/hierarchical infrastructure |
| lifetimes | interactions consumers | Uses observed episode products; no independent duplicate inference family |
| coupling_screen (saved-feature option) | coupling | Block Pearson association; equal-replica condition and contrast percentile CIs, exploratory association |
| lipid_contacts (registered separately by the membrane configuration) | lipid_contacts | Molecule-unique species/class pair counts, neighbors per molecule, enrichment; temporal/hierarchical CIs |

Species-pair lipid inference is now owned solely by `lipid_contacts`, rather than
also bootstrapping the scalar view in `time_series`. Raw scalar views still serve
feature consumers. Exact duplicate time-series lipid selectors are rejected with
a migration instruction. Distinct mean/median, full/matched-window, positional,
interaction and RDF-bin/shell estimands are retained as distinct quantities.

RDF shells, common-lag diffusion and coupling share
`replicate_condition_statistics` / `replicate_mean_contrasts`; they do not each
implement another condition bootstrap. Their absolute CIs describe between-replica
variation, not unmeasured trajectory or fitted-model uncertainty. Unselected
inference retains descriptive condition means. There are no fabricated p/q values
for families without a hypothesis-test implementation.

### Products and semantics

Under `project_summary/statistics/evidence/`:

| Product | Contract |
|---|---|
| `findings.parquet` | All normalized replica, condition, contrast and explicitly descriptive observations, unfiltered |
| `families/<analysis>.parquet` | One full table per scientific analysis owner; contrast rows join each condition's estimate and saved CI |
| `ranked_findings.parquet` | Configured review view; filtering never deletes the full table |
| `patterns.parquet` | Pattern identity, scientific-family count and member evidence IDs; no aggregate confidence interval |
| `manifest.json` | Schema, completed publication, settings, source paths/content identities and interpretation |

Identities retain system/replica labels, exact observable JSON, estimator, units,
source table and producer definition. Condition contrast direction is always
system 2 minus system 1. `saved_diagnostics` preserves original source fields,
including available sampling, window, block, missingness and fit diagnostics.
Finite replica identities establish coverage; scheduled replicas alone do not.
Missing species and missing uncertainty stay missing, never zero.

`pointwise_result` distinguishes excluded/included references from missing
uncertainty. `evidence_category` additionally distinguishes a valid saved
BH-adjusted finding (`q <= alpha`) from a pointwise interval statement and a
purely descriptive observation. Absolute values are descriptive; positive RMSD
is not a finding against zero. A supported contrast requires the complete
expected finite replica population, minimum replica support, valid declared CI
level and ordered finite bounds. Paired designs require matching labels.
An adjusted test is a separate fact; its validity is not inferred from a CI.

Patterns include same-direction contiguous residue runs, complementary DSSP
redistribution, family-aware residue hotspots, interaction fingerprints,
shell/leaflet enrichment, frame-occupancy persistence, and descriptive cohort
contrasts. Discovery is exploratory. Secondary-structure redistribution requires
all three complementary states and a near-zero sum of their contrasts. Multiple
correlated definitions and alternative estimators contribute one scientific
family to hotspot eligibility. Occupancy persistence is explicitly named as
frame occupancy; it is not a kinetic lifetime. Lifetime labels require an
explicit configured lifetime threshold and a saved lifetime estimate.

Ranking uses configured categorical evidence priority, observed replica support,
and stable identity ties. It never compares raw effect magnitudes across units
or presents a metric count as a probability of scientific support.

### Numerical inputs for scientific figures

The statistics phase publishes additional descriptive products under
`project_summary/statistics/figure_inputs/`. They use saved Parquet only.
Per-family dependency receipts record contributing and missing source files,
their hashes, ordered replica populations, code, settings and output hashes.
The existing statistics publication and reuse checks apply. These products
do not launch a bootstrap or supply region-level confidence intervals.

| Aim 1 reference | Canonical source and interpretation |
|---|---|
| Bilayer normal | Existing time-series condition and contrast CIs for validity and leaflet-change diagnostics. Use each metric's saved units, estimator, run and adjustment status. |
| Density | Existing aligned `profiles/system_profiles.parquet` and `system_comparisons.parquet`, with named density run, position and units. Snapshot coordinates are a separate, explicitly extracted one-frame product. |
| DSSP | Existing three-state occupancy profiles and evidence redistribution. `figure_inputs/dssp/` adds replica and condition diversity, directional diversity contrasts and exploratory state regions. |
| Hydrogen bonds | Existing atomic interaction inference remains authoritative for its original estimand. `figure_inputs/hydrogen_bonds/` adds descriptive atom triplets, undirected residue pairs, pair chemistry, per-residue participation and alpha contacts from events and the full frame-count grid. |
| Lipid contacts | Existing species/class `lipid_contacts` system statistics and comparisons. Preserve metric, pair orientation, units and contrast identity. |
| Lipid enrichment | Existing time-series interval estimates plus `extensions/lipid_footprint/counts.parquet` and `reference.json` for species, shell edges, leaflet, population, area and denominator. Absolute fold has reference 1 and a fold contrast has reference 0. |
| Residue response | Existing profiles, standardized response matrix and evidence patterns. Family counts and topology-ordered adjacency are available where the saved DSSP axis covers both sides of a contrast. |

DSSP diversity uses entropy divided by log(3). Within-replica diversity is
the mean replica entropy. Pooled diversity computes entropy after averaging
the three occupancy fractions with equal replica weights. Replica disagreement
is pooled minus within-replica entropy. Every expected replica must provide
a complete recognized state grid at the residue. Spatial runs follow adjacent
topology indices within a chain, use the configured evidence minimum length
and describe normalized entropy at least 0.5 or dominant occupancy at least 0.9.
These runs describe sequence extent, with no kinetic interpretation. Condition
contrasts subtract system 1 from system 2 in configured order. Duplicate
residue labels or inconsistent within-condition topology axes are rejected;
cross-system joins use exact saved labels. Unmapped historical evidence
retains its standalone label-based behavior when no topology axis is available.
General cross-topology homology and region-level inference remain #203.

H-bond occupancy is the fraction of sampled frames with at least one
matching event. Mean bonds is unique atomic triplets per sampled frame.
Participation counts either endpoint once per event, including self-pairs.
Alpha contacts match N(i) to O(i−4) within one mapped chain, with all intervening
topology positions present. Existing e…23251 tokens truncated…       for item in replicas.to_dict('records'):
            identity = canonical(_identity(item, keys))
            for estimator in estimators:
                value = (_number(item, estimator) if estimator != 'saved'
                         else _number(item, 'value', 'mean', 'pearson_block_r'))
                if np.isfinite(value):
                    support.setdefault((str(item['system']), identity, estimator), set()).add(str(item['replicate']))
        for kind, table in tables.items():
            for item in table.to_dict('records'):
                identity = _identity(item, keys)
                observable = canonical(identity)
                owner_family = 'time_series' if family == 'matched_time_series' else family
                owner_identity = {k:identity.get(k) for k in ('metric','profile','group','interaction_type')}
                owner_key = (owner_family, canonical(owner_identity))
                if owner_key not in ownership:
                    ownership[owner_key] = statistical_variable_owner(cfg, owner_family, identity)
                analysis, units = ownership[owner_key]
                if family == 'lipid_contacts':
                    analysis = 'lipid_contacts'
                    units = {'enrichment':'ratio','neighbors_per_molecule':'neighbors/molecule',
                             'pair_count_undirected':'molecular pairs'}.get(identity['metric'],'unspecified')
                metric = str(identity.get('profile', identity.get('metric', identity.get('mechanism', 'shell_rdf'))))
                for estimator in estimators:
                    prefix = '' if estimator == 'saved' else estimator + '_'
                    value = (_number(item, prefix + 'difference_system2_minus_system1') if kind == 'contrast'
                             else _number(item, estimator) if estimator != 'saved'
                             else _number(item, 'value', 'mean', 'pearson_block_r'))
                    low_names = ([prefix + 'difference_ci_low'] if kind == 'contrast' else
                                 [prefix + 'ci_low'] if estimator != 'saved' else ['mean_ci_low', 'ci_low'])
                    high_names = [name.replace('_low', '_high') for name in low_names]
                    systems = [item.get('system_1'), item.get('system_2')] if kind == 'contrast' else [item.get('system')]
                    labels = [support.get((str(system), observable, estimator), set()) for system in systems]
                    counts = list(map(len, labels))
                    complete = all(set(expected.get(str(system), [])) == found and bool(found)
                                   for system, found in zip(systems, labels))
                    status = ('unknown_replica_population' if not expected else 'incomplete_replica_coverage'
                              if not complete else 'insufficient_replicates' if min(counts, default=0) < settings['min_replicas'] else 'complete')
                    record = dict(family=family, analysis=analysis, scientific_family=scientific_family(analysis, metric, settings['family_rules']),
                                  measurement_definition=canonical(manifest.get('measurement_definitions',{}).get(analysis,
                                    {'analysis':cfg.get('analyses',{}).get(analysis,{}),'selections':cfg.get('selections',{})})),
                                  metric=metric, observable=observable, estimator=estimator, record_type=kind,
                                  system=item.get('system'), replicate=item.get('replicate'),
                                  system_1=item.get('system_1'), system_2=item.get('system_2'), units=units, units_verified=verified_unit(units),
                                  estimate=value, ci_low=_number(item, *low_names), ci_high=_number(item, *high_names),
                                  ci_level=_number(item, 'ci_level'), ci_method=item.get('ci_method'),
                                  ci_status=item.get('ci_status'), reference_value=0. if kind == 'contrast' else np.nan,
                                  p_value=_number(item, prefix + 'p_value'), q_value=_number(item, prefix + 'q_value'),
                                  multiple_testing=methods.get('hypothesis_tests', {}).get('multiple_testing', 'fdr_bh') if methods.get('hypothesis_tests', {}).get('enabled', True) else 'none',
                                  support_status=status, n_replicates_min=min(counts, default=0),
                                  n_replicates_1=counts[0] if counts else 0,
                                  n_replicates_2=counts[1] if len(counts)>1 else None,
                                  expected_replicates_1=len(expected.get(str(systems[0]), [])),
                                  expected_replicates_2=len(expected.get(str(systems[-1]), [])) if len(systems)>1 else None,
                                  replica_labels=canonical([sorted(v) for v in labels]),
                                  source_table=('coverage/contrast_coverage.parquet' if item.get('_coverage_only') is True
                                                else f'{folder}/{dict(paths)[kind]}.parquet'))
                    design = manifest.get('methods', {}).get('hypothesis_tests', {}).get('design', 'independent')
                    if kind == 'contrast' and design == 'paired' and labels[0] != labels[1]:
                        record['support_status'] = 'unmatched_replica_population'
                    floor, resolution = permutation_floor(
                        counts[0] if counts else 0, counts[1] if len(counts)>1 else 0,
                        n_matched=len(labels[0] & labels[1]) if len(labels)>1 else 0,
                        tests=manifest.get('methods', {}).get('hypothesis_tests', {}))
                    record['min_attainable_p'] = floor if kind == 'contrast' else np.nan
                    record['p_resolution_kind'] = resolution if kind == 'contrast' else 'not_tested'
                    test_keys = ('profile',) if family == 'profiles' else (
                        ('interaction_type','metric') if family == 'interactions' else ('hypothesis_family',))
                    record['hypothesis_family'] = canonical({
                        'family':family,'estimator':estimator,'system_1':item.get('system_1'),
                        'system_2':item.get('system_2'), **{k:item.get(k) for k in test_keys}}) if kind == 'contrast' else None
                    record['saved_diagnostics'] = json.dumps(item, sort_keys=True, default=str)
                    identity_key = {k: record[k] for k in ('family', 'observable', 'estimator', 'record_type', 'system', 'replicate', 'system_1', 'system_2')}
                    record['evidence_id'] = sha256(canonical(identity_key).encode()).hexdigest()
                    record['evidence_category'], record['pointwise_result'], record['adjusted_supported'] = classify(record, settings)
                    record['category_priority'] = len(CATEGORIES) - CATEGORIES.index(record['evidence_category'])
                    rows.append(record)
    if coverage_path.is_file() and not coverage.empty:
        inventory.append({'family':'coverage','record_type':'coverage','path':'coverage/contrast_coverage.parquet',
                          'sha256':file_digest(coverage_path),'rows':len(coverage)})
    from .descriptive_evidence import descriptive_rows
    extra_rows, extra_inventory = descriptive_rows(dest, manifest, cfg)
    rows.extend(extra_rows)
    inventory.extend(extra_inventory)
    frame = pd.DataFrame(rows) if rows else pd.DataFrame(columns=[
        'evidence_id', 'family', 'analysis', 'scientific_family', 'record_type', 'observable',
        'system_1', 'system_2', 'estimator', 'estimate', 'ci_low', 'ci_high', 'ci_level',
        'p_value', 'q_value', 'pointwise_result', 'evidence_category', 'support_status'])
    if not frame.empty:
        if frame.evidence_id.duplicated().any():
            raise ValueError('Ambiguous repeated statistical identity in saved products')
        frame = frame.sort_values('evidence_id', ignore_index=True)
        absolute = {(r['family'], r['observable'], r['estimator'], r['system']): r
                    for r in frame.loc[frame.record_type.eq('condition')].to_dict('records')}
        for side in (1, 2):
            for column in ('estimate', 'ci_low', 'ci_high'):
                frame[f'condition_{side}_{column}'] = [
                    absolute.get((r.family, r.observable, r.estimator, getattr(r, f'system_{side}')), {}).get(column, np.nan)
                    if r.record_type == 'contrast' else np.nan for r in frame.itertuples(index=False)]
    return frame, inventory, settings


def ranked_findings(frame, settings):
    """Filter and order a review view without modifying unfiltered evidence.

    Stable identity breaks ranking ties; order is not an evidence probability.
    """
    if frame.empty:
        return frame.copy()
    selected = frame.loc[frame.evidence_category.isin(settings['include_categories'])].copy()
    columns = list(dict.fromkeys([*settings['sort_by'], 'evidence_id']))
    selected = selected.sort_values(columns, ascending=[c not in {'category_priority', 'n_replicates_min'} for c in columns], kind='stable')
    return selected.head(settings['max_ranked']) if settings['max_ranked'] is not None else selected


def write_evidence(statistics_dir, cfg=None):
    """Publish complete normalized facts plus deterministic review views."""
    statistics_manifest_digest = file_digest(Path(statistics_dir) / 'manifest.json')
    frame, inventory, settings = normalize_products(statistics_dir, cfg)
    if not settings['enabled']:
        from ..core.persistence import archive_output
        stale = Path(statistics_dir) / 'evidence'
        if stale.exists():
            archive_output(stale, Path(statistics_dir) / '.archives/evidence', 'disabled')
        atomic_json(stale / 'manifest.json', {'schema_version': 1, 'status': 'disabled', 'settings': settings})
        return None
    from .patterns import detect_patterns
    axis = None
    axis_path = Path(statistics_dir) / 'figure_inputs/dssp/condition_diversity.parquet'
    if axis_path.is_file():
        before = file_digest(axis_path)
        axis = pd.read_parquet(axis_path, columns=['system', 'topology_residue_index', 'residue', 'chain'])
        inventory.append({'family': 'dssp', 'record_type': 'topology_axis',
                          'path': 'figure_inputs/dssp/condition_diversity.parquet',
                          'sha256': before, 'rows': len(axis)})
    destination = Path(statistics_dir) / 'evidence'
    with tempfile.TemporaryDirectory(prefix='.evidence-', dir=Path(statistics_dir)) as temporary:
        dest = Path(temporary) / 'evidence'
        atomic_parquet(dest / 'findings.parquet', frame)
        atomic_parquet(dest / 'ranked_findings.parquet', ranked_findings(frame, settings))
        atomic_parquet(dest / 'patterns.parquet', detect_patterns(frame, settings, residue_axis=axis))
        if not frame.empty:
            for analysis, table in frame.groupby('analysis', sort=True):
                if not analysis.replace('_', '').isalnum():
                    raise ValueError(f'Invalid analysis owner {analysis!r}')
                target = dest / 'families' / f'{analysis}.parquet'
                previous = destination / 'families' / f'{analysis}.parquet'
                if previous.is_file() and pd.read_parquet(previous).equals(table.reset_index(drop=True)):
                    target.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(previous, target)
                else:
                    atomic_parquet(target, table)
        for source in inventory:
            path = Path(statistics_dir) / source['path']
            if not path.is_file() or file_digest(path) != source['sha256']:
                raise RuntimeError(f'Statistics source changed during synthesis: {path}')
        if file_digest(Path(statistics_dir) / 'manifest.json') != statistics_manifest_digest:
            raise RuntimeError('Statistics manifest changed during synthesis')
        products = {p.relative_to(dest).as_posix():file_digest(p) for p in sorted(dest.rglob('*.parquet'))}
        atomic_json(dest / 'manifest.json', {'schema_version': 1, 'status': 'complete',
                    'statistics_manifest_sha256':statistics_manifest_digest,'products':products,
                    'settings': settings, 'sources': inventory,
                    'contrast_direction': 'system_2 minus system_1',
                    'multiple_testing_scope':'saved source-local hypothesis family; no synthesis-level correction',
                    'pattern_inference': 'exploratory; no aggregate confidence intervals',
                    'ranking': 'categorical evidence, replica support, canonical identity; not an evidence probability'})
        with publish_directory(dest, destination, Path(statistics_dir) / '.archives/evidence', 'previous'):
            pass
    from ..core.persistence import archive_output
    legacy = Path(statistics_dir) / 'findings.parquet'
    if legacy.is_file():
        archive_output(legacy, Path(statistics_dir) / '.archives/retired_findings', 'findings.parquet')
    return destination


def read_evidence(statistics_dir):
    """Admit a completed, source-current product without changing its evidence."""
    dest = Path(statistics_dir)
    path = dest / 'evidence/manifest.json'
    if not path.is_file():
        raise FileNotFoundError(f'Missing deterministic evidence: {path}. Run mdscope evidence --project {dest}')
    manifest = json.loads(path.read_text())
    if manifest.get('status') == 'disabled':
        return manifest, pd.DataFrame(), pd.DataFrame()
    if manifest.get('schema_version') != 1 or manifest.get('status') != 'complete':
        raise ValueError('Evidence publication is incomplete or unsupported')
    if file_digest(dest / 'manifest.json') != manifest.get('statistics_manifest_sha256'):
        raise ValueError('Statistics manifest changed; regenerate deterministic evidence')
    for name, digest in manifest.get('products', {}).items():
        product = dest / 'evidence' / name
        if not product.is_file() or file_digest(product) != digest:
            raise ValueError(f'Invalid evidence product: {product}; regenerate deterministic evidence')
    for source in manifest['sources']:
        product = dest / source['path']
        if not product.is_file() or file_digest(product) != source['sha256']:
            raise ValueError(f'Stale evidence source: {product}; regenerate deterministic evidence')
    return manifest, pd.read_parquet(dest / 'evidence/findings.parquet'), pd.read_parquet(dest / 'evidence/ranked_findings.parquet')
