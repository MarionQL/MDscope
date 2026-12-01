# Scientific analyses

**Start with [the full SDC4 YAML](../synd4_full_mechanisms.yaml)** for real selections and [Configuration](configuration.md) for syntax. This page defines **what measurements mean**, where their data live, and what they **cannot** establish.

## Choose an observable

| Question | Analysis | Main interpretation |
|---|---|---|
| Is protein conformation changing? | RMSD, RMSF, Rg, DSSP, SASA | Fit-defined structure, flexibility, secondary structure and accessible surface |
| Does the bilayer change? | Membrane APL/thickness, lipid order, leaflet normals, density | Packing/geometry proxies, **not** automatic fluidity or mechanical moduli |
| Are lipids recruited near SDC4? | Lipid enrichment, contact matrices, lipid H bonds | Composition, proximity, molecular contact and H-bond geometry |
| Does lipid mobility change? | Single-/multi-origin MSD | Descriptive lateral diffusion **slope**, fit-window dependent |
| Do waters/ions reorganize? | Solvation, RDF, hydration profiles | Geometric coordination and sampled persistence |
| Do HS/protein regions move differently? | SDC4 mechanisms, matched profiles, shared states | Distances, tilt, occlusion, contacts, conformational grouping |
| Are two conditions different? | Statistics, coupling and coverage | Replica-aware contrasts with explicit missing-data status |

**Units:** coordinates/contact cutoffs in Å; SASA in nm²; MSD in Å²; diffusion in nm²/ns. Frame time is in ps unless identified otherwise. Three independent simulations per condition constrain inference even with thousands of frames.

## Membrane and lipid observables

| Measurement | Definition | Important assumption |
|---|---|---|
| APL, thickness | Projected periodic area/lipid; separation of selected leaflet anchors | Approximately planar membrane, comparable anchor chemistry |
| Lipid `-S_CH` | Bonded C–H orientational order by configured tail/site, species and initial leaflet | Requires bonded all-atom hydrogens; fixed initial leaflet assignment; [tail naming](configuration.md#lipid-tail-naming-for--s_ch) |
| Local bilayer normal | Plane fit to neighboring **same-leaflet** anchors; deviation from global axis (degrees) | Measures local tilt/undulation, **not** elastic modulus |
| Leaflet composition enrichment | Local species mole fraction / same-leaflet reference fraction | Defined populations; unavailable species must stay absent |
| Protein footprint enrichment | Lipid anchors in bands outside projected protein-disk union; species counts per accessible area | Geometric disk/slab/grid model, **not** binding affinity |
| Direct lipid proximity | Fraction of intact lipid molecules within 3D contact cutoff | Full bonded molecules required for multi-residue glycolipids |
| Lipid–lipid hydrogen bonds | MDAnalysis donor/acceptor geometry; bonded same-molecule contacts excluded | Donor/protonation chemistry and complete connectivity |
| Lipid contact matrices | Unique bonded molecule pairs in each leaflet | Random-mixing normalization, not size-corrected affinity |

### Geometry and chemistry

- Choose **one anchor per physical lipid**. Ceramide-based GM1a/BGAL may span multiple topology residues; do not count every sugar as a lipid.
- Normals, enrichment and lipid contacts use circular leaflet geometry and allow **in-plane** periodic shear; shear through the configured normal fails.
- SDC4 local maps/footprint enrichment require **orthorhombic** boxes. Initial APL/MSD cohorts, fixed lipid-order leaflets and dynamically reassigned leaflets are different populations.
- Empty/undefined denominators → NaN. A present species with measured zero contacts → zero contact fraction; composition enrichment can still be undefined.
- Global membrane-relative density centers each frame on the midpoint of circular phosphate-leaflet means. It follows **translation**, not tilt or undulation.

The two **audited release TPRs** use glycolipid **chain IDs**, not `resname GM1a`. Example anchors:

```yaml
species_selections:
  POPC: "resname POPC and name P"
  CHL1: "resname CHL1 and name O3"
  GM1a: "chainID GM1a and resname CER160 and name NF"
  BGAL: "chainID BGAL and resname CER160 and name NF"
  CER160: "chainID CER160 and resname CER160 and name NF"
allow_absent_species: true
```

| Release topology | GM1a | BGAL | Free CER160 |
|---|---:|---:|---:|
| Glycolipid-containing | 24 | 58 | 0 |
| No glycolipid headgroups | 0 | 0 | 82 |

These counts and identifiers are **release-specific**. Revalidate rebuilt TPRs; `resname BGAL` alone also matches some HS sugars. For bonded lipid H bonds, select complete molecules (phospholipids/cholesterol **or** glycosphingolipid chain IDs). Incomplete bond topology invalidates molecule-level exclusions.

### Lipid neighbors and enrichment

For species A/B on an instantaneous leaflet, the unique undirected pair count `C_AB` excludes self-pairs; AB and BA table rows represent the same contacts.

- Mean neighbors per molecule: `C_AB / N_A` (A≠B), `2C_AA / N_A` (A=B).
- Possible pairs: `N_A N_B` (A≠B) or `N_A(N_A−1)/2` (A=B).
- Random-mixing enrichment = observed contact share / possible-pair share. A complete graph gives **1**; this is **not** an affinity or steric-size correction.
- Absent population/reference → NaN; an available pair with zero contacts gives zero when the leaflet has other contacts.
- Output: `extensions/lipid_contacts/{matrix,timeseries}.parquet` and `selection_audit.json`. Heatmaps average **replicas equally** and mask absent species. With completed lipid-contact statistics, species/class matrices and leaflet-separated difference heatmaps use hierarchical block-bootstrap pointwise intervals; a CI excluding zero is exploratory, **not** FDR-significant evidence. Without completed contact statistics, legacy species-only figures remain descriptive.

For matched local SDC4 lipid specificity, `A_s` is the number of species-s anchors within a chosen local disk and `C_s` is the **subset of those same molecules** contacting the protein:

| Metric | Formula |
|---|---|
| Matched local contact fraction | `C_s / A_s` |
| Matched local composition fold | `(C_s / ΣC) / (A_s / ΣA)` |

No contacts anywhere → undefined fold; present species → zero contact fraction. Legacy **unmatched** local enrichment is kept separately; it cannot replace the corrected matched measure. See [Scientific contracts](developer/scientific-contracts.md).

Other lipid outputs: `extensions/bilayer_normal/`, `extensions/lipid_footprint/`, `interactions/lipid_hydrogen_bonds/`. Framewise ratios enter ordinary replicate-aware statistics. Check grid resolution, slab width, disk radius and anchor chemistry before interpreting small differences.

### Lipid hydrogen-bond heatmap

- Rows are unordered lipid species pairs; columns are independent replicas.
- Values are sums of individual bond occupancies, equivalent to mean simultaneous atom-level H-bonds per sampled frame. They may exceed one and are not abundance-normalized.
- All saved bonds contribute, regardless of the generic individual-bond plot occupancy threshold.
- Zero denotes no observed pair bonds when both species participate in other saved bonds in that replica. Gray denotes an unobserved species or unavailable data; occupancy tables alone do not prove species absence.
- The existing figure ID and filename are retained. Individual bond occupancies and lifetimes remain available in the replica tables.

### Lipid-contact classes and statistics


- Input: per-frame unique undirected bonded-molecule pairs by species/leaflet in `extensions/lipid_contacts/matrix.parquet`. Multiple atom contacts count once; these are geometric contacts, not lipid H bonds.
- `analyses.lipid_contacts.classes` assigns each species exactly once; missing/duplicate assignments fail statistics validation. The full SDC4 YAML owns the maintained class mapping.
- Offline statistics count unordered pairs once before class aggregation, then mirror AB/BA cells for display. Same-class possible pairs are `N*(N-1)/2`; cross-class pairs are `N_A*N_B`.
- `neighbors_per_molecule` stays directional; pair counts do not. Absent populations are unavailable; populated noncontacting pairs are zero.
- Supported metrics: `pair_count_undirected`, `neighbors_per_molecule`, `enrichment` (formulas above).
- Hierarchical bootstrap resamples correlated frames and replicas; conditions are independent unless configured paired. Block length is the maximum ACF-derived length across complete metrics within replica/leaflet/grouping.
- Mean and pointwise intervals cover each leaflet × pair × metric, including system-2-minus-system-1 contrasts. Class grouping changes reporting identity, not cutoffs or affinity.

| Product | Location / identity |
|---|---|
| Replica/system statistics and contrasts | `project_summary/statistics/lipid_contacts/{replicate_statistics,system_statistics,system_comparisons}.parquet`; `level` distinguishes species/classes |
| Contrast coverage | Shared statistics coverage audit |
| Heatmaps | `project_summary/figures/lipid_contacts/lipid_contact_{matrix,difference}_...` and `lipid_contact_class_{matrix,difference}_...`; one per leaflet/metric |

Difference-map dots mark pointwise CI exclusion, **not FDR significance**. Comparable panels share color scales.

## Syndecan-4 (SDC4) mechanisms

`analyses.sdc4_mechanisms` joins the **shared source-coordinate pass**. `analyses.shared_states` fits **one** model across saved replicas during offline finalization. Its default `sdc4` preset retains the legacy geometry model; `preset: null` selects explicit generic saved scalar features without SDC4 (see [configuration](configuration.md#shared-motifs-and-saved-feature-states)). Validate topology selections before running.

| Endpoint | Reported quantities | Interpret with care |
|---|---|---|
| Protein residues (full protomers) | Per-residue protein/HS/lipid occlusion, water coordination, SASA and secondary structure | Primary site-discovery data, not a claim of binding affinity or causal coupling |
| Ectodomain | Height, outward tilt, membrane-contact state and contact fraction | Terminal orientation assumes ordered CA selection; not full flexible-surface fitting |
| TM dimer | Crossing angle, handedness and full interprotomer residue-pair contacts | GGIVG is an optional annotation/subset of the same interface; PCA axes can become unavailable |
| Predefined motifs | Optional focused contact, occlusion, exposure and proline torsion summaries | Legacy/hypothesis-driven views, not the source of discovered important residues |
| Individual HS chains | Attachment orientation, extension, Rg, anisotropy, lipid contact and membrane proximity | Bond topology; compact-chain minimum image; branches need appropriate endpoints |
| Hydration/ions | Unique oxygen/ion neighbors, per-residue states and conditioned means | Coordination, **not** electrostatic free energy |
| Local membrane | Thickness, quadratic curvature, local `-S_CH` | Comparable phosphate anchors, planar/small-slope approximation |
| Lipid density maps | TM-centered, per-leaflet maps, molecule density and fold | Maps do **not** divide by protein-excluded accessible area |
| Shared states | Replica-balanced standardized k-means; population, transitions and first/second-half diagnostics | Geometric clusters, not validated metastable states or thermodynamic free energies |

**Release topology:** each protomer has three **covalently attached** HS chains. Attachments: PROA **S39/S61/S63**, PROB **S309/S331/S333**. HS sugars share protein chain IDs, so `hs_auto` follows the **bonded glycan components**, requiring one protein attachment per chain. Rebuilt topologies need re-auditing. The audited six-replica release reports **GGIVG in both protomers**, at topology residue indices PROA 152–156 and PROB 422–426. These are zero-based topology indices, not YAML `resid` selections. A missing required motif indicates a topology/selection mismatch and should fail validation, not be treated as a missing biological motif.

- Local thickness/curvature use `surface_anchor_species` of comparable lipid headgroup heights. Quadratic curvature is a small-slope proxy in Å⁻¹.
- Protein occlusion excludes same-chain neighbors within ±2 sequence positions; partner fractions can overlap, and union fractions count each target atom once.
- State training balances input frames **per replica**. Missing-feature frames and temporal gaps change support and transitions; block-bootstrap of frames is not condition-level inference.
- Outputs: `extensions/sdc4_mechanisms/timeseries.parquet`, `selection_audit.json`, `lipid_density_maps.npz`, `hs_conditioned_solvation.parquet` and optional residue/motif/hydration tables. Project states: `project_summary/shared_states/`.
- A complete reference configuration is [`synd4_full_mechanisms.yaml`](../synd4_full_mechanisms.yaml). **Do not copy old-residue examples blindly.**

**Lipid-region reporting CSVs**

- Plotting reads saved `extensions/sdc4_mechanisms/lipid_region_specificity.parquet`; it does not rewrite replica science products.
- Display summaries go to `project_summary/reporting_exports/sdc4/<condition>/<replicate>/lipid_region_replicate_summary.csv`.
- Legacy columns, per-replica means, non-missing counts and legacy/matched-local normalizations are retained. Historical replica CSVs remain untouched.

- If current `any`-moiety data disappear for a replica/region, stale display CSVs move to `.archives/project_summary/reporting_exports/`.

### Whole-protomer contacts and individual TM tilt

With `sdc4_mechanisms.interprotomer_contacts: true`, the configured protein
selection is partitioned by the **two TM chain identities**; the full protein
sequences, not only the GGIVG motif or TM spans, are compared. The source-frame
observer writes `interprotomer_pair_frames.parquet` (sparse, observed residue
pairs with unique heavy-atom contact counts and minimum distances) and
`interprotomer_residue_frames.parquet` (every selected protein residue in
every sampled frame, including measured zeros). Two summary tables report pair
occupancy and per-residue partner counts/fractions. Identical residue numbers
on different chains remain distinct through topology indices and chain labels.
An unobserved residue pair is absent from the sparse event table but contributes
zero to the complete per-residue frame table. All distances are geometric,
not binding energies. The three interface residue profiles enter the existing
exploratory residue-response analysis. When complete interprotomer contacts are enabled,
TM-interface and GGIVG scalars are filtered from these *same residue-pair
events*; the observer does not repeat atom-distance searches for each motif.
With the complete observer disabled, a single TM–TM search retains the
legacy scalars.

**Domain-first interpretation:** inspect all-residue profiles and complete
PROA–PROB pair maps before annotating predefined sequences such as GGIVG,
NxIP or the acidic patch. Full-protein residue occlusion distinguishes the
protein, HS and lipid partner classes; full-protein SASA/DSSP and hydration
provide complementary measurements. Motif summaries and acidic-patch bridge
targets remain available as explicitly hypothesis-driven views; they are not
a substitute for residue-wide partner *identity* or full-ectodomain
lipid-residence measurements, which are not yet implemented.

With `tm_local_tilt: true`, each fitted TM axis is compared separately to the
locally fitted normals of **both** phosphate-reference leaflets around its TM
center (averaged after upward orientation). The emitted
`sdc4_tm_{A,B}_tilt_local_deg` and `tilt_global_deg` are acute inclinations
(0–90 degrees). The preexisting crossing angle between axes is unchanged.
Local normals become unavailable if either leaflet lacks five well-conditioned
anchor positions within `local_radius_A`. This is a local plane approximation,
not a general curved-membrane normal.

When `ceramide_scaffold_pooling: true`, `motif_lipid_residence` and explicit `ceramide_head`/
`ceramide_tail` moiety selections are configured, the saved
`ceramide_scaffold_pooled.parquet` combines GM1a and BGAL **molecule counts**
before calculating contact fractions; CER160 remains a separate cohort.
The same ceramide scaffold moiety is compared in both cohorts; glycan-only
contacts are not made comparable to an absent CER160 sugar population.
Zero availability produces undefined fractions, not fabricated zero contacts.
The per-frame cohort measurements are summarized in
`project_summary/statistics/ceramide_scaffold/replicate_means.parquet`;
`condition_comparisons.parquet` reports equally weighted replica means
and a system-2-minus-system-1 descriptive contrast when each system has
one unambiguous chemically distinct cohort with complete replica coverage.
There is no bootstrap or condition-level significance claim; sparse local
availability remains explicit. The per-replica raw fractions remain available.

### Protein residue water and HS sugar hydration

| Option | Measurement | Output under `extensions/sdc4_mechanisms/` |
|---|---|---|
| `residue_occlusion: true`, `residue_water_cutoff_A: 3.5` | Unique water oxygens near protein N/O; protein/HS/lipid/no-partner conditional means | `residue_occlusion.parquet` |
| `hs_sugar_water_cutoff_A: 3.5` | Unique waters near any sugar oxygen, numbered outward from covalent attachment | `hs_sugar_hydration.parquet` |

- One water can count for multiple sugars; per-sugar sums are not chain totals.
- HS profiles: `hs_water_by_position__*` by chain/position; `hs_water_by_sugar_type__*` by type mean per frame, with documented positions.
- No polar atoms means unavailable coordination. Conditional CIs preserve missing frames and require multiple supported temporal blocks.
- The fused hydration observer adds no trajectory pass. Reuse checks cutoff/frame-grid compatibility; change cutoffs with fresh output or controlled regeneration.

## Hydration of protein residues, HS sugars and membrane sites

`analyses.hydration` shares the existing fused frame loop and unique-water
counting kernel. It does **not** fit coordinates or reread the trajectory.
The configured water selection must contain exactly one oxygen per water
molecule; each selected target is measured against that water population.

```yaml
analyses:
  hydration:
    enabled: true
    water_oxygen_selection: "resname TIP3 and name OH2"
    cutoff_A: 3.5
    protein_selection: "protein"   # entire protein, not only the ectodomain
    membrane_selection: "resname POPC POPE POPS DOPC PSM and name O*"
  sdc4_mechanisms:
    hs_sugar_water_cutoff_A: 3.5   # existing opt-in, with hs_auto configured
```

`membrane_selection` selects the **hydration sites**, not merely the lipid
species. Prefer an explicitly audited chemistry-specific selection; avoid
comparing different oxygen/site populations as if they were identical.
`glycans` lists [shared glycan definitions](configuration.md#shared-glycan-definitions)
measured per sugar, chain and definition with `cutoff_A`.
When omitted, an existing `sdc4_mechanisms.lipid_contact_selection` or
`membrane.headgroup_selection` is reused if configured. HS sugar hydration
can be enabled independently through the existing
`sdc4_mechanisms.hs_sugar_water_cutoff_A` setting even when generic
hydration is disabled.

| Output | Scope |
|---|---|
| `extensions/hydration/counts.parquet` | Water counts by frame, compartment, protein residue, HS sugar or selected membrane residue |
| `extensions/hydration/aggregate_counts.parquet` | Unique water unions by glycan chain, chain sugar type, whole glycan definition (HS: `hs`), whole protein, whole membrane and membrane residue name |
| `extensions/hydration/target_metadata.parquet` | Topology residue index, glycan chain and attachment-relative position, residue chemistry, site count and cutoff |
| `extensions/hydration/glycan_attachments.parquet` | Per glycan chain: protein chain/residue/atom, topology indices and sugar sequence (required when `hydration.glycans` is set) |
| `extensions/sdc4_mechanisms/hs_sugar_hydration.parquet` | Unchanged HS per-sugar schema for the existing position/type statistics |

A water shared by two sugars contributes one count to **each** sugar, but
only one to their HS-chain union. Thus aggregate counts cannot be computed
by summing per-residue counts. Membrane targets are topology residues;
a multi-residue glycolipid is **not** automatically a single lipid molecule
in this table. For direct molecule-level lipid contacts, use the bonded
lipid-specific analyses. Raw coordination counts scale with the number
and chemistry of selected sites; compare matched selections and use
`n_sites` from metadata for site-normalized analyses. Times are ps,
cutoffs Å, and all measurements use source coordinates with PBC.

## Single- and multi-origin diffusion

### Single-origin membrane MSD

`analyses.membrane.msd.enabled: true` uses the shared frame pass. The lateral 2D Einstein relation is `MSD = 4Dt`, so:

`D (nm²/ns) = 2.5 × slope (Å²/ps)`.

Per-replicate fits and R² are descriptive, not formal independent-replica uncertainty; output: `summary/diffusion_coefficients.parquet` and `project_summary/diffusion/`.

### Optional multi-origin MSD

```yaml
analyses:
  membrane:
    msd:
      enabled: true
      multi_origin: true
      multi_origin_max_lag_frames: 1000  # null = all sampled lags
      multi_origin_particle_batch: 64
      multi_origin_fit_diagnostics: true
```

- **Separate pass:** reconstruct lipid-center displacements by incremental minimum image (optionally remove common drift); stage float64 coordinates in an on-disk memmap.
- Approximate temporary disk bytes: `24 × sampled_frames × selected_lipids`; lipid batches bound FFT memory. Temporary coordinates are deleted after success/error.
- Average all overlapping origins; lag is in **sampled frames** and lag zero is excluded from fitting. Require regular sampling, ≥4 positive lag points and a documented fit window.
- Outputs: `summary/multi_origin_msd.parquet`, `summary/multi_origin_diffusion.parquet`; project `diffusion/multi_origin_{replicates,systems}.parquet`.
- Fit diagnostics read **saved** curves. Earlier/later overlapping windows report D, R², log–log slope and origin support: ≥10 origins or 10% of sampled frames (whichever larger). Heuristic flags: D spread >25% or exponent >0.20 from 1.
- Neither a high R² nor a screen pass establishes asymptotic diffusion. Interframe PBC aliasing, correlated origins, finite size, drift, wrapping and long-lag support remain checks.

## Solvation: water and ions

`analyses.solvation` shares the fused **raw-frame** pass. One sparse periodic search per solvent class/frame provides target counts and RDF histograms. Targets and ion species must be nonoverlapping selections; choose `group_by: residue`, `fragment` or bond-derived `hs_chain` appropriately.

```yaml
analyses:
  solvation:
    enabled: true
    preset: standard
    water_selection: "resname TIP3 and name OH2"
    ion_selections: {K: "resname POT", Cl: "resname CLA"}
    targets:
      protein:
        acidic:
          selection: "protein and ((resname ASP and name OD1 OD2) or (resname GLU and name OE1 OE2))"
          group_by: residue
    search_radius_A: 8.0
    rdf_bin_width_A: 0.2
    shell_cutoffs_A: {water: 3.5, ions: 4.0}
```

**This is an illustrative selector**; audit the actual CHARMM/TPR names, protonation, water hydrogens, HS sulfate oxygens and K/Cl chemistry.

| Preset / option | Adds | Cost / meaning |
|---|---|---|
| `standard` | Unique target-solvent counts, RDF, species timeseries | No solvent-identity event tables |
| `detailed` | Identity events and candidate geometric bridges | High cardinality for all water |
| `kinetics` | Identity tracking and censored sampled-frame episodes/survival | **Not** continuous physical residence |
| `options.track_target_classes` | Restrict expensive identities to selected classes | Counts and RDF still include all target classes |
| `options.water_hbond_bridges: true` | Two different water H each donate to a distinct acceptor (angle ≥150°, O···A ≤3.5 Å defaults) | Conservative subset; excludes target-donor→water bridges |
| `grid_frames` | Three ordered noncollinear atoms per selected site for moving-frame 3D water density | Maps depend on local coordinate frame and sampled sphere |

### RDF normalization, exposure and sampling

- **Historical `rdf.parquet:g_bulk`:** solvent count / full instantaneous periodic-cell volume. It is **not** corrected for protein, lipid or glycan excluded volume.
- Optional `analyses.solvation.aqueous_reference` uses an orthorhombic membrane-centered **excluded slab** and writes `g_aqueous_reference` separately. For box length `L`, half-width `h`: accessible reference *geometric* volume `V × (1 − 2h/L)`. It does **not** correct the inaccessible part of individual radial shells.
- Half-shell accessibility can yield `g(r)=0.5` even at the correct aqueous density. Density normalization alone does not prove hydration preference.
- Cutoffs are **specified**, not automatically inferred. `shell_candidates.parquet` suggests first minima; `shell_stability.parquet` checks sampled chunks (four resolvable chunks and ≤0.5 Å spread for stable candidates). Use the **same justified chemical-site cutoff** across conditions.
- `hydration_sasa.parquet` joins saved per-residue SASA at exact times; missing constituent residues → NaN, not partial SASA. This is contextual exposure, not a correction to RDF.
- Contact episodes and Kaplan–Meier survival represent **sampled observations**; left-censored episodes excluded, right-censored at risk. Frame/episode counts are **not independent replicas**.

### Saved solvation products

Under `extensions/solvation/`:

| File(s) | Contents |
|---|---|
| `counts.parquet`, `species_timeseries.parquet`, `target_summary.parquet` | Unique per-target counts; per-class mean and hydrated fraction (≥1 solvent); descriptive per-target summary |
| `rdf.parquet`, `shell_candidates.parquet`, `shell_stability.parquet` | Normalized RDF, candidate cutoff and chunk stability |
| `target_residues.parquet`, `target_atoms.parquet`, `metadata.json` | Topology/atom/selection identity and audit |
| Optional `events`, `bridges`, `episodes`, `survival` | Identity and sampled-contact histories |
| Optional `hydration_sasa`, `aqueous_reference`, `water_density_3d` | Exposure join, reference density, local 3D map |

Species class averages weight **each configured target equally per frame**; a single water can contribute to more than one target. Ion species `ions/K` and `ions/Cl` stay separate. Legacy `ion_selection` aggregates ions; use **either** that or `ion_selections`.

Existing temporal/replica bootstrap processes `species_timeseries` (`mean_n_solvent`, `hydrated_fraction`). RDF project mean/SD per bin is descriptive; shell-averaged replica contrasts require full support. No new trajectory pass is needed for statistical reuse of these outputs.

## Bridge evidence and potassium-specific audit

A geometric bridge requires **the same solvent entity** near both configured targets in the *same frame*. It does **not** imply a chemically qualified bridge or cooperativity.

```yaml
options:
  bridges: true
  bridge_target_pairs:
    - ["protein/carboxylate/7", "hs/sulfate/200"]
  bridge_spatial_ion: ions/K
```

Use actual `target_id` strings from `target_residues.parquet`; example IDs are placeholders. Both targets must exist and be tracked.

| Output / control | Interpretation |
|---|---|
| `bridge_pair_summary.parquet` | Every configured eligible pair/species, **including observed zeros** over all sampled frames |
| `bridge_pair_timeseries.parquet` | Same-entity count and presence per frame; valid input to replicate statistics |
| `bridge_pair_shift_reference.parquet` | Up to 100 nonzero shared circular time shifts, preserving each entity and occupancy |
| `bridge_pair_control_summary.parquet` | Observed−shift mean, reference percentiles and availability |
| `bridge_spatial_reference.parquet` | Eight fixed in-plane ion translations/frame preserving ion heights and relative arrangement |
| `bridge_residence*.parquet` | Continuous/intermittent sampled same-entity episodes and censoring |

- **Unknown** pair → error, not zero. Time-shift null unavailable for irregular or fewer than four observations.
- Shift percentiles are **not** confidence intervals, p-values or independent trials. The time reference breaks alignment, not crowding; spatial translations may place ions inside solute volume.
- Episode finalization streams frame-ordered contact identities and keeps active episode state; some survival/bridge/SASA joins still have non-bounded-memory stages.
- Molecular null tests and distinct K contact-vs-solvent-separated shell boundaries need independent chemistry and spatial evidence.

### Potassium bridge release audit

`analyses.potassium_bridge_audit` performs a **separate** per-replica pass, saving results under `extensions/potassium_bridge_audit/`. Run a release topology/trajectory check directly with:

```bash
python scripts/audit_potassium_bridges.py \
  --tpr examples/data/carb-sdc4-step7_production.tpr \
  --xtc examples/data/carb-sdc4-rep1_test.xtc \
  --stride 10 --output potassium-audit-carb-rep1
```

- `chemical_sites.parquet`: bond/charge-audited acidic patch and attached HS carboxylate/sulfate/sulfamate oxygens; unbonded +1 POT identity.
- `rdf.parquet` and `rdf_peak_candidates.parquet`: 0.1 Å oxygen–K radial bins, full-cell reference, first/second peak and intervening minimum candidates.
- `bridge_frames.parquet`, `bridge_summary.parquet`: same-K occupancy by patch, HS chain/class; contact cutoffs **3, 3.5, 4, 5 Å** and steric blocker-distance thresholds **none/1.8/2.1/2.4 Å**.
- Shared-water evidence requires one water within **3.5 Å** of K and donating an H bond to the target oxygen (≤3.5 Å donor–acceptor; ≥150°).
- Compare eligible-ion populations and observed-versus-shifted reference under identical steric rules. This is geometric sensitivity, **not** insertion energy or chemical binding free energy.
- Release files have only one trajectory per condition; use independent production replicas for condition inference.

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

Heatmaps are saved under `project_summary/figures/profiles/residue_response/` (figure ID `profiles:residue_response:heatmap`). Settings: [configuration](configuration.md#residue-response-discovery).

## Practical validation and performance

1. Validate **both topologies** first: actual atom names, six HS attachments, intact lipid fragments, one anchor/molecule, target overlaps, water/ion identities and frame timing.
2. Run small standard solvation windows; inspect per-species counts, RDF shape, reference density, SASA and cutoff stability. Then activate limited kinetics/bridge sites.
3. Record total observer throughput, RSS and Parquet bytes on representative real frames. Optional benchmarks: `scripts/benchmark_solvation_real.py` (real frames) and `scripts/benchmark_lipid_contacts.py` (`batch_atoms` memory/time trade-off).
4. Check all individual replicas, frame windows, direct measured zeros versus missing fields, blocked/censored episodes and small-n test resolution.
5. Use [Scientific audit](developer/scientific-audit.md) for **measured** historical microbenchmarks; they do not predict six-replica runtime.

## Adding an analysis

Where each piece goes and how to test it: [Architecture → Adding an analysis](developer/architecture.md#adding-an-analysis). Cheap per-frame observables join the shared pass; do not add a custom bootstrap or a frame-pooled hypothesis test.

[Workflows](workflows.md) · [Scientific contracts](developer/scientific-contracts.md) · [Scientific audit](developer/scientific-audit.md)



## Independent domain, glycan and environment measurements

The former SDC4 mechanism bundle is independently selectable as
`helix_geometry`, `protein_interface`, `glycan_conformation`,
`residue_environment`, `motif_environment`, `local_membrane`,
`molecular_contacts` and `molecular_distributions`. Existing `hydration` owns
per-sugar water coordination. Shared definitions do not enable measurements.
See the [complete measurement inventory and numerical reuse policy](developer/mechanism-decomposition.md)
for estimators, units, selections, persisted products and existing consumers.
Scientific figure layouts are unchanged.
