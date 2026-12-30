# Scientific measurements

Coordinates and distances are in Å and time in ps unless specified. Use the recorded periodic cell for minimum-image distances. For an extended molecule, reconstruct its bonded geometry before deriving centers or shapes. Keep source and fitted coordinates separate: fitting can remove physical motion or rotate a membrane anisotropy. Displacement is reconstructed from the source trajectory's own stored frames (below); no preprocessed, unwrapped, fitted or centered copy is needed or accepted. Every quantity of one frame depends on the frame's periodic geometry, never on which lattice image a molecule or atom happens to be stored in: wrapped, whole, lattice-translated and far-unwrapped representations of the same frames give the same evidence.

```mermaid
flowchart LR
    A[Atom index and chemical role] --> R[Residue and chain context]
    A --> B[Bond-connected molecule]
    B --> P[Population: one anchor per molecule]
    R --> G[Bound measurement groups]
    P --> G
```

Molecular grouping preserves bonded ownership and chain context when residue numbers repeat. Evaluate atom, center-of-geometry and center-of-mass sites as configured. Declare absent populations explicitly. A failed required selection or a zero denominator cannot supply an eligible observation.

Use the [generated estimator contracts](../reference/measurements/index.md) for units, axes, coordinate roles, evidence and compatible figures. The [reference YAML](../../examples/reference.yaml) configures each estimator and explains each option. Its selectors and inputs are illustrative. Each reference entry shows its run fragment. Copy dependent runs and binding fields from the complete YAML. See [statistics](statistics.md) for uncertainty and support.

## Membrane geometry

![Leaflet anchors, reference normal and thickness](../assets/diagrams/membrane.svg)

### bilayer_normal

Fit a local plane to nearby anchors and measure its angular deviation from the global reference normal. The radius and minimum neighbors control which neighborhoods support a plane. A broad angular deviation may indicate curvature or fluctuating local orientation.

### thickness

Measure $h=\bar{z}_{\mathrm{upper}}-\bar{z}_{\mathrm{lower}}$ along the configured normal, using comparable anchors. The anchor chemistry defines the surfaces, so estimates from different anchor classes need separate interpretation.

### area_per_lipid

Divide the periodic projected membrane area by the eligible lipid count for each leaflet. This is a leaflet population summary and does not estimate a molecule's local area.

### lipid_order

Average signed $-S_{CH} = -\tfrac12(3\cos^2\theta-1)$ for bonded carbon–hydrogen orientations relative to the membrane normal, weighting sites within molecules and molecules within type. Specify dynamic leaflet assignment or a fixed cohort.

### signed_surface_distance

Measure a target's displacement from the configured leaflet surface or midplane along the reference normal. Axis and outward sign conventions assign different meanings to positive displacement. Compare results only with matching conventions.

## Source geometry

![Minimum-image endpoint displacement, reference angle and ordered molecular crossing](../assets/diagrams/orientation.svg)

### orientation_relative_to_reference

Measure the angle between a molecular vector and a fixed axis or site-defined vector. Directed angles distinguish opposite orientations. The axial convention identifies opposite directions, and cosine output uses a dimensionless scale.

### signed_axis_crossing_angle

Compute a handed angle between ordered molecular axes. Reversing the axes changes the signed interpretation. Use circular summaries and inspect support when angles straddle the wrap point.

### endpoint_distance

Measure $d=\|\Delta\mathbf r_{\mathrm{MI}}\|$ between two specified sites. Site weighting can change both the reference positions and the resulting distance.

### projected_endpoint_displacement

Project an ordered site displacement onto the configured axis or take the magnitude in its normal plane. Axial output retains a sign and planar output is nonnegative.

### spatial_span

Project reconstructed selected coordinates onto an axis and subtract the minimum projected coordinate from the maximum. Extreme atoms can dominate this extent.

### relative_position

Project the ordered site displacement onto each named orthogonal axis in the configured frame. Interpret each component in that frame. Changing the frame changes the observable.

### minimum_distance_proximity

Find the shortest eligible partner distance for each target, then aggregate. Zero or very short distances can indicate overlap or shared selection membership. This distance does not estimate affinity.

### dihedral_angle

Measure signed torsion from four ordered sites. The circular mean uses the argument of the mean unit phasor. An ill-defined mean direction can have insufficient support regardless of frame count.

### conformational_categories

Assign each eligible torsion to one configured bin in a complete partition of the angle circle. Report the fraction in each named bin. State labels and edges define the estimand.

## Displacement

![Lateral lag displacement and Cartesian density bins](../assets/diagrams/displacement.svg)

**Reconstruction (`native-frame-primary-cell-minimum-image-steps/destination-cell`).** A displacement is the sum of steps between consecutive *stored* frames of the trajectory, never between the sampled analysis frames. Each stored frame's anchor coordinates are first wrapped into that frame's own primary cell (fractional coordinates in $[0, 1)$ of its recorded cell vectors); each step is then the minimum image, in the destination frame's recorded cell, of the change in those wrapped coordinates:

$$\Delta\mathbf u_{i+1} = \mathbf x_{i+1}-\mathbf x_i - \mathbf n^{*}\mathsf H_{i+1},\qquad \mathbf x_i = \mathbf r_i - \lfloor \mathbf r_i\mathsf H_i^{-1}\rfloor\mathsf H_i ,$$

where $\mathbf r_i$ is the stored position in any lattice image, $\mathsf H_i$ the row-vector cell of frame $i$ (any supported skew) and $\mathbf n^{*}$ the integer vector giving the shortest result. The stream reads every stored frame from the first sampled frame through the last; analyses other than displacement still see only the sampled frames, and a configuration without displacement reads only those. Only the sum of steps between consecutive sampled frames is retained as evidence (one lateral increment per anchor and sampled frame), so storage and memory follow the sampled grid, not the stored one. Because every frame is reduced to its own primary-cell image before differencing, the input may be wrapped per atom, whole, lattice-translated per atom and frame, far from the origin, or unwrapped by a no-jump tool: equivalent images of each frame give identical steps, also when the cell changes between frames. The earlier policy (`native-frame-minimum-image-steps/destination-cell`) differenced the stored images directly; when the cell changes, $\mathbf n(\mathsf H_{i+1}-\mathsf H_i)$ of a stored image $\mathbf n$ cells away is not a lattice vector of either cell and was added to the step (a stationary anchor stored at 11 Å in a 10 Å cell and at 1 Å in the next, 11 Å cell moved 1 Å). Its evidence carries the earlier identity and is refused, never reused; run `mdscope execute` into a new output, or move the earlier displacement evidence aside.

**Constant pressure (NPT).** The steps follow the displacement-preserving, *toroidal* (TOR) convention of [von Bülow, Bullerjahn and Hummer (2020)](https://arxiv.org/abs/2003.09205), named TOR by [Bullerjahn, von Bülow, Heidari, Hénin and Hummer (2023)](https://arxiv.org/abs/2303.09418): the change in *wrapped* coordinates, minimum-imaged in the current cell. The convention assumes wrapped input, which the primary-cell reduction supplies whatever the stored images. The alternatives preserve a lattice image count instead. The heuristic scheme that von Bülow et al. showed to give unphysical long-time trajectories and grossly exaggerated diffusion coefficients takes the image of the current wrapped position nearest the previous unwrapped one in the current box. The lattice-preserving (LAT) scheme of [Kulke and Vermaas (2022)](https://doi.org/10.1021/acs.jctc.2c00327) unwraps in reduced coordinates ($\mathbf u_i = (\mathbf s_i + \mathbf n_i)\mathsf H_i$; their eq. B6, implemented by MDAnalysis `NoJump`) so that rewrapping recovers the stored frames exactly. Bullerjahn et al. (2023) found that LAT amplifies the position-dependent fluctuations that barostat rescaling causes (the image vector $\mathbf n_i\mathsf H_i$ rescales with the box, so the unwrapped position fluctuates in proportion to how far the molecule has travelled) and compromises diffusion coefficients, while TOR keeps them robust. TOR, in turn, is not reversible: rewrapping its path does not recover the stored frames, and Kulke and Vermaas reported distorted bond lengths when unwrapping GROMACS trajectories with it. MDscope never writes an unwrapped trajectory and tracks one anchor per lipid, so neither drawback applies; `tests/analyses/test_npt_displacement.py` checks that MDAnalysis `NoJump` follows its own LAT reference and that, in a fixed cell, MDAnalysis `EinsteinMSD` of its output equals MDscope's multi-origin MSD.

Each TOR step includes the barostat's affine change of the wrapped coordinates, $\mathbf x_i(\mathsf H_i^{-1}\mathsf H_{i+1}-\mathsf 1)$. Barostats scale positions about the cell origin and GROMACS keeps the coordinates it rescales in the primary cell, re-wrapping them at neighbour-search steps, so the primary-cell reduction reproduces the engine's own representative. While an anchor stays inside the cell its affine terms telescope to a bounded offset of order its position times the relative box change, which shifts the MSD by a constant and leaves its slope unchanged. At a face crossing, or for an atom the engine stored just outside the primary cell between neighbour-search steps, the engine's representative and the wrapped one differ by one cell vector, and the step differs by about one frame's box change. These differences have random sign. Their contribution to the MSD grows at most like a random walk whose rate, relative to $D$, is of order $(\delta L/L)^2$, about $10^{-6}$ for membrane boxes fluctuating by 0.1 %. Engines that scale about a different origin (for example a NAMD `cellOrigin` away from zero) differ in the same bounded way.

Continuity is a property of the whole frame. A step is unambiguous only below half the narrowest cell width: an invalid stored frame, a frame without a valid cell, or any tracked atom whose step reaches half that width ends the current continuity block, and displacement is never summed across that interval. A lag then uses only origins and targets within one block. **Limitation:** the stored trajectory must be saved often enough that no tracked atom moves half the narrowest cell width between consecutive stored frames. A larger true move is indistinguishable from a shorter one in another image and cannot be detected; a trajectory saved that sparsely cannot support displacement in any reconstruction. For membrane lipids ($D \approx 1$–$10\ \mathrm{\mu m^2/s}$, a root-mean-square lateral move of about 0.2 nm per nanosecond) saved every nanosecond in cells several nanometres wide the margin is more than an order of magnitude; a fast solvent molecule or ion saved every few nanoseconds can approach it.

Displacement is summed only along increasing stored time: a stored frame whose time does not strictly follow its predecessor (a duplicated or rewound frame where restart segments were joined with an overlap) breaks continuity there, like an unreconstructable frame, and the replica's other measurements are unaffected. Sampling (`frames.start/stop/stride`) selects the analysis origins and lags; it does not change the steps. Stored frames need not be evenly spaced.

**Reference frame (`reference_frame`).** `laboratory` (default) measures lateral displacement in the trajectory's own coordinates. `membrane` subtracts, over every interval, the equal-weight mean lateral increment of every bound lipid marker of the configured populations (both leaflets, never protein), removing the membrane's centre-of-mass drift, which is common in long simulations and can dominate a slow solute's apparent motion. The reference population includes the measured lipids themselves; for a small system this self-inclusion reduces their apparent displacement by a factor of order $1-1/N$. Neither frame is universally appropriate: removing drift is appropriate when the drift is an artefact (for example of the thermostat or of removing centre-of-mass motion of a different group) and inappropriate when the collective motion is the physics of interest. The frame and its reference population are part of each measurement's identity, so laboratory- and membrane-frame results are distinct measurements and are never contrasted with each other.

### single_origin_msd

At each elapsed time, average squared lateral displacement from the initial origin over eligible bound anchors. This diagnostic depends on the initial state.

### multi_origin_msd

At lag $\tau$, average $\|\mathbf r_\parallel(t+\tau)-\mathbf r_\parallel(t)\|^2$ over eligible anchors and valid origins within a replica. Longer lags have fewer contributing origins. Overlapping origins are temporally dependent.

### diffusion_coefficient

Fit the lateral MSD over the specified physical lag window. For two lateral dimensions $D=\mathrm{slope}/4$, with conversion from Å²/ps to nm²/ns. Treat the result as a descriptive fit and inspect whether the chosen region supports a linear regime. A periodic simulation's diffusion coefficient depends on the cell size through hydrodynamic finite-size effects (for membranes, logarithmically on the lateral box length); compare coefficients only between comparable cells, and correct them separately if an infinite-system value is needed.

Choose `fit_window_ps` from the saved multi-origin MSD, not from the trajectory window, before enabling this estimator: [`scripts/qualification/diffusion.py`](../../scripts/qualification/diffusion.py) reports local $\alpha=\mathrm d\log\mathrm{MSD}/\mathrm d\log t$, the coefficient fitted per replica over a ladder of candidate windows, the time origins left at each lag and the spread between replicas. A short-lag window is biased: lipids are caged at nanosecond lags, and a fit there overestimates the long-time coefficient (by about 1.7× in its synthetic example). Log-log $\alpha$ alone is not a linearity test: an MSD that is linear with a positive offset (the caging plateau) has $\alpha<1$ although its slope is the Fickian $4D$, while anomalous diffusion keeps lowering the local slope. The script therefore also requires the coefficient fitted over each half of the window to agree. At long lags few, strongly overlapping origins remain and replicas diverge; keep the window where every replica retains at least half its origins. A curve without such a window has no defensible Fickian coefficient: report the MSD and $\alpha$ instead.

## Spatial distributions

Every coordinate is wrapped about the grid origin into the half-open periodic interval of its cell, so a bin is measured in a frame only if it lies within half a cell length of the origin; elsewhere that frame reports an invalid denominator rather than a zero. Grids without explicit boundaries are resolved once for the study to the widest whole number of widths that every sampled cell of every replica supports (policy `periodic-support/2`, recorded in each replica's `inputs.json`), so systems and replicas are compared on one physical grid and no automatic bin is ever unsupported. A selection-centered grid (`reference: selection`) follows the centroid of the center selection's coherent image (`compact-periodic-centroid/1`): centering removes the selection's translation, not its rotation.

**Periodic face spacing (`axis-vector-along-normal/1`).** The spacing between a periodic face's lattice planes is the axis cell vector's component along the face's unit normal, so an aligned cell's spacing is exactly its length. The earlier rule (cell volume over face area) could fall one unit in the last place short: in a 60 × 60 × 100 Å cell it gave 99.99999999999999 Å, so explicit bins ending at ±50 Å had invalid denominators in every frame. Measurements whose observations use the spacing record this policy as `face_spacing` in their identity: 1D densities, membrane-referenced densities (`reference: membrane`, any rank), `thickness` and `signed_surface_distance`. Their scientific identities therefore differ from those measured under the earlier rule, which are refused and left in place rather than mixed with corrected observations (execution, interrupted streams and statistics alike); run `mdscope execute` into a new output, or move the earlier evidence aside, to measure them again. Measurements that use only a face's normal, cell or leaflet membership (`lipid_order`, `bilayer_normal`, `area_per_lipid`, fixed leaflet cohorts), Cartesian 2D/3D densities on other references and RDFs keep their identities. An automatic grid and the same grid written explicitly carry the same policy and the same identity.

### density_1d

Accumulate number or mass into slabs and divide by the per-frame bin volume. The grid origin determines what alignment the profile preserves. State the weighting whenever interpreting density magnitudes. A membrane-centered profile is supported to half the face spacing along the normal.

### density_2d

Accumulate number or mass projected into planar bins and divide by bin area. A domain-pair reference changes the coordinate frame and can reveal structure masked by a fixed laboratory frame. A rotated frame narrows the supported square to the half-width its corners leave inside the cell.

### density_3d

Accumulate number or mass in volume bins on three axes. Publication renders compatible slices at specified physical coordinates. Bin resolution controls spatial detail and occupancy. Centered on a solute (`reference: selection`), the map is a hydration or solvation density in the laboratory orientation; a solute that rotates during the sample blurs it.

### rdf

Divide radial pair counts by compatible shell-volume exposures and the configured reference number density. Bulk and aqueous reference densities answer different questions. Interpret peaks and the reference level with the selected normalization. An automatic cutoff stops at 15 Å or below the radius the periodic pair search admits in every sampled cell (just under half the narrowest cell width), whichever is smaller; an aqueous RDF considers only the orthorhombic cells its slab is measured in. The normalization itself is unchanged. Pair searches wrap coordinates into the primary cell before their single-precision grid search, so the guard band depends only on the cell size, and coordinates unwrapped far outside the cell are searched exactly as their wrapped images.

## Contacts and coordination

![Distinct contacting partners and a shared-partner bridge](../assets/diagrams/contacts.svg)

### composition_enrichment

Divide the local mole fraction by the specified matched reference mole fraction. A value above one indicates relative overrepresentation. An absent reference species can make the ratio undefined.

### contact_count

Count distinct qualifying physical entity pairs per frame. Multiple atom pairs between the same entities contribute once. The mean of a single eligible binary pair count is its occupancy.

### atom_pair_contact_count

Count qualifying atom pairs within each configured group pair. Larger selected groups offer more atom-pair opportunities. Preserve the selection when comparing counts.

### contact_neighbors_per_entity

Divide contacting entity-pair counts by eligible reference entities. For identical intermolecular types the undirected pair contributes a neighbor to both members, giving the factor of two.

### contact_pair_enrichment

Divide the observed share of contacts by the share expected from eligible possible pairs. Retain physical pair combinatorics and compare compatible populations. Sparse contacts can limit precision.

### contact_occupancy

Average the binary any-contact indicator over eligible sampled frames, $p=\sum_t I_t/N_{\mathrm{eligible}}$. A qualifying atom pair is sufficient. Increasing the cutoff generally increases the opportunities for a positive frame.

### connected_partner_fraction

Divide unique connected partners by the eligible partner population within each frame. The contact or H-bond criterion defines connection. An empty eligible population makes the fraction unavailable.

### residue_occlusion

Divide the number of unique selected target atoms with a qualifying contact by the eligible target-atom count. This proxy measures geometric contact coverage, with units and interpretation distinct from solvent-accessible area.

### coordination_count

Count distinct contacting partners around the target or configured union. Several atom contacts from the same partner contribute one partner. The selected cutoff and identity resolution control the coordination shell.

### normalized_coordination_count

Divide unique partner counts by eligible target-site counts per frame. Normalization by sites helps compare target groups of different size while preserving changes in partner chemistry and selection.

### coordination_occupancy

Record whether any partner qualifies in each eligible frame. Form target occupancies before averaging across eligible targets where population grouping is requested. The result measures presence frequency.

### shared_entity_bridge_occupancy

An eligible frame is positive when the same partner entity connects both targets under the configured geometric or hydrogen-bond criterion. Simultaneous connections to two distinct partner entities do not form a bridge.

## Hydrogen bonding

![Donor, bonded hydrogen and acceptor with angle at hydrogen](../assets/diagrams/hbond.svg)

### hydrogen_bond_occupancy

Average whether a qualifying donor–hydrogen–acceptor triplet exists in each eligible frame for the group. The criteria are donor–acceptor distance $d_{DA}$ and angle $\angle DHA$ at the bonded hydrogen. Both must pass.

### hydrogen_bond_count

Count distinct qualifying triplets per frame. A partner can participate in several triplets. Compare only like donor, hydrogen and acceptor definitions.

### unique_hbonded_partner_count

Count distinct partner entities connected by at least one qualifying triplet for the target or union. Population grouping uses per-entity averages. Multiplicity within a partner contributes once.

### hbonds_per_reference_entity

Normalize triplet counts by the number of eligible reference entities, including the two-ended convention for identical intermolecular types. Preserve the support and population definitions of the denominator.

### hbonded_neighbors_per_entity

Count distinct H-bonded neighbors per eligible reference entity. This neighbor-level quantity differs from triplet multiplicity when several bonds link the same pair.

## Structure

![Rigid alignment and principal extents of a selected structure](../assets/diagrams/structure.svg)

### radius_of_gyration

Measure the square root of the weighted mean squared distance from the weighted center. Use mass weights by default or equal weights explicitly. With a recorded cell, the selection is made whole by the reconstruction policy before its extent is measured, so periodic fragmentation never inflates it; a frame without a cell is measured as stored.

### rmsd

After superposing each frame on the reference of the run's named fit (`fit: <name>`, defined under `fits`) by that fit's sites, compute $\sqrt{N^{-1}\sum_i\|\mathbf r_i^{\mathrm{fit}}-\mathbf r_i^{\mathrm{ref}}\|^2}$ over corresponding measured atoms. Alignment removes chosen rigid-body motion and leaves deviations relative to the chosen reference.

**Alignment isolation.** Every fitted view starts from the frame's source coordinates: the fit sites and the run's measured sites are first made whole together (the reconstruction policy above) and then superposed, so no fit sees another's result and the order in which fits and runs are declared changes nothing. Source-frame measurements (geometry, membrane, contacts, densities, SASA, displacement) never see fitted coordinates. A protomer fitted on itself reports only its internal deformation, even while it moves rigidly relative to a partner; the same protomer fitted on the whole complex reports that relative motion too.

### rmsf

Compute the root mean square fluctuation about each aligned site's temporal mean and reduce at the configured residue resolution. Each run names its fit, so one study can report a chain's internal flexibility (fit on that chain) beside its motion relative to a partner (fit on the partner) from one trajectory pass. This describes fluctuations over the selected window, with sensitivity to the fit and atom selection; the fit's selection is part of the measurement's identity and its name is not.

### dssp

Classify backbone structure with the exact resolved or explicitly pinned `mkdssp` version and retain assigned states. Report per-residue occupancy of full states or explicitly grouped codes. Comparisons require compatible backbones, residue identity and state definitions. [Kabsch and Sander](https://doi.org/10.1002/bip.360221211).

![Probe access on isolated and occluded target atoms](../assets/diagrams/sasa.svg)

### sasa

Estimate atom surface exposed to a solvent probe using the configured algorithm, radii and occluders, then aggregate by residue or bonded molecular type. Report nm² and keep probe and radius settings with the estimate. Periodicity follows from the recorded cell, with no setting: with a cell, each target's overlap neighbourhood is the minimum image around it, so occluders across a periodic face occlude and molecules need no reconstruction (`minimum-image-neighborhoods/recorded-cell`); a frame without a cell is an isolated configuration. A cell too small to admit a single contributing image of every overlapping sphere leaves the frame unsupported. [Shrake and Rupley](https://doi.org/10.1016/0022-2836(73)90011-9).

### sasa_burial

Subtract matched environment SASA from isolated SASA for the same target and frame. The difference estimates lost exposed area under the chosen occluder definition and requires comparable surface settings.

### shape_anisotropy

Use the weighted gyration tensor eigenvalues $\lambda_i$ to calculate $\kappa^2 = \tfrac32\sum_i\lambda_i^2/(\sum_i\lambda_i)^2 - \tfrac12$. Values near zero indicate similar principal extents, and a nearly linear object approaches one.

## Derived statistics

### restricted_mean_episode_duration

Integrate the replica-averaged Kaplan–Meier survival curve up to the common supported horizon. Report the restricted duration in ps and inspect censoring, time gaps and horizon support before comparison.

### event_survival_function

Estimate the probability an episode persists at least to each duration using within-replica Kaplan–Meier curves and equal replica weights. Use a common duration grid and retain censoring. Sampled frames limit observed timing resolution.

### state_conditioned_mean

Average only matched outcomes observed in the specified state within each replica, then average supported replica means. The supporting population can differ by state. Inspect occupancy alongside the conditional outcome.

### correlations

Calculate within-replica Pearson or Spearman association of temporally matched observations and average supported replica coefficients. Constant inputs or insufficient paired observations can preclude an estimate. Association does not identify a causal mechanism.
