# Syndecan-4 membrane study

| File | Systems | Measures |
|---|---|---|
| [`membrane.yaml`](membrane.yaml) | Syndecan-4 and protein-free bilayers, each with and without glycolipids (2 × 2, three replicas) | Area per lipid, thickness, bilayer normal, lipid order, densities, lipid mixing, lateral MSD by leaflet and by species and leaflet in the laboratory and membrane frames; diffusion coefficients configured but disabled |
| [`protein.yaml`](protein.yaml) | The two Syndecan-4 systems | RMSD, RMSF, DSSP, SASA and burial, residue depth, protein density, helix–helix contacts and lipid enrichment around the transmembrane helices |

The systems without glycolipids keep each glycolipid's ceramide as free ceramide (CER160), and every system contains sphingomyelin: they lack the glycan headgroups, not sphingolipids. Both files use the supplied `final_traj/system-whole-rep*.xtc` files for the SDC4-containing systems; these files are **not yet verified as displacement-equivalent to raw production**. The protein-free systems use the supplied production and stitched files. MDscope itself needs no unwrapping, centering, fitting or no-jump preprocessing: displacement is reconstructed from every frame *present in the selected file* in its own cell ([Measurements](../../docs/science/measurements.md#displacement)).

## Before the first run

The SDC4-containing XTC paths are now exactly those supplied by the study owner, but no files have been opened on ARC. The topology paths are also owner-supplied. Verify the selected files **before trusting MSD**, then check on the cluster:

1. **Preprocessing audit (critical for MSD).** Record the exact commands that created each `system-whole-rep*.xtc`. A pure per-frame `-pbc whole` reconstruction that retains all native frames and their box/time data can be compatible with the new image-invariant estimator. Any centering, fitting, rotation, smoothing, downsampling, atom-subsetting or other transformation can alter the laboratory-frame MSD or its reference population. If the transformation is unknown or frame cadence was reduced, use the true production trajectory for displacement instead; do not label the processed estimate native-production diffusion. Inspect `gmx check -f` and compare file frame counts, timestamps, box dimensions and atom counts against available raw output.

2. **Time and continuity audit.** Stitched or restarted files must not repeat or rewind a time: displacement continuity breaks at such a frame, so the time origins before and after it cannot be paired.

   ```bash
   gmx check -f /projects/bevanlab/students/marionlopresti/leximembsims/production2_stitched.xtc

   # Example: check SDC4 trajectories, not only the protein-free stitched files
   gmx check -f /projects/bevanlab/students/marionlopresti/hepsulf_MD/synd4_carbmemb/final_traj/system-whole-rep1.xtc
   gmx check -f /projects/bevanlab/students/marionlopresti/hepsulf_MD/synd4_new_final/final_traj/system-whole-rep1.xtc
   ```

3. That every replica's run input matches the topology it is analysed with. The three `leximembsims` replicas share `production1.tpr`. Compare it with each replica's own run input, if one exists:

   ```bash
   gmx check -s1 production1.tpr -s2 production2.tpr
   ```

4. The output interval of the protein-free runs. The study samples every 1 ns from 100 ns, which must be a whole number of stored intervals (the Syndecan-4 run inputs store every 100 ps):

   ```bash
   gmx dump -s step7_production.tpr 2>/dev/null | grep -E 'nstxout-compressed|^ *dt '
   ```

5. **Fixed-cohort reference frame.** `leaflet_cohort.frame: 0` denotes the original stored frame index 0, not the first 100 ns analysis sample. Check that it gives a meaningful leaflet assignment; if not, choose a supported frame near the analysis-window start and consistently update both YAMLs. This changes the scientific definition of fixed-leaflet MSD.

6. Selections and counts. This reads topologies only and prints every population count. Add the protein-free counts it reports to `composition` so they are asserted from then on:

   ```bash
   mdscope validate --bind membrane.yaml
   mdscope validate --bind protein.yaml
   mdscope plan membrane.yaml --json > membrane-plan.json
   ```

## Run

Execution reads every stored frame between the first and last sampled frame, so displacement costs one full pass over each trajectory. The other measurements see only the sampled frames. Each system can be a separate job; the systems' outputs do not overlap:

```bash
mdscope execute membrane.yaml --system sdc4_gl
```

When every system has finished:

```bash
mdscope statistics membrane.yaml
mdscope publish membrane.yaml --statistics results-membrane/statistics --output publication-membrane
python -m scripts.qualification.diffusion membrane.yaml --statistics results-membrane/statistics \
    --output diffusion-qualification --factorial sdc4_gl membrane_gl sdc4_nogl membrane_nogl
```

Run `protein.yaml` the same way. Its fits have no `reference`, so each system's RMSD is measured from its own topology structure; set one common `reference` before comparing RMSD between the two systems. Memory follows the Slurm or cgroup limit unless `memory:` is set. The resource use of these trajectories has not been measured. A synthetic 2 × 2 study of 120 lipids, 12 replicas and 4000 stored frames took 42 s to execute, 28 s for statistics, 158 s to publish (peak 530 MB) and 27 s to qualify.

## Diffusion qualification

`diffusion_coefficient` stays disabled until `diffusion-qualification/qualification.md` names a qualified window for the membrane-frame runs. The criteria are pre-registered in the script:

- the replica-mean local α averages at least 0.8 over the window;
- the coefficients of the window's two log-halves agree within 10 %;
- every replica keeps at least half its time origins at the window's end;
- the window holds in every group and system of the run.

Then set `fit_window_ps` of both diffusion runs to that window (in ps), delete their `enabled: false`, and run `execute`, `statistics` and `publish` again; existing evidence is kept. If no window qualifies, report the MSD and α, not D. A coefficient from a window that failed is labelled not qualified in every figure.

Check also, before interpreting D:

- that laboratory and membrane frames differ only by collective drift (`frames_*.png`);
- that species with few molecules (GM1a: 24, GalCer: 58) have consistent replicas;
- that cholesterol, which can change leaflet within microseconds, keeps its frame-0 leaflet in the leaflet grouping.

The script's α, slope-stability and origin-count thresholds are screening criteria for candidate linear-lag windows, not proof of asymptotic Fickian diffusion. Independently inspect every replica, fit residuals and window stability before enabling D. D also depends on lateral box size through hydrodynamic finite-size effects: compare systems only after checking their actual cell sizes.

## Figures

Example figures from the synthetic study in `tests/membrane_motion_fixture.py`, a point-lipid bilayer under a fluctuating NPT cell with a known caged-then-Fickian MSD. Its collective drift is exaggerated for visibility. These figures are not results of the Syndecan-4 simulations. `python scripts/qualification/diffusion_examples.py` regenerates them (about 4 minutes) and their receipt; a test fails if an image no longer matches the receipt.

| Figure | Question it answers |
|---|---|
| ![](../../docs/assets/diffusion/baseline_msd_leaflet_membrane.png) | Baseline `mdscope publish`: how does lateral MSD differ between the four systems, and what are the direct contrasts? |
| ![](../../docs/assets/diffusion/msd_leaflet_membrane.png) | Are the replicas consistent with their mean, and where do too few origins remain (hatched)? |
| ![](../../docs/assets/diffusion/msd_species_membrane.png) | Which species move faster, in which leaflet, on one shared axis? |
| ![](../../docs/assets/diffusion/frames_leaflet.png) | How much of the laboratory-frame MSD is collective bilayer drift? |
| ![](../../docs/assets/diffusion/alpha_leaflet_membrane.png) | Is the motion subdiffusive, and from which lag does it approach the Fickian α = 1? |
| ![](../../docs/assets/diffusion/fit_window_leaflet_membrane.png) | How does D depend on the fit window, and which windows meet every criterion? |
| ![](../../docs/assets/diffusion/diffusion_leaflet_membrane.png) | What is D in the qualified window, replica by replica? |
| ![](../../docs/assets/diffusion/diffusion_species_membrane.png) | Per-species D: here no window qualifies, so the figure is marked provisional. |
| ![](../../docs/assets/diffusion/effects_leaflet_membrane.png) | Does Syndecan-4 change D within each composition, do glycolipids change it with and without the protein, and do the two effects interact? |

Intervals are over independent replicas only: each replica's D or MSD is one observation, so overlapping origins within a replica cannot inflate the sample size. With three replicas they are wide and descriptive. The effects figure shows ten intervals per group without adjustment for the number of comparisons, so an interval that excludes zero is not a test result. The interaction (Syndecan-4 + GL − Membrane + GL) − (Syndecan-4 − GL − Membrane − GL) is estimated only from replica-level coefficients; it is not a configured contrast.
