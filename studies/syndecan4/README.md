# Syndecan-4 membrane study

| File | Systems | Measures |
|---|---|---|
| [`membrane.yaml`](membrane.yaml) | Syndecan-4 and protein-free bilayers, each with and without glycolipids (2 × 2, three replicas) | Area per lipid, thickness, bilayer normal, lipid order, densities, lipid mixing, lateral MSD by leaflet and by species and leaflet in the laboratory and membrane frames; diffusion coefficients configured but disabled |
| [`protein.yaml`](protein.yaml) | The two Syndecan-4 systems | RMSD, RMSF, DSSP, SASA and burial, residue depth, protein density, helix–helix contacts and lipid enrichment around the transmembrane helices |

The systems without glycolipids keep each glycolipid's ceramide as free ceramide (CER160), and every system contains sphingomyelin: they lack the glycan headgroups, not sphingolipids. Both files read the original production trajectories. No unwrapping, centering, fitting or no-jump processing is needed: displacement is reconstructed from every stored frame in its own cell ([Measurements](../../docs/science/measurements.md#displacement)).

## Before the first run

Paths marked `CONFIRM` in the YAML were inferred, not read. Fix them first, then check on the cluster:

1. Each trajectory's frames and times. Stitched or restarted files must not repeat or rewind a time: displacement continuity breaks at such a frame, so the time origins before and after it cannot be paired.

   ```bash
   gmx check -f /projects/bevanlab/students/marionlopresti/leximembsims/production2_stitched.xtc
   ```

2. That every replica's run input matches the topology it is analysed with. The three `leximembsims` replicas share `production1.tpr`. Compare it with each replica's own run input, if one exists:

   ```bash
   gmx check -s1 production1.tpr -s2 production2.tpr
   ```

3. The output interval of the protein-free runs. The study samples every 1 ns from 100 ns, which must be a whole number of stored intervals (the Syndecan-4 run inputs store every 100 ps):

   ```bash
   gmx dump -s step7_production.tpr 2>/dev/null | grep -E 'nstxout-compressed|^ *dt '
   ```

4. Selections and counts. This reads topologies only and prints every population count. Add the protein-free counts it reports to `composition` so they are asserted from then on:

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

Run `protein.yaml` the same way. Memory follows the Slurm or cgroup limit unless `memory:` is set. The resource use of these trajectories has not been measured. A synthetic 2 × 2 study of 120 lipids, 12 replicas and 4000 stored frames took 42 s to execute, 28 s for statistics, 158 s to publish (peak 530 MB) and 27 s to qualify.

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

D depends on the lateral box size through hydrodynamic finite-size effects. Compare it only between these similarly sized systems.

## Figures

Example figures from the synthetic study in `tests/membrane_motion_fixture.py`, a point-lipid bilayer under a fluctuating NPT cell with a known caged-then-Fickian MSD. Its collective drift is exaggerated for visibility. These figures are not results of the Syndecan-4 simulations.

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

Intervals are over independent replicas only: each replica's D or MSD is one observation, so overlapping origins within a replica cannot inflate the sample size. With three replicas they are wide and descriptive, not multiplicity-adjusted tests. The interaction (Syndecan-4 + GL − Membrane + GL) − (Syndecan-4 − GL − Membrane − GL) is estimated only from replica-level coefficients; it is not a configured contrast.
