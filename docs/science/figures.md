# Interpret figures

| Figure feature | Read as |
|---|---|
| Absolute panels | System point estimates on comparable axes |
| Contrast panels | Direct ordered differences on matched groups and windows |
| Interval bars and bands | Pointwise bounds on supported estimates |
| Gaps, missing markers and masked cells | Unavailable, ineligible or screened values as indicated by the legend |
| Spatial and pairwise scales | Shared absolute scales and a zero-centered contrast scale |

The publication bundle includes the full exact `records.jsonl`, even when figures omit groups. Use the manifest for file receipts, scientific identity, support and `not_drawn` diagnostics.

On scalar pages, read a difference such as `S4 − S1` using that page’s system key. Each forest row is a saved contrast. Neighboring panels can have different axis limits. An unavailable estimate has a missing label or × in its system slot. A fully unavailable panel keeps the slots and omits the numerical scale. Consult the exported records for individual support reasons.

## Gallery

Actual MDscope output from short synthetic fixtures with demonstration settings. Select a thumbnail for the original PNG. Each entry links its exact export and configuration. See the [gallery receipt](../assets/figures/gallery.json) for payload digests. The [composition reference](../reference/figures.md) lists compatible shapes and the configuration guide explains [how to publish](../user/publication.md).

<!-- BEGIN GENERATED figure gallery -->

### Scalar forest

Compare the Cα separation in Å. The forest shows the bootstrap interval for Plain minus Enriched.

[![scalar forest](../assets/figures/scalar_forest.png)](../assets/figures/scalar_forest.png)

[Exact numerical export](../assets/figures/bilayer.jsonl) · [Fixture configuration](../assets/figures/scalar_forest.yaml)

```yaml
publication:
  formats:
  - png
  baseline: false
  figures:
    geometry.endpoint_distance.span:
      composition: scalar_forest
```

### Structural profile

Compare fitted Cα fluctuations by residue on chain A.

[![structural profile](../assets/figures/structural_profile.png)](../assets/figures/structural_profile.png)

[Exact numerical export](../assets/figures/bilayer.jsonl) · [Fixture configuration](../assets/figures/structural_profile.yaml)

```yaml
publication:
  formats:
  - png
  baseline: false
  figures:
    structure.rmsf.backbone:
      composition: structural_profile
```

### Category estimates

Compare signed C–H order by lipid type and leaflet.

[![category estimates](../assets/figures/category_estimates.png)](../assets/figures/category_estimates.png)

[Exact numerical export](../assets/figures/bilayer.jsonl) · [Fixture configuration](../assets/figures/category_estimates.yaml)

```yaml
publication:
  formats:
  - png
  baseline: false
  figures:
    membrane.lipid_order.order:
      composition: category_estimates
```

### Category contrasts

The compact view shows only direct differences.

[![category contrasts](../assets/figures/category_contrasts.png)](../assets/figures/category_contrasts.png)

[Exact numerical export](../assets/figures/bilayer.jsonl) · [Fixture configuration](../assets/figures/category_contrasts.yaml)

```yaml
publication:
  formats:
  - png
  baseline: false
  figures:
    membrane.lipid_order.order:
      composition: category_contrasts
```

### Ordered profile

The peaks locate headgroups along the box normal.

[![ordered profile](../assets/figures/ordered_profile.png)](../assets/figures/ordered_profile.png)

[Exact numerical export](../assets/figures/bilayer.jsonl) · [Fixture configuration](../assets/figures/ordered_profile.yaml)

```yaml
publication:
  formats:
  - png
  baseline: false
  figures:
    distributions.density_1d.heads:
      composition: ordered_profile
```

### Sequence profile

Each residue has its own pointwise interval. The displayed direct contrast intervals include zero.

[![sequence profile](../assets/figures/sequence_profile.png)](../assets/figures/sequence_profile.png)

[Exact numerical export](../assets/figures/bilayer.jsonl) · [Fixture configuration](../assets/figures/sequence_profile.yaml)

```yaml
publication:
  formats:
  - png
  baseline: false
  figures:
    structure.rmsf.backbone:
      composition: sequence_profile
```

### Spatial map

The occupied bins locate the peptide in the projected xy plane.

[![spatial map](../assets/figures/spatial_map.png)](../assets/figures/spatial_map.png)

[Exact numerical export](../assets/figures/bilayer.jsonl) · [Fixture configuration](../assets/figures/spatial_map.yaml)

```yaml
publication:
  formats:
  - png
  baseline: false
  figures:
    distributions.density_2d.peptide_xy:
      composition: spatial_map
```

### Pair atlas

Peptide residues are compared with four nearby lower-leaflet anchors. Color in the contrast panel is a difference in percentage points.

[![pair atlas](../assets/figures/pair_atlas.png)](../assets/figures/pair_atlas.png)

[Exact numerical export](../assets/figures/bilayer.jsonl) · [Fixture configuration](../assets/figures/pair_atlas.yaml)

```yaml
publication:
  formats:
  - png
  baseline: false
  figures:
    contacts.contact_occupancy.peptide_pairs:
      composition: pair_atlas
```

### Dssp sequence

Shading marks runs of adjacent pointwise intervals excluding zero. Hollow points lack an interval.

[![dssp sequence](../assets/figures/dssp_sequence.png)](../assets/figures/dssp_sequence.png)

[Exact numerical export](../assets/figures/dssp_sequence.jsonl) · [Fixture configuration](../assets/figures/dssp_sequence.yaml)

```yaml
publication:
  formats:
  - png
  baseline: false
  figures:
    structure.dssp.joined:
      composition: sequence_profile
```

### Pair connectivity

Arrowheads retain pair direction. Dashed links mark unavailable intervals.

[![pair connectivity](../assets/figures/pair_connectivity.png)](../assets/figures/pair_connectivity.png)

[Exact numerical export](../assets/figures/pair_connectivity.jsonl) · [Fixture configuration](../assets/figures/pair_connectivity.yaml)

```yaml
publication:
  formats:
  - png
  baseline: false
  figures:
    contacts.contact_occupancy.ordered_demo:
      composition: pair_atlas
      connectivity:
        local_separation: 2
        tracks:
        - label: Chain A
          nodes:
          - id: A:ALA:1
            position: 1
          - id: A:SER:2
            position: 2
          - id: A:LEU:8
            position: 8
        - label: Chain B
          nodes:
          - id: B:TYR:4
            position: 4
```

### Population diagnostics

Absent lipid populations appear as labeled panels. Hollow points show observed MSD estimates without an interval.

[![population diagnostics](../assets/figures/population_diagnostics.png)](../assets/figures/population_diagnostics.png)

[Exact numerical export](../assets/figures/population_diagnostics.jsonl) · [Fixture configuration](../assets/figures/population_diagnostics.yaml)

```yaml
publication:
  formats:
  - png
  baseline: false
  figures:
    displacement.multi_origin_msd.review_msd:
      composition: ordered_profile
```

<!-- END GENERATED figure gallery -->
