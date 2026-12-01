# Issue 321 saved-data visual review

Each comparison pairs the approved Session 3 v3 synthetic reference with the
integrated renderer using the same values in the saved Parquet schemas.

| Composition | Comparison | Integrated canvas at 200 dpi |
| --- | --- | --- |
| Bilayer-normal angle forest | [Side by side](bilayer_normal.jpg) | 2000 × 850 |
| DSSP chain A | [Side by side](dssp_chain_A.jpg) | 2200 × 1360 |
| DSSP chain B | [Side by side](dssp_chain_B.jpg) | 2200 × 1360 |
| Lipid-contact enrichment atlas | [Side by side](lipid_enrichment_atlas.jpg) | 2500 × 1740 |

All 4,060 exported value rows agree with the v3 source estimates and available
bounds, including missing values. All eight region spans agree. The forest
fixture additionally exercises mixed 90% and 95% levels and a saved adjusted
marker. The atlas uses the configured condition names in its panel headings.
The v3 atlas PNG is one pixel shorter than the integrated PNG at identical
physical dimensions.

Figures use synthetic inputs. The owner review on issue #321 is the gate for
catalog expansion. Real Aim 1 acceptance is tracked in #325. To render the
original-size PNG/SVG pages with CSVs and the receipt, follow the
[saved-data review instructions](../../docs/USAGE.md#saved-data-prototype-review).
