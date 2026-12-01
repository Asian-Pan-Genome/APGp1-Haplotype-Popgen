# Graph-derived SCR identification

Construct study-specific structurally complex regions from graph-window labels (Supplementary Fig. 38; Supplementary Table 21).

## Inputs and study settings

Use CHM13v2.0 window annotations from the [companion decomposition framework](https://github.com/Hanjunmin/complex_region/tree/main/01_complexregion_decomposition): 1-kb windows with a 500-bp step and simple/CC1–CC7 labels. Upstream model generation is separate from the final SCR intervals defined here.

## Analysis

Retain CC2–CC7 windows and merge with BEDTools v2.31.1 at distance 10 kb. Combine neighboring regions when each is longer than their separation and their combined length occupies >80% of the merged span. Iteratively split until contiguous simple/CC1 sequence contributes no more than 40%. Remove regions composed entirely of simple/CC1/CC2 and retain loci >10 kb. Add 5-kb flanks for per-haplotype sequence extraction with halLiftover. PAV v3.0.0 annotations describe simple/complex SV overlap and are distinct from the inversion-source calling versions.

## Outputs

Final SCR coordinates with stable IDs and construction-stage annotations; per-haplotype lifted intervals. The study reports 2,259 SCRs, with 2,111 autosomal SCRs used for structural-haplotype analyses.

## Available files

| Entry | Role |
| --- | --- |
| [find_complex.sh](find_complex.sh) | Existing merge/split/filter command sequence |

## Availability

The study command sequence is included. It references an external `Merge_bed.py` and local window annotations not bundled here, so it is not self-contained. Obtain the upstream labels/model resources and resolve these paths before running.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../README.md#data-access).
