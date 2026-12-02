# Graph-derived SCR identification

Construct study-specific structurally complex regions from graph-window labels.

## Inputs and study settings

Use CHM13v2.0 window annotations from the [companion decomposition framework](https://github.com/Hanjunmin/complex_region/tree/main/01_complexregion_decomposition): 1-kb windows with a 500-bp step and simple/CC1–CC7 labels. Upstream model generation is separate from the final SCR intervals defined here.

## Analysis steps

1) Retain CC2–CC7 windows and merge with BEDTools v2.31.1 at distance 10 kb.
2) Combine neighboring regions when each is longer than their separation and their combined length occupies >80% of the merged span.
3) Iteratively split until contiguous simple/CC1 sequence contributes no more than 40%.
4) Remove regions composed entirely of simple/CC1/CC2 and retain loci >10 kb.
5) Add 5-kb flanks for per-haplotype sequence extraction with halLiftover.
6) PAV v3.0.0 annotations describe simple/complex SV overlap.

## Outputs

Final SCR coordinates with stable IDs and construction-stage annotations; per-haplotype lifted intervals. The study reports 2,259 SCRs, with 2,111 autosomal SCRs used for structural-haplotype analyses.
