# Structural-haplotype differentiation and validation

Summarize EAS–AFR structural-haplotype and within-SCR SV differentiation (Fig. 5d; Supplementary Tables 21–23), and compare automated versus manual assignments (Response Fig. 5).

## Inputs and study settings

Use the final refined signed-bundle haplotypes, population membership and conserved single-copy anchors from the common refinement pipeline. The study-wide analysis contains 2,111 autosomal SCRs; the manual comparison contains 122 regions.

## Analysis

Define within-SCR SV sites between conserved anchors and estimate Hudson Fst from within- and between-population haplotype differences. Preserve region/site IDs and their eligible haplotype denominators. Compare automated and manual classifications using adjusted Rand indices and corresponding Fst estimates. The response reports median ARI 0.99, mean ARI 0.77 and Pearson Fst correlation 0.8113.

## Outputs

Per-SCR/per-site Fst, population frequencies, structural-haplotype diagrams and validation summaries. Top-5% population differentiation is a ranking criterion, not a positive-selection test.

## Available files

| Entry | Role |
| --- | --- |
| [FST.sh](FST.sh) | Existing differentiation command sequence |
| [par_cal.py](par_cal.py) | Population comparison calculations |
| [sv_ana.py](sv_ana.py) | Bundle/SV haplotype analysis |
| [pie.sh](pie.sh) | Haplotype-distribution preparation |
| [pie.R](pie.R) | Frequency visualization |
| [struc.R](struc.R) | Structural-haplotype visualization |

## Availability

Existing calculation and visualization scripts are provided. `FST.sh` also references an external `merge.py` and local metadata that are not bundled. The full final study wrapper, 122-region ARI comparison and enrichment inputs are not included here.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).
