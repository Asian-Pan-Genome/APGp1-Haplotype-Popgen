# Haplotype blocks and repeat-mask sensitivity

Compare marker-defined LD blocks between assembly and short-read callsets, and assess the effect of adding indels/SVs and masking repeats (Fig. 1c–d; Supplementary Figs. 7–8).

## Inputs and study settings

Use the same unrelated sample subsets, CHM13v2.0 coordinates and analyzable intervals. Prepare SNP-only, SNP–indel and SNP–indel–SV callsets. Retain variants at MAF ≥ 0.01 before the common-marker block step.

## Analysis

PLINK v1.90b7.2 uses Gabriel blocks with `--blocks-min-maf 0.05 --blocks-max-kb 10000 --blocks no-pheno-req`. Coverage calculations exclude masked bases and compare interval unions, rather than summing overlapping intervals. Repeat-mask comparisons apply the same TR/homopolymer or STR mask to the compared callsets. Local IBD-like segments are a separate HaploBlocker v1.7.2 analysis (`target_coverage=0.999`, `min_share=0.99`, `window_size=8`, `overlap_remove=TRUE`), with indels/SVs recoded to A/T markers.

## Outputs

PLINK blocks, mask-aware coverage by length class, overlaps between callsets and local HaploBlocker segments. In the revised EAS analysis, block coverage increases from 88.64% to 91.71%; after TR/homopolymer masking, the assembly excess is 24.82 Mb overall and 0.69 Mb in long blocks.

## Available files

| Entry | Role |
| --- | --- |
| [00.plink_preprocessing.sh](00.plink_preprocessing.sh) | Prepare PLINK inputs |
| [01.plink_hapblock.sh](01.plink_hapblock.sh) | Infer common-marker blocks |
| [hapblocker.R](hapblocker.R) | Local HaploBlocker comparison |
| [repeat_sensitivity/README.md](repeat_sensitivity/README.md) | Existing sensitivity scripts and their coverage-summary limitations |

## Availability

The entries above contain the available implementation. Set local paths and supply the study inputs before running; large genomic inputs are external resources.

## Interpretation

Centromere-bridging blocks describe linkage between informative flanking markers. Their span supplies no direct linkage or phase information within masked sequence.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).
