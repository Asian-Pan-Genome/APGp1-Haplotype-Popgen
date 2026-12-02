# 8q21.2 VNTR architecture and methylation

Characterize the REXO1L VNTR array, comparative repeat organization and methylation (Fig. 5b; Supplementary Figs. 40–41).

## Inputs and study settings

Use gap-free human structural haplotypes, human/ape repeat motifs, available HiFi/ONT methylation calls and the corresponding centromeric comparison tracks. Retain platform, tissue, coverage and reference identity with each methylation summary.

## Analysis

The approximately 863-kb reference locus contains 12.2-kb repeat units; observed haplotypes have 26–233 copies and frequent orientation switches. Compare repeat architecture in humans and apes. Summarize CpG methylation in the VNTR, its flanks and centromeric comparisons with consistent inclusion rules. The reported flanking LD is maximum D′ 0.871 and median SNP r² 0.0475.

## Outputs

Repeat-copy/orientation diagrams, ape motif comparisons and platform-labeled methylation summaries.

## Available files

| Entry | Role |
| --- | --- |
| [motif.fa](motif.fa) | Human repeat motif |
| [Apes.motif.fa](Apes.motif.fa) | Ape repeat motifs |
| [ONT_methy.sh](ONT_methy.sh) | Existing ONT methylation commands |
| [hifi_methy.sh](hifi_methy.sh) | Existing HiFi methylation commands |

## Availability

Motif sequences and methylation command examples are included. Supply their local read/model paths. The complete study-wide methylation-summary and architecture-plot wrappers are not bundled.

## Interpretation

Centromere-like sequence and methylation features motivate mechanistic hypotheses. They do not establish centromere activity or direct suppression of meiotic recombination at this locus.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).
