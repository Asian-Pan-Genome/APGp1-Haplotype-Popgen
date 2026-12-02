# Shared controlled reference-panel design

Separate panel-size and ancestry-composition effects using identical held-out genomes and panels for PanGenie and Locityper (Extended Data Fig. 6d–i; Supplementary Fig. 58; Supplementary Table 29).

## Inputs and study settings

Hold out 20 assembly-resolved diploid individuals, ten EAS and ten non-EAS, and exclude them from every donor pool. Use three independently subsampled reference-panel replicates from the same eligible pool. Panel sizes below count diploid individuals.

## Analysis

| Series | Panels | Fixed design |
| --- | --- | --- |
| Panel size | BAL40, BAL100, BAL160 | 50:50 EAS:non-EAS; 40, 100 and 160 individuals |
| Ancestry composition | EAS20, EAS50 (= BAL100), EAS80 | 100 individuals; 20%, 50% and 80% EAS |

Panel sample sets are nested within a replicate. Keep the actual replicate, donor/test IDs, ancestry groups, two haplotypes per person and sampling seeds in the run manifest. Both genotypers must receive the same design; exclude held-out private alleles from the non-test reference truth universe when required by the evaluation.

## Outputs

Shared panel memberships and input manifests. PanGenie reports allele representation, exact dosage recovery and non-reference F1; Locityper reports paired QV contrasts and haplotype availability.

## Available files

| Entry | Role |
| --- | --- |
| [../01_pangenie/controlled_panels/README.md](../01_pangenie/controlled_panels/README.md) | PanGenie evaluation |
| [../02_locityper/README.md](../02_locityper/README.md) | Locityper controlled comparisons |

## Availability

The downstream evaluation scripts are included through the linked workflows. This directory contains no finalized sampling script, frozen donor/test membership manifest or sampling seeds; the design above documents the revised study.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../README.md#data-access).
