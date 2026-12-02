# Independent PanGenie-based replication

Test whether discovery signals recur in independently genotyped 1kGP populations (Supplementary Fig. 34; Supplementary Table 15).

## Inputs and study settings

Start from the final 378 discovery IDs. Replication uses APGp1+-panel PanGenie genotypes in 103 CHB, 99 CEU and 108 YRI individuals. Recalculate sample-specific allele counts and statistic testability; the complete-genotype subset contains 248 candidates.

## Analysis

Recompute selection scans, neutral simulations, matched controls and empirical site/region P values in the replication dataset. PBS order is CHB, CEU, YRI; XP scores support CHB relative to YRI. Use the corresponding OutOfAfrica_3G09 neutral model. Replication requires concordant focal-population evidence meeting the same site/region criteria, rather than copying discovery scores.

## Outputs

378 → 248 testable → 132 replicated candidates; report exclusion reasons and the number of testable/supporting statistics per candidate.

## Available files

| Entry | Role |
| --- | --- |
| [../02_demographic_calibration/01_null_model/README.md](../02_demographic_calibration/01_null_model/README.md) | Existing PBS/haplotype neutral-simulation modules |

## Availability

Neutral-simulation code is available through the linked module. This directory documents the independent replication design; it contains no finalized replication orchestrator or frozen candidate-testability tables.

## Interpretation

Failure to meet complete-genotype requirements is not evidence against selection. Independent replication and short-read recovery use different eligibility criteria and denominators.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../README.md#data-access).
