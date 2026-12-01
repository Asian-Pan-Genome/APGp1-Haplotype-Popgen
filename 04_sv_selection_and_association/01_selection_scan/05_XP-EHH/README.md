# Cross-population XP-EHH

Statistic-specific entry for the [SV selection scan](../README.md).

## Inputs and study settings

Use the polarized biallelic MAF ≥0.05 scan inputs, study population order, mask and software versions in the parent README. Edit input/output paths in the existing scripts.

## Analysis

Project the population-average genetic map to variant positions with predictGMAP. Compare CHA to AFR, preserve positive signed scores for CHA, and normalize across autosomes. Apply the regional-tail and paired demographic-P criteria in the scan overview.

## Outputs

Raw/normalized scores for the downstream observed-tail and demographic-calibration steps.

## Available files

| Entry | Role |
| --- | --- |
| [00.predict_genetic_map_positions.sh](00.predict_genetic_map_positions.sh) | Map projection |
| [01.run_xpehh_selection_scan.sh](01.run_xpehh_selection_scan.sh) | XP-EHH scan |
| [02.normalize_xpehh_scores.sh](02.normalize_xpehh_scores.sh) | Normalization |

## Availability

The listed scripts calculate individual statistics. Final regional aggregation, candidate membership and FDR require the separate calibration inputs and procedures.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).
