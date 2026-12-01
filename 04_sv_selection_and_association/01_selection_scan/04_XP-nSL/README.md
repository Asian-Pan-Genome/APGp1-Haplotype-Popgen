# Cross-population XP-nSL

Statistic-specific entry for the [SV selection scan](../README.md).

## Inputs and study settings

Use the polarized biallelic MAF ≥0.05 scan inputs, study population order, mask and software versions in the parent README. Edit input/output paths in the existing scripts.

## Analysis

Compare CHA to AFR and preserve the signed normalized score: positive values support CHA. Normalize across autosomes. Apply the same leave-focal-out regional-tail rule and separate site/region demographic P values as in the scan overview.

## Outputs

Raw/normalized scores for the downstream observed-tail and demographic-calibration steps.

## Available files

| Entry | Role |
| --- | --- |
| [00.prep_input_vcf.sh](00.prep_input_vcf.sh) | Population inputs |
| [01.run_xpnsl_selection_scan.sh](01.run_xpnsl_selection_scan.sh) | XP-nSL scan |
| [02.normalize_xpnsl_scores.sh](02.normalize_xpnsl_scores.sh) | Normalization |

## Availability

The listed scripts calculate individual statistics. Final regional aggregation, candidate membership and FDR require the separate calibration inputs and procedures.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).
