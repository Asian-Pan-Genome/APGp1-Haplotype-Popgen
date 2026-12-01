# Historical nSL diagnostic

Statistic-specific entry for the [SV selection scan](../README.md).

## Inputs and study settings

Use the polarized biallelic MAF ≥0.05 scan inputs, study population order, mask and software versions in the parent README. Edit input/output paths in the existing scripts.

## Analysis

The original scan included nSL within CHA. It was removed from the final four-statistic candidate set because of its unfavorable false-discovery calibration. Retain nSL outputs only for historical comparisons, QQ/FDR diagnostics and the supplementary rescreen; nSL-only support cannot nominate a final candidate.

## Outputs

Raw/normalized scores for the downstream observed-tail and demographic-calibration steps.

## Available files

| Entry | Role |
| --- | --- |
| [00.prep_input_vcf.sh](00.prep_input_vcf.sh) | Population inputs |
| [01.run_nsl_selection_scan.sh](01.run_nsl_selection_scan.sh) | Historical scan |
| [02.normalize_nsl_scores.sh](02.normalize_nsl_scores.sh) | Normalization |

## Availability

The listed scripts calculate individual statistics. Final regional aggregation, candidate membership and FDR require the separate calibration inputs and procedures.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).
