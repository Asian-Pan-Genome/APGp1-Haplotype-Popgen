# Within-population iHH12

Statistic-specific entry for the [SV selection scan](../README.md).

## Inputs and study settings

Use the polarized biallelic MAF ≥0.05 scan inputs, study population order, mask and software versions in the parent README. Edit input/output paths in the existing scripts.

## Analysis

Compute iHH12 within CHA and normalize across autosomes. Regional evidence is the leave-focal-out fraction of markers with normalized scores ≥2 in a non-overlapping 100-kb interval, with at least ten remaining markers. iHH12 remains one of the final four statistics.

## Outputs

Raw/normalized scores for the downstream observed-tail and demographic-calibration steps.

## Available files

| Entry | Role |
| --- | --- |
| [00.predict_genetic_map_positions.sh](00.predict_genetic_map_positions.sh) | Map projection |
| [01.run_ihh12_selection_scan.sh](01.run_ihh12_selection_scan.sh) | iHH12 scan |
| [02.normalize_ihh12_scores.sh](02.normalize_ihh12_scores.sh) | Normalization |

## Availability

The listed scripts calculate individual statistics. Final regional aggregation, candidate membership and FDR require the separate calibration inputs and procedures.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).
