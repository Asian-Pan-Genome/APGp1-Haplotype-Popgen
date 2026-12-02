# Population branch statistic

Statistic-specific entry for the [SV selection scan](../README.md).

## Inputs and study settings

Use the polarized biallelic MAF ≥0.05 scan inputs, study population order, mask and software versions in the parent README. Edit input/output paths in the existing scripts.

## Analysis

Use PBScan site scores and Hudson-Fst-based branch lengths with focal/order CHA, OTH, AFR. Calculate regional PBS from 100-SNP windows with a 50-SNP step. For a focal SV, retain the maximum score among overlapping windows; site and region support must be calibrated separately.

## Outputs

Raw/normalized scores for the downstream observed-tail and demographic-calibration steps.

## Available files

| Entry | Role |
| --- | --- |
| [01.run_pbs_selection_scan_site.sh](01.run_pbs_selection_scan_site.sh) | Site PBS |
| [02.run_pbs_selection_scan_window.sh](02.run_pbs_selection_scan_window.sh) | Window PBS |

## Availability

The listed scripts calculate individual statistics. Final regional aggregation, candidate membership and FDR require the separate calibration inputs and procedures.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).
