# Historical nSL

Statistic-specific entry for the [SV selection scan](../README.md).

## Inputs and study settings

Use the polarized biallelic MAF ≥0.05 scan inputs, study population order, mask and software versions in the parent README. Edit input/output paths in the existing scripts.

## Analysis

The original scan included nSL within CHA. It was removed from the final four-statistic candidate set because of its unfavorable false-discovery calibration. Retain nSL outputs only for historical comparisons.

## Outputs

Raw/normalized scores for the downstream observed-tail and demographic-calibration steps.

## Available files

| Script | Contents |
| --- | --- |
| [00.prep_input_vcf.sh](00.prep_input_vcf.sh) | Population inputs |
| [01.run_nsl_selection_scan.sh](01.run_nsl_selection_scan.sh) | Historical scan |
| [02.normalize_nsl_scores.sh](02.normalize_nsl_scores.sh) | Normalization |
