# Demographic calibration and candidate definition

Calibrate observed SV selection scores against matched neutral controls and define support for the study's final four-statistic candidate set.

## Inputs

Complete eligible observed site/window scores, paired neutral site/regional scores, matching settings and ten neutral replicates. File layouts and required columns are listed in [INPUTS.md](INPUTS.md).

## Analysis

1. Rank observed site and regional scores against their eligible backgrounds. For haplotype windows, exclude the focal SV before calculating regional evidence.
2. Match neutral controls by allele frequency and genomic context: PBS uses MAF/recombination bins; haplotype statistics use focal MAF, reference-population frequency for XP scores and marker-count context for regions. Retain the matching level and control count.
3. Calculate upper-tail demographic P values as `(1 + controls ≥ observed) / (1 + number of controls)`. After observed-tail nomination, support requires both site and regional P < 0.05 for the same statistic.

The final 378-SV study set uses PBS, XP-EHH, XP-nSL and iHH12. The [observed-score rescreen](revised_observed_v1/README.md) also evaluates nSL for comparison and reports its own candidate lists.

## Workflow

The `run/` wrappers check inputs, process each statistic and merge the rescreen outputs. Their configuration and execution order are described in the [rescreen README](revised_observed_v1/README.md).

## FDR and outputs

For each statistic and combined support rule, apply identical discovery criteria to observed data and each neutral replicate. Estimate plug-in FDR as `mean(null discoveries across 10 replicates) / observed discoveries`. Report per-replicate counts and the observed testing universe; this is a set-level estimate.

Analysis outputs comprise candidate IDs, support by statistic, calibrated site/regional P values, matching metadata and null-versus-observed discovery counts. Keep the rescreen's observed-data outputs separate from the final four-statistic membership and discovery-count FDR summaries.
