# Demographic calibration and plug-in FDR

Calibrate SV selection scores against demographic null controls using a shared discovery workflow for observed data and neutral replicates.

## Workflow

1. Rank site and regional scores against their eligible backgrounds. Exclude the focal SV from haplotype window scores.
2. Match neutral controls and calculate upper-tail empirical P values: (1 + number of null scores >= query score) / (1 + number of null scores).
3. Apply the same discovery rule to each dataset. The supplied rescreen requires both site and regional top-5% ranks and both demographic P values < 0.05 for the same statistic.
4. Estimate plug-in FDR as the mean discovery count across ten neutral replicates divided by the observed discovery count for the same statistic and rule.

See [input tables](INPUTS.md) and [run instructions](calibration/README.md). The neutral-replicate entry point reuses the observed calibration script with replicate-specific inputs and reference pools.

## Outputs

Per-statistic scores, calibrated P values, matching metadata, candidate lists and candidate_counts.tsv for each dataset. Compare counts under identical discovery rules and comparable testing universes. The final FDR ratio can be calculated directly from these tables; no separate aggregation script is required.

**Please note:**
1. The supplied workflow implements a five-statistic rescreen (PBS, XP-EHH, XP-nSL, nSL, and iHH12). However, nSL was excluded from the final candidate selection because of its relatively high plug-in FDR.

2. Estimating the combined-statistic plug-in FDR additionally requires evaluating the same neutral variants across statistics under a joint simulation design that preserves dependence among the statistics. We therefore reran PBS on the same 10 simulation replicates used for the haplotype-based statistics and estimated the combined-statistic plug-in FDR.
