# Demographic calibration and final candidate definition

Document candidate filtering and set-level plug-in FDR for the final 378-SV analysis (Supplementary Table 14; Supplementary Fig. 33).

## Inputs and study settings

Use the complete eligible observed site/region score universes, the frozen CHA/OTH/AFR demographic model, matched neutral controls and ten neutral simulation replicates. The formal analysis uses demographic simulation; genome-matched/KNN results are outside the final analysis.

## Analysis

Compute upper-tail probabilities as `(1 + number of controls ≥ observed)/(1 + number of controls)`. Match PBS controls by MAF (0.05–0.10, 0.10–0.20, 0.20–0.30, 0.30–0.50) and five recombination bins, relaxing matching when a pool has fewer than 200,000 controls. Haplotype-statistic matching uses focal MAF and reference-population frequency for XP scores, relaxing at fewer than 300 controls; region controls use three marker-count quantile bins. Retain the actual matching level and control count for every test.

Require site and region demographic P <0.05 for the same statistic after observed-tail nomination. Historical filtering gave 511 → 412; removing the 34 nSL-only candidates gives the frozen final **378**. The final four statistics are PBS, XP-EHH, XP-nSL and iHH12, with 120 candidates supported by at least two.

For each statistic, the four-statistic union and the ≥2-statistic set, replay identical discovery criteria on every neutral replicate. Estimate plug-in FDR as `mean(null discovery count across 10 replicates) / observed discovery count`. Keep per-replicate counts and the observed test universe. The revised reported estimates are 0.39 for the 378-SV union, 0.35 for the 120-SV ≥2 set and 0.19 for the 144 PBS-supported candidates. These are set-level estimates, not per-variant q values.

## Outputs

Candidate IDs, per-statistic support/testability, demographic site/region P values, matching metadata and a null-mean/observed FDR table. Retain candidate IDs rather than applying a post hoc count target.

## Available files

| Entry | Role |
| --- | --- |
| [revised_observed_v1/README.md](revised_observed_v1/README.md) | Supplied five-statistic observed-data rescreen |
| [INPUTS.md](INPUTS.md) | Rescreen input contract |

## Availability

The supplied rescreen reconstructs ranks from complete observed backgrounds and includes nSL for supplementary comparisons. The frozen final-membership assembly and complete ten-replicate FDR replay driver are not supplied. This README documents the final study definition without presenting the rescreen as an exact reconstruction of 378 candidates.

## Interpretation

Statistics are partially correlated. The candidates prioritize linked SVs on selected haplotypes; they are not individually established causal variants or genome-wide significant discoveries.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).
