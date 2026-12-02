# Inversion recombination controls

Compare recombination rates within common inversions to matched non-inverted segments and nearby flanks (Fig. 2c; Supplementary Fig. 13; Supplementary Table 8).

## Inputs and study settings

Use the companion APGp1 inversion callset on CHM13v2.0, CHA frequencies, recombination map, accessibility, GC/repeat annotations and chromosome-arm positions. Analysis includes inversions ≥1 kb with MAF ≥0.1; 94 pass the study filters. Large-inversion manual validation applies to the ≥10-kb set and is a separate provenance statement.

## Analysis

For each inversion, sample 3,000 equal-length accessible segments on the same chromosome, then select 20 non-overlapping controls with smallest Mahalanobis distance in GC content, repeat content and arm position. Compare the inversion rate to the geometric mean of those controls. Local baselines use equal-length windows 10, 20 or 50 kb beyond each breakpoint, shifted outward by 5 kb if they overlap another inversion. Test per-inversion log ratios with a one-sided paired Wilcoxon test and report Hodges–Lehmann ratios with 95% CIs from test inversion.

## Outputs

Per-inversion rates/control membership and pooled ratio estimates. The revised matched-control estimate is 0.56 (95% CI 0.44–0.73); the local-flank ratios are 0.65–0.69.

## Available files

| Entry | Role |
| --- | --- |
| [../05_inversion.ipynb](../05_inversion.ipynb) | Earlier inversion comparison |
| [../06_inversion_recombination_controlled.ipynb](../06_inversion_recombination_controlled.ipynb) | Existing covariate-control notebook |

## Availability

Existing notebooks are linked above. A separate finalized wrapper and the frozen study inversion/control tables are not included here.

## Interpretation

These are LD-based population rate comparisons. They support reduced inferred recombination at inversion loci without measuring individual meiotic crossover events.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).
