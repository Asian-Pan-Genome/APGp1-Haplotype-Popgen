# Locityper classification robustness

Assess sample-split reproducibility and retention of locus labels under thresholds/resampling.

## Inputs and study settings

Split 160 APGp1 EAS individuals into two non-overlapping groups of 80. Stratify the 86 public non-EAS individuals into two groups of 43. Exclude 14 public EAS individuals whose QVs used a different metric construction.

## Analysis

Evaluate nine combinations of no-call cutoffs (2.5%, 5%, 10%) and median EAS ΔQV cutoffs (0.5, 1, 2). Cap QV at 45. Compare labels with overall agreement, Cohen’s κ and macro-F1. The chosen default is no-call ≥10% under both panels for Locityper-refractory loci; remaining loci are Panel-saturated at median EAS ΔQV ≤1 and Panel-responsive above 1. Assess sampling retention with 1,000 stratified individual bootstrap replicates and joint retention across thresholds and resamples.

## Outputs

Subset-specific labels, confusion matrices, agreement metrics and per-locus threshold/sampling/joint retention. The final whole-set categories are 3 refractory, 54 saturated and 211 responsive loci.

## Available files

| Entry | Role |
| --- | --- |
| [../README.md](../README.md) | Classification overview |
| [../panel_evaluation/02_classify_loci.py](../panel_evaluation/02_classify_loci.py) | Classification script |
