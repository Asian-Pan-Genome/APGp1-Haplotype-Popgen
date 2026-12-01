# Cluster-aware SD copy-pair analysis

Assess recombination-rate association between fixed SD copies while accounting for repeated participation of copies in multiple pairs (Fig. 2b; Supplementary Table 7).

## Inputs and study settings

Use CHM13v2.0 SD annotation, fixed panSD calls (AF = 1), MAFFT-verified copy alignments, SD-cluster IDs, segment lengths, Jukes–Cantor distances and the CHA recombination map. Analyze all eligible pairs and the length ≥10-kb subset separately.

## Analysis

Estimate partial Spearman correlations controlling for segment length and Jukes–Cantor distance, separately for interchromosomal and intrachromosomal pairs. Resample whole SD clusters in 9,999 bootstrap replicates, recalculating ranks and covariate adjustment in every replicate. Generate 9,999 genomic-control datasets with one feasible uniformly sampled integer translation per cluster per chromosome. The two-sided genomic-reference P value is `(b + 1)/10000`, using absolute correlations.

## Outputs

Subset-specific pair/cluster counts, adjusted correlations, cluster-bootstrap 95% intervals and genomic-reference P values. The revised all-pair estimate is ρ = 0.164 for 4,762 pairs in 2,070 clusters.

## Availability

Documentation only. This directory contains no study-specific executable or final input tables. The analysis described here records the revised study method; it is not an executable workflow.

## Interpretation

The association is modest and supports partly sequence-associated recombination propensity. It does not establish a causal sequence mechanism. Existing notebooks in the parent directory are earlier analyses and do not substitute for the absent finalized cluster-aware implementation.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).
