# ARG-based positive-selection scan

Scan assembly-derived and short-read SNP genealogies using an adaptation of the Speidel et al. (2019) lineage-expansion test (Fig. 3b–e; Supplementary Figs. 20–28; Supplementary Tables 12–13).

## Inputs and study settings

Use dated tsinfer/tsdate tree sequences, SNP mutation mappings, sample membership and the study accessibility mask. Method assessment uses SLiM selection scenarios and stdpopsim/msprime neutral scenarios described in Supplementary Methods.

## Analysis

The tskit implementation allows polytomies and SNPs mapped to multiple nodes. Exclude hits whose SNP or tree lies within 35 kb of a ≥10-kb SNP gap, or whose tree mutation-mapping ratio is ≥2.5. Keep raw selection P values, multiple-testing significance, local-tree TMRCA and functional annotations distinct.

## Outputs

Per-mutation/tree scan records, filtered hit lists and local-tree exports. The revised TCN2 rs75680863 result is P = 7.4 × 10⁻¹² with a derived-subtree TMRCA of 687 generations; these replace earlier draft values.

## Available files

| Entry | Role |
| --- | --- |
| [ts_selection.py](ts_selection.py) | Selection statistic on tskit ARGs |
| [ts_export_newick.py](ts_export_newick.py) | Local tree export and diagnostic information |
| [allele_evolve_sim.py](allele_evolve_sim.py) | Allele-frequency evolution calculation |

## Availability

The scan, tree-export and allele-evolution scripts are included. The complete original SLiM model files, benchmark orchestrator and final figure-input tables are not included here.

## Interpretation

Signals identify candidate selected lineages. A linked SNP with a strong scan score is not necessarily the causal variant.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../README.md#data-access).
