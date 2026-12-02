# ARG-based positive-selection scan

Scan assembly-derived and short-read SNP genealogies using an adaptation of the Speidel et al. (2019) lineage-expansion test.

## Inputs

Use dated tsinfer/tsdate tree sequences, SNP mutation mappings, sample membership and the study accessibility mask.

## Analysis

1) The tskit implementation allows polytomies and SNPs mapped to multiple nodes.
2) Exclude hits whose SNP or tree lies within 35 kb of a ≥10-kb SNP gap, or whose tree mutation-mapping ratio is ≥2.5.

## Outputs

Per-mutation/tree scan records, filtered hit lists and local-tree exports.

## Available files

| Entry | Role |
| --- | --- |
| [ts_selection.py](ts_selection.py) | Selection statistic on tskit ARGs |
| [ts_export_newick.py](ts_export_newick.py) | Local tree export and diagnostic information |
| [allele_evolve_sim.py](allele_evolve_sim.py) | Allele-frequency evolution calculation |
