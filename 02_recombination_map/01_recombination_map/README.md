# CHA recombination-map inference

Infer paired assembly-derived and short-read recombination maps for 99 unrelated APGp1-CHA individuals (Fig. 2a; Supplementary Fig. 11).

## Inputs and study settings

Use autosomal biallelic SNPs on CHM13v2.0 and the same CHA sample subset. SMC++ v1.15.2 estimates demographic history from 100 to 500,000 generations with mutation rate 1.25 × 10⁻⁸; gaps exceeding 100 kb without called variants are treated as missing.

## Analysis

Build Pyrho likelihood tables using the Moran approximation at 300 haplotypes, then downsample to 198. Infer maps in unphased diploid mode with block penalty 35 and a window of 60 SNP markers. The window is defined by marker count, not a fixed number of bases.

## Outputs

Per-chromosome population-level recombination estimates and logs for each callset.

## Available files

| Entry | Role |
| --- | --- |
| [01_smcpp.sh](01_smcpp.sh) | SMC++ input and demographic history |
| [02_pyrho_maketable.sh](02_pyrho_maketable.sh) | Likelihood table |
| [03_pyrho_hyperparam.sh](03_pyrho_hyperparam.sh) | Hyperparameter evaluation |
| [04_pyrho_optimize.sh](04_pyrho_optimize.sh) | Map inference |

## Availability

The entries above contain the available implementation. Set local paths and supply the study inputs before running; large genomic inputs are external resources.

## Interpretation

Because inference uses unphased mode, the expanded assembly SNP callset contributes directly to the maps; these estimates do not demonstrate a direct benefit from assembly phasing or provide individual crossover maps.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../README.md#data-access).
