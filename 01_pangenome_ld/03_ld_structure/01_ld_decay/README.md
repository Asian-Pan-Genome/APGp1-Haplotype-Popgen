# Population LD decay

Compare LD decay in assembly-derived and statistically phased short-read callsets (Fig. 1b; Supplementary Fig. 6).

## Inputs and study settings

Use the 258 unrelated individuals after KING filtering, with matched population-specific sample lists, autosomal SNPs and MAF ≥ 0.01. Coordinates are T2T-CHM13v2.0.

## Analysis

Run PopLDdecay v3.43 with `-MaxDist 100 -OutType 2` for each callset and population. Use identical marker filters and distance bins for comparisons; retain the actual eligible pair counts behind each distance-bin average.

## Outputs

Population/callset LD-decay summaries and decay curves.

## Available files

| Entry | Role |
| --- | --- |
| [popLDdecay.subset.sh](popLDdecay.subset.sh) | Subset and run PopLDdecay |
| [classify.py](classify.py) | Prepare LD classes |
| [plot_kd.py](plot_kd.py) | Plot decay summaries |
| [plot_ld_decay_multi_pop.sh](plot_ld_decay_multi_pop.sh) | Multiple-population plotting entry |

## Availability

The entries above contain the available implementation. Set local paths and supply the study inputs before running; large genomic inputs are external resources.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).
