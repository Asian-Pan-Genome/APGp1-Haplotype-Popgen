# HLA coalescence and posterior summaries

Compare pairwise TMRCA from assembly-derived and short-read SNP ARGs across the HLA region (Fig. 3f; Supplementary Figs. 29–32).

## Inputs and study settings

Use CHM13v2.0 chr6:29–34 Mb, matched method-specific SNP/cohort inputs and dated tsinfer/tsdate, SINGER and Relate ARGs. Average pairwise TMRCA in non-overlapping 1-kb windows and convert generations using 25 years per generation.

## Analysis

Use 12 Mya to highlight exceptionally deep coalescence and 6 Mya as the Homo–Pan reference line. Preserve distinct sampling schedules:

| Summary | Reported schedule |
| --- | --- |
| Broad HLA comparison, Supplementary Fig. 30 | Supplementary Methods describe 60 retained ARGs after 2,000 burn-in iterations, sampled every 50 iterations |
| Local posterior robustness, Supplementary Fig. 31 | Response and figure legend specify 20 ARGs after 6,000 burn-in iterations, sampled every 200 iterations |
| Existing script defaults | Current plotting code reads indices 99 through 40 from the older 100-sample run; the launch example uses `-n 100 -thin 100` |

The current defaults therefore do not reproduce the revised local posterior schedule automatically. Set the retained file list from the actual inference run before plotting. Show posterior mean, interquartile range and full range together with aligned LD, gene and recombination tracks.

## Outputs

Genome-wide/HLA summaries and local posterior profiles. Retain the actual cohort and sample indices with each plot; filenames containing `.97` are not evidence for a 99-person run.

## Available files

| Entry | Role |
| --- | --- |
| [all_chr_mask_plot.py](all_chr_mask_plot.py) | Genome-wide TMRCA visualization |
| [create_all_chr_panels.py](create_all_chr_panels.py) | Genome-wide gene panels |
| [hla_plot_integrate.py](hla_plot_integrate.py) | Cross-method HLA plot |
| [create_hla_panels.py](create_hla_panels.py) | HLA gene panels |
| [heatmap.py](heatmap.py) | HLA and comparison-region heatmaps |
| [gene_TMRCA_posterior.py](gene_TMRCA_posterior.py) | Local posterior mean and quantiles |

## Availability

The entries above contain the available implementation. Set local paths and supply the study inputs before running; large genomic inputs are external resources.

## Interpretation

Deep coalescence is compatible with long-term balancing selection but does not by itself assign selection to an individual linked gene. The revised response removes the gene-specific balancing-selection claim at BRD2.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../README.md#data-access).
