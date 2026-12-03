# HLA coalescence and posterior summaries

Compare pairwise TMRCA from assembly-derived and short-read SNP ARGs across the HLA region.

## Analysis

1) Use CHM13v2.0 chr6:29–34 Mb, matched method-specific SNP/cohort inputs and dated tsinfer/tsdate, SINGER and Relate ARGs.
2) Average pairwise TMRCA in non-overlapping 1-kb windows and convert generations using 25 years per generation.
3) Use 12 Mya to highlight exceptionally deep coalescence and 6 Mya as the Homo–Pan reference line.

## Available files

| Entry | Role |
| --- | --- |
| [all_chr_mask_plot.py](all_chr_mask_plot.py) | Genome-wide TMRCA visualization |
| [create_all_chr_panels.py](create_all_chr_panels.py) | Genome-wide gene panels |
| [hla_plot_integrate.py](hla_plot_integrate.py) | Cross-method HLA plot |
| [create_hla_panels.py](create_hla_panels.py) | HLA gene panels |
| [heatmap.py](heatmap.py) | HLA and comparison-region heatmaps |
| [gene_TMRCA_posterior.py](gene_TMRCA_posterior.py) | Local posterior mean and quantiles |
