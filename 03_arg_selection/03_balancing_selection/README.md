# 03_balancing_selection

Compare balancing selection signals using inferred pairwise time to the most common ancestor (TMRCA) between two datasets.

## Scripts

- `all_chr_mask_plot.py` — Plot the manhattan plot of pairwise TMRCAs for all chromosomes.
- `create_all_chr_panels.py` — Scan for gene hits and create the panels for whole-genome manhattan plot.
- `allele_evolve_sim.py` — Compute the probability of observing an allele frequency higher than threshold, for a given setting.
- `hla_plot_integrate.py` — Plot the pairwise TMRCAs for the HLA regions, for 3 ARG inference methods and 2 datasets.
- `create_hla_panels.py` — Scan for gene hits and create the panels for HLA plot.
- `heatmap.py` — Generate the heatmaps between 2 datasets, for HLA-genes region and the rest region.
- `gene_TMRCA_posterior.py` — Plot the pairwise TMRCAs around single genes (HLA-DPA1, MUC22, BRD2, HLA-V), with the posterior mean and quantiles from SINGER.

## SINGER posterior samples

SINGER was run with 100 MCMC samples (`-n 100 -thin 100`). The first 40 samples are discarded as burn-in. For each 1 kb window, the pairwise TMRCA is averaged over the last 60 samples (99 to 40). `create_hla_panels.py`, `heatmap.py` and `gene_TMRCA_posterior.py` use this posterior mean. `gene_TMRCA_posterior.py` also shows the 0–100% and 25–75% quantiles of the assembly samples.

<!-- directory-scaffold:start -->
## Directory navigation

Revision task IDs: `T022`.

- [Parent directory](../README.md)
- [Directory and task index](../../docs/DIRECTORY_STRUCTURE.md)

<!-- directory-scaffold:end -->
