# PBS demographic simulations

This workflow builds neutral PBS distributions for two independent analyses: the assembly panel (CHA/OTH/AFR; 99/40/49 diploid individuals) and PanGenie-genotyped 1KGP samples (CHB/CEU/YRI; 103/99/108).

Neutral variants are simulated under the appropriate population history, scored using the observed PBS definition, and grouped by allele frequency and recombination rate. The assembly simulation reads the supplied frozen model. Folded-SFS fitting code is retained to document its origin; the PanGenie analysis uses its separate published demographic model.

Set data paths, the Conda activation script, environments and Slurm partition in `config.sh`. Inputs are observed PBS/SV data and the recombination map; demographic refitting additionally needs neutral SNPs and the callable mask. Dependencies include Python with numpy, pandas, pysam, moments, demes, msprime and stdpopsim; bcftools/HTSlib; and R with qvalue for optional diagnostics.

Outputs under `WORK` include model fits, annotated observations, neutral site scores and historical site-level P/q summaries. The five simulation-array indices are recombination bins, not independent replicates. These site-level summaries do not implement the paper's final site/region discovery-count FDR.

`submit_all.sh` retains the full fitting workflow; `cmd` records historical examples. Assembly neutral simulation uses `ASM_DEMES_MODEL` in either case.
