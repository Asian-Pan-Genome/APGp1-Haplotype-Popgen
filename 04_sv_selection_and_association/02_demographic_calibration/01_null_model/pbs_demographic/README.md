# PBS neutral simulations

This workflow generates neutral PBS distributions for the assembly panel (CHA/OTH/AFR; 99/40/49 diploid individuals) and, separately, PanGenie-genotyped 1KGP samples (CHB/CEU/YRI; 103/99/108).

Assembly simulations use the supplied frozen model. Folded-SFS fitting code documents its origin; PanGenie uses OutOfAfrica_3G09. Neutral sites are simulated in 2-Mb blocks, scored with the observed PBS definition and annotated for MAF/recombination matching. The five array indices are recombination bins, distinct from independent neutral replicates.

**Inputs:** Observed PBS/SV data, the recombination map and sample definitions; refitting also requires neutral SNPs and a callable mask. Set paths, environments and cluster settings in `config.sh`. `ASM_DEMES_MODEL` selects the frozen model; `submit_all.sh` retains the original fitting stages.

**Outputs:** Fits, annotated observations, neutral site tables and site-level P/q diagnostics under `WORK`. Dependencies include Python/numpy/pandas/pysam/moments/demes/msprime/stdpopsim, BCFtools/HTSlib and R/qvalue. The site-q diagnostics are separate from the paper's final site/regional discovery-count FDR, whose remaining dependencies are described in the parent calibration README.
