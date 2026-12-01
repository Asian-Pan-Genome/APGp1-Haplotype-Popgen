# Neutral models and score simulations

The assembly scan uses a folded CHA/OTH/AFR frequency spectrum from callable autosomal SNPs without MAF prefiltering, projected to 80 haploid chromosomes per population. moments fits an AFR,(CHA,OTH) model with population-specific sizes, splits and symmetric migration.

The supplied frozen assembly model is shared by [PBS](pbs_demographic/README.md) and [haplotype-statistic simulations](selscan_demographic/README.md). PBS simulates neutral sites across recombination bins; the haplotype workflow generates ten autosomal replicates with observed marker templates. PanGenie CHB/CEU/YRI simulations use the separate OutOfAfrica_3G09 model.

**Inputs:** Frozen model/sample definitions, observed variants and scores, a CHM13 recombination map and callable-region resources. **Outputs:** Neutral variants, normalized scores and matching metadata. Edit module configurations for local data, software and cluster settings. Paired site/regional construction and final discovery-count FDR are downstream steps documented in the [calibration module](../02_calibration_and_fdr/README.md).
