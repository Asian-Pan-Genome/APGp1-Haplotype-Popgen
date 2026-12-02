# Neutral models and score simulations

Generate neutral selection-score distributions for the assembly panel and, separately, PanGenie-genotyped 1KGP samples.

## Inputs

Callable autosomal SNPs, population sample lists, observed variants/scores and a CHM13 recombination map. Demographic fitting uses a folded CHA/OTH/AFR frequency spectrum projected to 80 haploid chromosomes per population, without MAF prefiltering.

## Workflow

| Module | Analysis |
| --- | --- |
| [Assembly model](models/assembly/README.md) | Infer and store the shared AFR,(CHA,OTH) model, with population sizes, splits and symmetric migration. |
| [PBS](pbs_demographic/README.md) | Generate neutral PBS site distributions across recombination bins using the shared model. |
| [Haplotype statistics](selscan_demographic/README.md) | Simulate observed marker contexts, calculate selscan statistics and normalize across autosomes. |

Assembly simulations share the supplied fitted model. PanGenie CHB/CEU/YRI simulations use the independent OutOfAfrica_3G09 model.

Set paths, software and cluster resources in each module's configuration.

## Outputs

Fitted models, simulated markers, normalized scores and metadata for neutral-control matching.

The [calibration workflow](../02_calibration_and_fdr/README.md) specifies how observed and neutral site/regional scores are paired and used for candidate support.
