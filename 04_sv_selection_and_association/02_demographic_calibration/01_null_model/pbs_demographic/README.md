# PBS neutral simulations

Generate neutral PBS distributions for assembly-derived CHA/OTH/AFR variants and a separate PanGenie CHB/CEU/YRI analysis. Population order follows the observed PBS calculation; the focal branches are CHA and CHB, respectively.

## Inputs

Observed PBS scores, SV VCFs, population sample lists and a recombination bedGraph. Refitting the assembly model also uses neutral SNPs and a callable-region mask. Set local paths, environments and cluster settings in [config.sh](config.sh); `ASM_DEMES_MODEL` selects the shared [assembly model](../models/assembly/README.md).

## Workflow

1. Build the folded assembly SFS, fit population history with moments and select model parameters (`01`–`03`).
2. Annotate observed SVs with allele-frequency and recombination context (`04`).
3. Simulate neutral sites in 2-Mb blocks and score PBS for the assembly model and OutOfAfrica_3G09 model separately (`05`–`06`). Array indices identify five recombination bins.
4. Merge neutral scores and calculate matched site-level P values and diagnostic q values (`07`). These q values describe individual site tests; set-level discovery FDR is defined in the [calibration workflow](../../02_calibration_and_fdr/README.md).

[submit_all.sh](submit_all.sh) schedules the preparation, fitting and simulation stages with Slurm. Dependencies include BCFtools/HTSlib, Python with NumPy, pandas, pysam, moments, demes, msprime and stdpopsim, and R/qvalue.

## Outputs

Model fits, annotated observed scores, neutral-site tables and empirical site-level probabilities under `WORK`.
