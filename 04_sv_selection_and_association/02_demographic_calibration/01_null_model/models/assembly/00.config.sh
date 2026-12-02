#!/usr/bin/env bash
# Local input and output paths for assembly demographic inference.
export WORK="/path/to/assembly_model_work"
export ASM_NEUTRAL_SNP_VCF="/path/to/assembly.neutral.snps.vcf.gz"
export ASM_NEUTRAL_BED="/path/to/chm13.callable_neutral.bed.gz"

# Use the same autosomes, population projection and mutation rate as the source workflow.
export AUTOSOMES="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22"
export ASM_SFS_PROJ=80
export ASM_MU="1.25e-8"

# A run's random seed is SEED + its zero-based index + 1.
export SEED=260823
export MOMENTS_PERTURB=0
export MOMENTS_MAXITER=5000

# Optional Slurm submission for model inference.
export PARTITION="your_partition"
export MOMENTS_RESTARTS=1
