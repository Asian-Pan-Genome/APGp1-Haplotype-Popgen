#!/usr/bin/env bash
# PBS demographic simulation: TWO COMPLETELY SEPARATE analyses.

export ROOT="/path/to/pbs_project"
export PIPE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export WORK="${ROOT}/4.demographic_simulation"
export ASM_DEMES_MODEL="${PIPE_DIR}/../models/assembly/best_fit.yaml"
export CONDA_ENV="popgen"
export CONDA_R_ENV="R4.3.1"
export CONDA_ACTIVATE="${CONDA_ACTIVATE:-/path/to/conda/bin/activate}"
export PARTITION="your_partition"

# ---------- shared ----------
export AUTOSOMES="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22"
export PBS_MAF="0.05"
export MAF_EDGES="0.05,0.10,0.20,0.30,0.50"
export REC_BINS=5
export NULL_TOTAL=5000000
export MIN_NULL_CELL=200000
export SIM_BLOCK_BP=2000000
export DTWF_GENERATIONS=50
export SEED=260823

# Recombination bedGraph: CHR START END RATE.
# Allowed units: "cM_Mb" or "per_bp".
export RECOMB_BEDGRAPH="/path/to/autosome.bedGraph.gz"
export RECOMB_UNIT="per_bp"
#export RECOMB_UNIT="cM_Mb"

# ================================================================
# A. ASSEMBLY-DERIVED PBS
#    exact observed PBScan order:
#       pop1 = CHA          (99)
#       pop2 = non_EAS_AFR  (40)
#       pop3 = AFR          (49)
#    PBS1 is therefore the CHA branch.
# ================================================================

# High-quality neutral AUTOSOMAL SNP VCF from the assembly-derived panel.
# It must contain the sample IDs in samples/CHA.txt, samples/non_EAS_AFR.txt,
# and samples/AFR.txt. Do NOT pre-filter by MAF for demographic fitting.
export ASM_NEUTRAL_SNP_VCF="/path/to/assembly.neutral.snps.vcf.gz"

# Neutral callable mask for fitting the demographic SFS.
# Prefer easy/callable minus coding/conserved/known-selected/centromeric intervals.
export ASM_NEUTRAL_BED="/path/to/chm13.pm151b-v3.easy.bed.gz"

# Observed SV PBS output made by:
# pbscan -vcf <assembly SV VCF> -pop1 CHA.txt -pop2 non_EAS_AFR.txt -pop3 AFR.txt ...
export ASM_OBS_PBS="/path/to/assembly.sv.pbs"
export ASM_OBS_SV_VCF="/path/to/assembly.svs.vcf"

# Folded 3D SFS projection, in HAPLOID chromosomes.
# All three populations are projected to 80; OTH has exactly 80 chromosomes.
export ASM_SFS_PROJ=80
export ASM_MU="1.25e-8"
#export MOMENTS_RESTARTS=30
#export MOMENTS_PERTURB=1
export MOMENTS_RESTARTS=1
export MOMENTS_PERTURB=0
export MOMENTS_MAXITER=5000
#export MOMENTS_MAXITER=3000

# ================================================================
# B. 1KGP PANGENIE-GENOTYPED PBS SUPPORT
#    exact observed PBScan order:
#       pop1 = CHB (103)
#       pop2 = CEU (99)
#       pop3 = YRI (108)
#    PBS1 is therefore the CHB branch.
#
#    Null demography: stdpopsim HomSap/OutOfAfrica_3G09.
#    This analysis is NOT pooled with the assembly analysis.
# ================================================================

export PG_OBS_PBS="/path/to/pangenie.sv.pbs"
export PG_OBS_SV_VCF="/path/to/pangenie.svs.vcf"

# Existing 1000G Phase-3 panel file if already available.
# If absent, 00.prepare.sh will try to download the public panel.
export KG_PANEL="${PIPE_DIR}/samples/integrated_call_samples_v3.20130502.ALL.panel"
