#!/usr/bin/env bash
# SELSCAN DEMOGRAPHIC SIMULATION V2
# XP-EHH / XP-nSL share one marker family; nSL / iHH12 share another.
# Both families are generated from the SAME neutral genealogy in each replicate/chromosome.

export ROOT="/path/to/selection_results"
export PIPE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export WORK="${ROOT}/selscan_demographic_simulation_v2"
export CONDA_ENV="popgen"
export CONDA_R_ENV="R4.3.1"
export PARTITION="your_partition"

# Exact binaries used for the observed scan.
export SELSCAN_BIN="/path/to/selscan"
export NORM_BIN="/path/to/norm"
export BCFTOOLS_BIN="bcftools"

# ------------------------- shared design -------------------------
export AUTOSOMES="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22"
export N_REPS=10                 # compute-controlled first pass; increase to 20 for final sensitivity if needed
export SEED=260828
export DTWF_GENERATIONS=20
export MAF=0.05
export MAF_EDGES="0.00,0.01,0.05,0.10,0.20,0.30,0.40,0.50"
export REF_MAF_EDGES="0.00,0.01,0.05,0.10,0.20,0.30,0.50"

# Oversimulate neutral mutations, then ascertain two marker sets separately.
export SIM_MUTATION_MULTIPLIER=10
export SIM_POOL_FACTOR=20        # per-window/per-MAF reservoir target relative to observed demand
export SIM_POOL_MIN=100
export SIM_POOL_MAX=5000

# Exact norm defaults corresponding to your observed command: norm --STAT --files ... --bp-win
export NORM_FREQ_BINS=100        # default --bins; not passed explicitly
export WINDOW_BP=100000          # default --winsize
export WINDOW_MIN_SNP=10         # default --min-snps
export NORM_CRIT_VAL=2.0         # default --crit-val
export WINDOW_QBINS=10           # default --qbins; native norm output retained for QC

# Formal window rule used by this pipeline:
#   100-kb non-overlapping window, SNPs ONLY, focal one-sided tail.
# Primary window metric follows norm --bp-win concept: fraction of SNPs with normalized score >= 2.
# Mean normalized SNP score is emitted as a SECONDARY sensitivity metric.
export WINDOW_PRIMARY="frac_high"

# Matching for empirical P.
export RECOMB_BINS=10
export DENSITY_BINS=5
export REF_MAF_BINS=5
export MIN_NULL_CELL=1000

# Sequence-resolved SV classification. Strict SNP = REF/ALT one base each; SV >=50 bp or INFO/SVTYPE present.
# Short indels/other complex alleles are marker_class=OTHER: used in haplotypes, excluded from SNP windows and SV tests.
export SV_MIN_BP=50

# If your observed selscan call used extra flags not shown in the screenshots, add them verbatim here.
export SELSCAN_EXTRA_XPEHH=""
export SELSCAN_EXTRA_XPNSL=""
export SELSCAN_EXTRA_NSL=""
export SELSCAN_EXTRA_IHH12=""

# CHM13 chromosome lengths.
export REFERENCE_FAI="/path/to/chm13v2.0.fa.fai"

# Spatially varying CHM13 recombination map used for neutral ancestry and for simulated selscan maps.
# Format: CHR START END RATE. RATE unit controlled below.
export RECOMB_COORDS="one_based_inclusive"
export RECOMB_BEDGRAPH="/path/to/autosome.bedGraph"
export RECOMB_UNIT="per_bp"      # cM_Mb or per_bp

# Existing PBS v2 work. Assembly reuses your frozen moments/Demes model; no demographic re-fitting here.
export PBS_V2_WORK="/path/to/pbs_project/4.demographic_simulation"
export ASM_DEMES_MODEL="${PIPE_DIR}/../models/assembly/best_fit.yaml"

# ------------------------- A. assembly track -------------------------
export ASM_POPS="CHA OTH AFR"
export ASM_NIND="99 40 49"
export ASM_FOCAL="CHA"
export ASM_MIDDLE="OTH"
export ASM_REF="AFR"
export ASM_MU="1.25e-8"

# XP family: XP-EHH and XP-nSL MUST be identical marker sets.
export ASM_XP_FOCAL_VCF_PATTERN="${ROOT}/vcfwave/8.xp-EHH/vcf/{chr}/{chr}.CHA.polar.panmasked.maf5pct.vcf.gz"
export ASM_XP_REF_VCF_PATTERN="${ROOT}/vcfwave/8.xp-EHH/vcf/{chr}/{chr}.AFR.polar.panmasked.maf5pct.vcf.gz"
export ASM_XP_CHECK_FOCAL_VCF_PATTERN="${ROOT}/vcfwave/11.xp-nSL/vcf/{chr}/{chr}.CHA.polar.panmasked.maf5pct.vcf.gz"
export ASM_XP_CHECK_REF_VCF_PATTERN="${ROOT}/vcfwave/11.xp-nSL/vcf/{chr}/{chr}.AFR.polar.panmasked.maf5pct.vcf.gz"

# Within-pop family: nSL and iHH12 MUST be identical marker sets.
export ASM_WITHIN_VCF_PATTERN="${ROOT}/vcfwave/10.nSL/vcf/{chr}/{chr}.CHA.polar.panmasked.maf5pct.vcf.gz"
export ASM_WITHIN_CHECK_VCF_PATTERN="${ROOT}/vcfwave/13.ihh12/vcf/{chr}/{chr}.CHA.polar.panmasked.maf5pct.vcf.gz"

# Raw observed selscan outputs. NOTE: in selscan v2.0 XP stats can output focal MAF < 0.05 loci; within stats are MAF-filtered by default.
export ASM_RAW_XPEHH_GLOB="${ROOT}/vcfwave/8.xp-EHH/CHA_vs_AFR/chr*/chr*.polar.panmasked.maf5pct.xpehh.out"
export ASM_RAW_XPNSL_GLOB="${ROOT}/vcfwave/11.xp-nSL/CHA_vs_AFR/chr*/chr*.polar.panmasked.maf5pct.xpnsl.out"
export ASM_RAW_NSL_GLOB="${ROOT}/vcfwave/10.nSL/CHA/chr*/chr*.polar.panmasked.maf5pct.nsl.out"
export ASM_RAW_IHH12_GLOB="${ROOT}/vcfwave/13.ihh12/CHA/chr*/chr*.polar.panmasked.maf5pct.ihh12.out"

export ASM_PBS_SV_TABLE="${PBS_V2_WORK}/assembly/results/assembly.PBS.empirical.with_q.tsv"

# ------------------------- B. PanGenie / 1KGP track -------------------------
export PG_POPS="CHB CEU YRI"
export PG_NIND="103 99 108"
export PG_FOCAL="CHB"
export PG_MIDDLE="CEU"
export PG_REF="YRI"

# Set PG_ROOT to the directory containing 8.xp-EHH, 10.nSL, 11.xp-nSL, 13.ihh12 for the PanGenie track.
export PG_ROOT="/path/to/pangenie_results"
export PG_XP_FOCAL_VCF_PATTERN="${PG_ROOT}/8.xp-EHH/vcf/{chr}/{chr}.CHB.polar.panmask.maf5pct.restoreSVTYPE.vcf.gz"
export PG_XP_REF_VCF_PATTERN="${PG_ROOT}/8.xp-EHH/vcf/{chr}/{chr}.YRI.polar.panmask.maf5pct.restoreSVTYPE.vcf.gz"
export PG_XP_CHECK_FOCAL_VCF_PATTERN="${PG_ROOT}/11.xp-nSL/vcf/{chr}/{chr}.CHB.polar.panmask.maf5pct.restoreSVTYPE.vcf.gz"
export PG_XP_CHECK_REF_VCF_PATTERN="${PG_ROOT}/11.xp-nSL/vcf/{chr}/{chr}.YRI.polar.panmask.maf5pct.restoreSVTYPE.vcf.gz"
export PG_WITHIN_VCF_PATTERN="${PG_ROOT}/10.nSL/vcf/{chr}/{chr}.CHB.polar.panmask.maf5pct.restoreSVTYPE.vcf.gz"
export PG_WITHIN_CHECK_VCF_PATTERN="${PG_ROOT}/13.ihh12/vcf/{chr}/{chr}.CHB.polar.panmask.maf5pct.restoreSVTYPE.vcf.gz"

export PG_RAW_XPEHH_GLOB="${PG_ROOT}/8.xp-EHH/CHB_vs_YRI/chr*/chr*.polar.panmask.maf5pct.xpehh.out"
export PG_RAW_XPNSL_GLOB="${PG_ROOT}/11.xp-nSL/CHB_vs_YRI/chr*/chr*.polar.panmask.maf5pct.xpnsl.out"
export PG_RAW_NSL_GLOB="${PG_ROOT}/10.nSL/CHB/chr*/chr*.polar.panmask.maf5pct.nsl.out"
export PG_RAW_IHH12_GLOB="${PG_ROOT}/13.ihh12/CHB/chr*/chr*.polar.panmask.maf5pct.ihh12.out"

export PG_PBS_SV_TABLE="${PBS_V2_WORK}/pangenie_1kgp/results/pangenie.PBS.empirical.with_q.tsv"

# ------------------------- SLURM resources -------------------------
export SIM_CPUS=4
export SIM_MEM="64G"
export SELSCAN_CPUS=8
export SELSCAN_MEM="32G"
export NORM_CPUS=2
export NORM_MEM="32G"

# Keep simulated VCFs by default for QC. Set to 1 only after the workflow is validated.
export CLEAN_SIM_VCF=0
