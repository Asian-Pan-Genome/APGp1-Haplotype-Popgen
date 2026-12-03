#!/usr/bin/env bash
set -euo pipefail

# Intersect phased and assembly-based variant callsets
CHR=$1
DATA_ROOT=${APGP1_DATA_ROOT:-/path/to/APGp1}

PHASED_VCF=${PHASED_VCF:-${DATA_ROOT}/sr_160/${CHR}/CHM13-APGp1.${CHR}.recalibrated.addtag.filter.ex_tc.phased.bcf}

ASSEMBLY_VCF=${ASSEMBLY_VCF:-${DATA_ROOT}/assembly_160/${CHR}/CHM13-APGp1_MC.${CHR}.ex_tc.final.SNPs_INDELs_SVs.filtered.norm.rename.bcf}

OUTDIR=${OUTDIR:-./intersected_site_vcf/${CHR}}

THREADS=${THREADS:-8}

date

echo "[INFO] Chromosome: ${CHR}"

mkdir -p ${OUTDIR}

# Step 1. Intersect phased and assembly-based variants

echo "[INFO] Running bcftools isec..."

bcftools isec \
    ${PHASED_VCF} \
    ${ASSEMBLY_VCF} \
    -p ${OUTDIR}/isec \
    -c none \
    -n =2 \
    -Ob \
    --threads ${THREADS} \
    -W=tbi

echo "[INFO] Variant intersection completed successfully."

date
