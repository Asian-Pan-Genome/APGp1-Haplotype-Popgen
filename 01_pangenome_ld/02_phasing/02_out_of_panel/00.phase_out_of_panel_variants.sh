#!/usr/bin/env bash
set -euo pipefail

# Phase out-of-panel variants using in-panel scaffolds
CHR=$1
DATA_ROOT=${APGP1_DATA_ROOT:-/path/to/APGp1}

INPUT_VCF=${INPUT_VCF:-${DATA_ROOT}/assembly_160/${CHR}/CHM13-APGp1_MC.${CHR}.ex_tc.final.SNPs_INDELs_SVs.filtered.norm.rename.bcf}

OVERLAPPED_SITES=${OVERLAPPED_SITES:-../01_in_panel/intersected_site_vcf/${CHR}/isec/overlapped.sites.txt}

GENETIC_MAP=${GENETIC_MAP:-${DATA_ROOT}/resources/maps/${CHR}.t2t.scaled.gmap.gz}

PREFIX=$(basename ${INPUT_VCF} .bcf)
OUTDIR=${RESULT_ROOT:-.}/${CHR}
mkdir -p "$OUTDIR"

SCAFFOLD_VCF=${SCAFFOLD_VCF:-${OUTDIR}/${PREFIX}.1kg.in_panel.no_missing.bcf}

PHASED_VCF=${PHASED_VCF:-${OUTDIR}/${PREFIX}.1kg.in_panel_scaffolding.phased.full.bcf}

OUT_OF_PANEL_VCF=${OUT_OF_PANEL_VCF:-${OUTDIR}/${PREFIX}.1kg.out_of_panel.phased.full.bcf}

THREADS=${THREADS:-24}

date

echo "[INFO] Chromosome: ${CHR}"

# Step 1. Extract in-panel scaffold variants

echo "[INFO] Extracting scaffold variants..."

bcftools view \
    -R ${OVERLAPPED_SITES} \
    ${INPUT_VCF} \
    --threads ${THREADS} | \
bcftools +fill-tags \
    --threads ${THREADS} \
    - \
    -- -t AN,AC,AF,MAF,F_MISSING,MAC:1=MAC,HWE | \
bcftools view \
    -i 'F_MISSING==0' \
    -Ob \
    -o ${SCAFFOLD_VCF} \
    --threads ${THREADS} \
    -W=tbi

# Step 2. Perform statistical phasing

echo "[INFO] Running statistical phasing..."

phase_common_static \
    --input ${INPUT_VCF} \
    --scaffold ${SCAFFOLD_VCF} \
    --output ${PHASED_VCF} \
    --thread ${THREADS} \
    --map ${GENETIC_MAP} \
    --region ${CHR}

# Step 3. Extract out-of-panel variants

echo "[INFO] Extracting out-of-panel phased variants..."

bcftools view \
    -T ^${OVERLAPPED_SITES} \
    ${PHASED_VCF} \
    -Ob \
    -o ${OUT_OF_PANEL_VCF} \
    --threads ${THREADS} \
    -W=tbi

echo "[INFO] Out-of-panel phasing completed successfully."

date
