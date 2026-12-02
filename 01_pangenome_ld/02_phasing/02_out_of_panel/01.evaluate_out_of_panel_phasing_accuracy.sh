#!/usr/bin/env bash
set -euo pipefail

# Evaluate out-of-panel phasing accuracy using WhatsHap
CHR=$1
DATA_ROOT=${APGP1_DATA_ROOT:-/path/to/APGp1}
SAMPLE=$2

INPUT_DIR=${INPUT_DIR:-${DATA_ROOT}/assembly_160}

ASSEMBLY_VCF=${ASSEMBLY_VCF:-${INPUT_DIR}/${CHR}/CHM13-APGp1_MC.${CHR}.ex_tc.final.SNPs_INDELs_SVs.filtered.norm.rename.bcf}

OUT_OF_PANEL_VCF=${OUT_OF_PANEL_VCF:-${RESULT_ROOT:-.}/${CHR}/CHM13-APGp1_MC.${CHR}.ex_tc.final.SNPs_INDELs_SVs.filtered.norm.rename.1kg.out_of_panel.phased.full.bcf}

OUTDIR=${RESULT_ROOT:-.}/${CHR}

date

echo "[INFO] Chromosome: ${CHR}"
echo "[INFO] Sample: ${SAMPLE}"

mkdir -p ${OUTDIR}

# Step 1. Evaluate phasing accuracy

echo "[INFO] Running WhatsHap compare..."

whatshap compare \
    --sample ${SAMPLE} \
    --switch-error-bed ${OUTDIR}/${SAMPLE}.assem.1kgp.out_of_panel.ser.bed \
    --longest-block-tsv ${OUTDIR}/${SAMPLE}.assem.1kgp.out_of_panel.longest-block.tsv \
    --tsv-pairwise ${OUTDIR}/${SAMPLE}.assem.1kgp.out_of_panel.pairwise.tsv \
    ${ASSEMBLY_VCF} \
    ${OUT_OF_PANEL_VCF}

echo "[INFO] Out-of-panel phasing evaluation completed successfully."

date
