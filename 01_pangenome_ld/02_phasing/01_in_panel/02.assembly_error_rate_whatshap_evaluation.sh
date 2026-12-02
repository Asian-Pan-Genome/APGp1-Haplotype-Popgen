#!/usr/bin/env bash
set -euo pipefail

# Evaluate phasing switch errors using WhatsHap
CHR=$1
DATA_ROOT=${APGP1_DATA_ROOT:-/path/to/APGp1}
SAMPLE=$2

DATA_DIR=${DATA_DIR:-./intersected_site_vcf}

BENCHMARK_VCF=${BENCHMARK_VCF:-${DATA_ROOT}/trio_ngs/${CHR}/${CHR}.phased.recalibrated.addtag.filter.masked.vcf.gz}

DATA_VCF=${DATA_VCF:-${DATA_DIR}/${CHR}/isec/0001.bcf}

OUTDIR=${RESULT_ROOT:-.}/${CHR}

date

echo "[INFO] Chromosome: ${CHR}"
echo "[INFO] Sample: ${SAMPLE}"

mkdir -p ${OUTDIR}

# Step 1. Evaluate switch errors

echo "[INFO] Running WhatsHap compare..."

whatshap compare \
    --sample ${SAMPLE} \
    --switch-error-bed ${OUTDIR}/${SAMPLE}.overlap.assem.1kgp.ser.bed \
    --longest-block-tsv ${OUTDIR}/${SAMPLE}.overlap.assem.1kgp.longest-block.tsv \
    --tsv-pairwise ${OUTDIR}/${SAMPLE}.overlap.assem.1kgp.pairwise.tsv \
    ${BENCHMARK_VCF} \
    ${DATA_VCF}

echo "[INFO] Switch error evaluation completed successfully."

date
