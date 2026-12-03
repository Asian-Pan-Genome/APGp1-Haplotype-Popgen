#!/usr/bin/env bash
#set -euo pipefail
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
source "${CONDA_ACTIVATE}" "${CONDA_ENV}"

date

python "${HERE}/scripts/annotate_observed.py" \
  --pbs "${ASM_OBS_PBS}" --vcf "${ASM_OBS_SV_VCF}" \
  --pop1 "${WORK}/samples/CHA.txt" \
  --pop2 "${WORK}/samples/non_EAS_AFR.txt" \
  --pop3 "${WORK}/samples/AFR.txt" \
  --names CHA non_EAS_AFR AFR \
  --expected 99 40 49 \
  --recomb "${WORK}/recomb.perbp.bed.gz" \
  --maf "${PBS_MAF}" --maf-edges "${MAF_EDGES}" --rec-bins "${REC_BINS}" \
  --out "${WORK}/assembly/observed/assembly.annotated.tsv" \
  --rout "${WORK}/assembly/observed/r_bins.tsv"

python "${HERE}/scripts/annotate_observed.py" \
  --pbs "${PG_OBS_PBS}" --vcf "${PG_OBS_SV_VCF}" \
  --pop1 "${WORK}/samples/CHB.txt" \
  --pop2 "${WORK}/samples/CEU.txt" \
  --pop3 "${WORK}/samples/YRI.txt" \
  --names CHB CEU YRI \
  --expected 103 99 108 \
  --recomb "${WORK}/recomb.perbp.bed.gz" \
  --maf "${PBS_MAF}" --maf-edges "${MAF_EDGES}" --rec-bins "${REC_BINS}" \
  --out "${WORK}/pangenie_1kgp/observed/pangenie.annotated.tsv" \
  --rout "${WORK}/pangenie_1kgp/observed/r_bins.tsv"

echo "finish!"
date
