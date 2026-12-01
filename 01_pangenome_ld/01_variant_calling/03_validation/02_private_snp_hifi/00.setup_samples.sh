#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="${PIPELINE_DIR:-${SLURM_SUBMIT_DIR:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)}}"

source "${SCRIPT_DIR}/00.config.sh"
require_paths PANG_ROOT HIFI_VCF_ROOT BAM_ROOT REF EASY DIFFICULT TANDEM HOMOPOLYMER LOWMAP SEGDUP WORK
# A fresh workspace avoids retaining targets/results from a different cohort/run.
for d in targets results; do
  if [[ -d "${WORK}/${d}" ]] && [[ -n "$(find "${WORK}/${d}" -type f -print -quit)" ]]; then
    echo "ERROR: ${WORK}/${d} is not empty; choose a fresh WORK" >&2
    exit 1
  fi
done
mkdir -p "${WORK}"/{log,targets,results,summary,tmp}
PRIVATE="${PANG_ROOT}/chr1/0001.bcf"
SHARED="${PANG_ROOT}/chr1/0003.bcf"
[[ -s "${PRIVATE}" && -s "${SHARED}" ]] || { echo "ERROR: chr1 0001/0003 BCF missing" >&2; exit 1; }

bcftools query -l "${PRIVATE}" |
while read -r s; do
    dv="${HIFI_VCF_ROOT}/${s}-01/02.deepvariant/germline_chr1.vcf.bgz"
    if [[ -s "${dv}" ]]; then echo "${s}"; fi
done > "${WORK}/samples.160.txt"

n=$(wc -l < "${WORK}/samples.160.txt")
echo "HiFi-matched samples=${n}"
[[ "${n}" -eq 160 ]] || { echo "ERROR: expected 160 samples" >&2; exit 1; }

bcftools query -l "${SHARED}" > "${WORK}/samples.0003.txt"

missing=$(comm -23 <(sort "${WORK}/samples.160.txt") <(sort "${WORK}/samples.0003.txt") | wc -l)
[[ "${missing}" -eq 0 ]] || { echo "ERROR: selected samples missing from 0003" >&2; exit 1; }

[[ -s "${REF}" ]] || { echo "ERROR: edit REF in 00.config.sh: ${REF}" >&2; exit 1; }
[[ -s "${REF}.fai" ]] || samtools faidx "${REF}"
for x in EASY DIFFICULT TANDEM HOMOPOLYMER LOWMAP SEGDUP; do
    p="${!x}"
    [[ -s "${p}" ]] || { echo "ERROR: missing mask ${x}=${p}" >&2; exit 1; }
done
echo "OK: ${WORK}/samples.160.txt"
