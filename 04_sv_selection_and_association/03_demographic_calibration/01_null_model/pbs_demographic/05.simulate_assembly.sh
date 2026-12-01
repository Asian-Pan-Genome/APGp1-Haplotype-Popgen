#!/usr/bin/env bash
#set -euo pipefail
set -e
b="$1"
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
source "${CONDA_ACTIVATE}" "${CONDA_ENV}"
target=$(( (NULL_TOTAL + REC_BINS - 1)/REC_BINS ))

mkdir -p "${WORK}/assembly/null"

date

python "${HERE}/scripts/simulate_null.py" \
  --mode custom \
  --model "${ASM_DEMES_MODEL}" \
  --pops CHA OTH AFR --nind 99 40 49 \
  --rsummary "${WORK}/assembly/observed/r_bins.tsv" --rbin "${b}" \
  --target "${target}" --block-bp "${SIM_BLOCK_BP}" --dtwf "${DTWF_GENERATIONS}" \
  --maf "${PBS_MAF}" --maf-edges "${MAF_EDGES}" --mu "${ASM_MU}" \
  --seed $((SEED+100000+b*10000)) \
  --out "${WORK}/assembly/null/rbin_${b}.tsv.gz"

echo "finish!"
date
