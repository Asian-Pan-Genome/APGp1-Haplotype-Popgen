#!/usr/bin/env bash
#set -euo pipefail
set -e
b="$1"
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
source "${CONDA_ACTIVATE}" "${CONDA_ENV}"

target=$(( (NULL_TOTAL + REC_BINS - 1)/REC_BINS ))

date

mkdir -p "${WORK}/pangenie_1kgp/null"
python "${HERE}/scripts/simulate_null.py" \
  --mode stdpopsim \
  --pops CHB CEU YRI --nind 103 99 108 \
  --rsummary "${WORK}/pangenie_1kgp/observed/r_bins.tsv" --rbin "${b}" \
  --target "${target}" --block-bp "${SIM_BLOCK_BP}" --dtwf "${DTWF_GENERATIONS}" \
  --maf "${PBS_MAF}" --maf-edges "${MAF_EDGES}" \
  --seed $((SEED+200000+b*10000)) \
  --out "${WORK}/pangenie_1kgp/null/rbin_${b}.tsv.gz"

echo "finish!"
date
