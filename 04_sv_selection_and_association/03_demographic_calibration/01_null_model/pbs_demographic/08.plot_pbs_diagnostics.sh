#!/usr/bin/env bash
#set -euo pipefail
set -e

HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
source "${CONDA_ACTIVATE}" "${CONDA_ENV}"

mkdir -p "${WORK}/diagnostic_plots/assembly"
mkdir -p "${WORK}/diagnostic_plots/pangenie"

python "${HERE}/08.plot_pbs_diagnostics.py" \
  --observed "${WORK}/assembly/results/assembly.PBS.empirical.with_q.tsv" \
  --null "${WORK}/assembly/null/assembly.merged.tsv.gz" \
  --tag assembly \
  --outdir "${WORK}/diagnostic_plots/assembly" \
  --maf-edges "${MAF_EDGES}" \
  --null-per-observed 100 \
  --seed "${SEED}"

python "${HERE}/08.plot_pbs_diagnostics.py" \
  --observed "${WORK}/pangenie_1kgp/results/pangenie.PBS.empirical.with_q.tsv" \
  --null "${WORK}/pangenie_1kgp/null/pangenie.merged.tsv.gz" \
  --tag pangenie \
  --outdir "${WORK}/diagnostic_plots/pangenie" \
  --maf-edges "${MAF_EDGES}" \
  --null-per-observed 100 \
  --seed "$((SEED+1))"

echo "finish!"
date
