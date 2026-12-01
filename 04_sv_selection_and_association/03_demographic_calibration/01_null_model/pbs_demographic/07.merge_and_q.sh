#!/usr/bin/env bash
#set -euo pipefail
set -e

HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
source "${CONDA_ACTIVATE}" "${CONDA_ENV}"

merge_null () {
  local base="$1"
  local prefix="$2"
  local first=1
  {
    for ((b=0;b<REC_BINS;b++)); do
      f="${base}/null/rbin_${b}.tsv.gz"
      [[ -s "${f}" ]] || { echo "missing ${f}" >&2; exit 1; }
      if [[ "${first}" -eq 1 ]]; then zcat "${f}"; first=0
      else zcat "${f}" | tail -n +2
      fi
    done
  } | bgzip -c > "${base}/null/${prefix}.merged.tsv.gz"
}

merge_null "${WORK}/assembly" assembly
merge_null "${WORK}/pangenie_1kgp" pangenie

python "${HERE}/scripts/empirical_p.py" \
  --obs "${WORK}/assembly/observed/assembly.annotated.tsv" \
  --null "${WORK}/assembly/null/assembly.merged.tsv.gz" \
  --min-cell "${MIN_NULL_CELL}" \
  --out "${WORK}/assembly/results/assembly.PBS.empirical.p.tsv"

python "${HERE}/scripts/empirical_p.py" \
  --obs "${WORK}/pangenie_1kgp/observed/pangenie.annotated.tsv" \
  --null "${WORK}/pangenie_1kgp/null/pangenie.merged.tsv.gz" \
  --min-cell "${MIN_NULL_CELL}" \
  --out "${WORK}/pangenie_1kgp/results/pangenie.PBS.empirical.p.tsv"

source "${CONDA_ACTIVATE}" "${CONDA_R_ENV}"

Rscript "${HERE}/scripts/add_q.R" \
  "${WORK}/assembly/results/assembly.PBS.empirical.p.tsv" \
  "${WORK}/assembly/results/assembly.PBS.empirical.with_q.tsv" \
  "${WORK}/assembly/results/assembly.PBS.empirical.q05.tsv"

Rscript "${HERE}/scripts/add_q.R" \
  "${WORK}/pangenie_1kgp/results/pangenie.PBS.empirical.p.tsv" \
  "${WORK}/pangenie_1kgp/results/pangenie.PBS.empirical.with_q.tsv" \
  "${WORK}/pangenie_1kgp/results/pangenie.PBS.empirical.q05.tsv"

echo "finish!"
date
