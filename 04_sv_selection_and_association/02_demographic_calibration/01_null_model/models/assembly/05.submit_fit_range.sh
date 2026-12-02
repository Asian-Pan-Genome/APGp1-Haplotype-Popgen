#!/usr/bin/env bash
# Submit selected optimization run indices after preparing the SFS.
# Usage: bash 05.submit_fit_range.sh FIRST_INDEX LAST_INDEX
# Run 03.select_best_fit.sh after the submitted fits complete.
set -e
START_IDX=$1
END_IDX=$2
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/00.config.sh"
mkdir -p "${WORK}/log"

sbatch --parsable -J ASMmom -N 1 --ntasks=1 --cpus-per-task=4 \
  -p "${PARTITION}" --mem=64G --array=${START_IDX}-${END_IDX} \
  -e "${WORK}/log/02.%A_%a.e" -o "${WORK}/log/02.%A_%a.o" \
  --wrap "bash '${HERE}/02.fit_model.sh' \${SLURM_ARRAY_TASK_ID}"
