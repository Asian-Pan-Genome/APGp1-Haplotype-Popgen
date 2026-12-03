#!/usr/bin/env bash
# Submit SFS preparation, model fitting and best-fit selection through Slurm.
# Activate the analysis environment before submission.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/00.config.sh"
mkdir -p "${WORK}/log"

sfs_job=$(sbatch --parsable -J ASMsfs -N 1 --ntasks=1 --cpus-per-task=4 \
  -p "${PARTITION}" --mem=64G \
  -e "${WORK}/log/01.%j.e" -o "${WORK}/log/01.%j.o" \
  --wrap "bash '${HERE}/01.prepare_sfs.sh'")

fit_job=$(sbatch --parsable -J ASMmom -N 1 --ntasks=1 --cpus-per-task=4 \
  -p "${PARTITION}" --mem=64G --array=0-$((MOMENTS_RESTARTS-1)) \
  -e "${WORK}/log/02.%A_%a.e" -o "${WORK}/log/02.%A_%a.o" \
  --dependency=afterok:${sfs_job} \
  --wrap "bash '${HERE}/02.fit_model.sh' \${SLURM_ARRAY_TASK_ID}")

best_job=$(sbatch --parsable -J ASMbest -N 1 --ntasks=1 --cpus-per-task=1 \
  -p "${PARTITION}" --mem=4G \
  -e "${WORK}/log/03.%j.e" -o "${WORK}/log/03.%j.o" \
  --dependency=afterok:${fit_job} \
  --wrap "bash '${HERE}/03.select_best_fit.sh'")

echo "SFS: ${sfs_job}; fits: ${fit_job}; selected model: ${best_job}"
