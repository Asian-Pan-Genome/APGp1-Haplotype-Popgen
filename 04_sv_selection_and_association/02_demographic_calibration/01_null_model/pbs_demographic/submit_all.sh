#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
mkdir -p "${WORK}/log"

# Everything is submitted from the command line with sbatch --wrap.
j0=$(sbatch --parsable -J PBSprep -N 1 --ntasks=1 --cpus-per-task=1 \
  -p "${PARTITION}" --mem=8G -e "${WORK}/log/00.%j.e" -o "${WORK}/log/00.%j.o" \
  --wrap "bash ${HERE}/00.prepare.sh")
echo "00.prepare = ${j0}"

j4=$(sbatch --parsable -J PBSobs -N 1 --ntasks=1 --cpus-per-task=2 \
  -p "${PARTITION}" --mem=32G -e "${WORK}/log/04.%j.e" -o "${WORK}/log/04.%j.o" \
  --dependency=afterok:${j0} \
  --wrap "bash ${HERE}/04.annotate_observed.sh")
echo "04.observed annotation = ${j4}"

j5=$(sbatch --parsable -J ASMnull -N 1 --ntasks=1 --cpus-per-task=2 \
  -p "${PARTITION}" --mem=24G --array=0-$((REC_BINS-1)) \
  -e "${WORK}/log/05.%A_%a.e" -o "${WORK}/log/05.%A_%a.o" \
  --dependency=afterok:${j4} \
  --wrap "bash ${HERE}/05.simulate_assembly.sh \${SLURM_ARRAY_TASK_ID}")
echo "05.assembly null = ${j5}"

j6=$(sbatch --parsable -J PGnull -N 1 --ntasks=1 --cpus-per-task=2 \
  -p "${PARTITION}" --mem=24G --array=0-$((REC_BINS-1)) \
  -e "${WORK}/log/06.%A_%a.e" -o "${WORK}/log/06.%A_%a.o" \
  --dependency=afterok:${j4} \
  --wrap "bash ${HERE}/06.simulate_pangenie.sh \${SLURM_ARRAY_TASK_ID}")
echo "06.PanGenie null = ${j6}"

j7=$(sbatch --parsable -J PBSemp -N 1 --ntasks=1 --cpus-per-task=4 \
  -p "${PARTITION}" --mem=32G -e "${WORK}/log/07.%j.e" -o "${WORK}/log/07.%j.o" \
  --dependency=afterok:${j5}:${j6} \
  --wrap "bash ${HERE}/07.merge_and_p.sh")
echo "07.empirical P = ${j7}"

echo
echo "Final job: ${j7}"
echo "squeue -j ${j0},${j4},${j5},${j6},${j7}"
