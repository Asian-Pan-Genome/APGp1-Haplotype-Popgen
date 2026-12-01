#!/usr/bin/env bash
#SBATCH -J lrval_samplecat
#SBATCH -c 2
#SBATCH --mem=32G
#SBATCH -t 12:00:00

set -euo pipefail

SCRIPT_DIR="${PIPELINE_DIR:-${SLURM_SUBMIT_DIR:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)}}"
source "${SCRIPT_DIR}/00.config.sh"
"${PYTHON}" "${SCRIPT_DIR}/00.check_results.py" --results "${WORK}/results" --samples "${WORK}/samples.160.txt"

"${PYTHON}" "${SCRIPT_DIR}/04.private_sample_stratified.py" \
    --results "${WORK}/results" \
    --samples "${WORK}/samples.160.txt" \
    --out "${WORK}/summary/04.private_sample_by_category.tsv" \
    --split-dir "${WORK}/summary/04.private_sample_by_category" \
    --easy "${EASY}" \
    --difficult "${DIFFICULT}" \
    --homopolymer "${HOMOPOLYMER}" \
    --lowmap "${LOWMAP}" \
    --segdup "${SEGDUP}" \
    --tandem "${TANDEM}"

echo "Output: ${WORK}/summary/04.private_sample_by_category.tsv"
