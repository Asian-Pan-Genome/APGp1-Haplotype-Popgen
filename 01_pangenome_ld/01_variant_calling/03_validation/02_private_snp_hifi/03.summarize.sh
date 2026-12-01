#!/usr/bin/env bash
#SBATCH -J lrval_sum
#SBATCH -c 2
#SBATCH --mem=32G
#SBATCH -t 12:00:00
set -euo pipefail
SCRIPT_DIR="${PIPELINE_DIR:-${SLURM_SUBMIT_DIR:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)}}"
source "${SCRIPT_DIR}/00.config.sh"
"${PYTHON}" "${SCRIPT_DIR}/00.check_results.py" --results "${WORK}/results" --samples "${WORK}/samples.160.txt"
"${PYTHON}" "${SCRIPT_DIR}/03.summarize.py" \
  --results "${WORK}/results" --outdir "${WORK}/summary" \
  --easy "${EASY}" --difficult "${DIFFICULT}" --homopolymer "${HOMOPOLYMER}" \
  --lowmap "${LOWMAP}" --segdup "${SEGDUP}" --tandem "${TANDEM}"
echo "Primary-carrier site summary:"
if command -v column >/dev/null 2>&1; then
  head -40 "${WORK}/summary/01.primary_carrier_site_summary.tsv" | column -t -s $'\t'
else
  head -40 "${WORK}/summary/01.primary_carrier_site_summary.tsv"
fi
echo
echo "Private all-ALT-carrier summary:"
if command -v column >/dev/null 2>&1; then
  head -40 "${WORK}/summary/02.private_all_alt_carrier_summary.tsv" | column -t -s $'\t'
else
  head -40 "${WORK}/summary/02.private_all_alt_carrier_summary.tsv"
fi
