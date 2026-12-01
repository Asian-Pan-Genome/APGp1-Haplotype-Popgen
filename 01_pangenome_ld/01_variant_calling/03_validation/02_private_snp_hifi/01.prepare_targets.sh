#!/usr/bin/env bash
#SBATCH -J lrval_targets
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 12:00:00
#SBATCH --array=1-22%22
set -euo pipefail

SCRIPT_DIR="${PIPELINE_DIR:-${SLURM_SUBMIT_DIR:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)}}"
source "${SCRIPT_DIR}/00.config.sh"
CHR="chr${SLURM_ARRAY_TASK_ID}"
SAMPLES="${WORK}/samples.160.txt"
[[ -s "${SAMPLES}" ]] || { echo "Run 00.setup_samples.sh first" >&2; exit 1; }
PRIVATE="${PANG_ROOT}/${CHR}/0001.bcf"
SHARED="${PANG_ROOT}/${CHR}/0003.bcf"

# Do not trust stale INFO/AF in subsets: AC/AN/MAC/MAF are recomputed directly from GT.
bcftools view -S "${SAMPLES}" -Ou "${PRIVATE}" |
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' |
"${PYTHON}" "${SCRIPT_DIR}/01.prepare_targets.py" --samples "${SAMPLES}" --out-root "${WORK}/targets" --chrom "${CHR}" --set-name PRIVATE --mode all

# Shared set: one deterministic ALT carrier/site for a scalable, apples-to-apples positive control.
bcftools view -S "${SAMPLES}" -Ou "${SHARED}" |
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' |
"${PYTHON}" "${SCRIPT_DIR}/01.prepare_targets.py" --samples "${SAMPLES}" --out-root "${WORK}/targets" --chrom "${CHR}" --set-name SHARED --mode primary

echo "finish!"
date
