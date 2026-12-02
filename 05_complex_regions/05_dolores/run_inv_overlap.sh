#!/bin/bash
#SBATCH --job-name=inv_ov
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --partition=cpu64
#SBATCH --cpus-per-task=2
#SBATCH --mem=16g
#SBATCH --time=01:00:00
#SBATCH --output=/path/to/run_dolores/logs/out.inv_ov.%j
#SBATCH --error=/path/to/run_dolores/logs/err.inv_ov.%j

set -euo pipefail

# Submit with the directory holding the three INV_len*_0.1-0.9_CHA.tsv files:
#   sbatch --export=ALL,INVDIR=/path/to/inv scripts/run_inv_overlap.sh
# Optional: SETS="LR SR" once SR has finished; COLS if the INV columns differ
# from chrom=1,start=2,end=3,length=5,AF=6.

BASE=/path/to/run_dolores
: "${INVDIR:?submit with --export=ALL,INVDIR=/path/holding/INV_len*_CHA.tsv}"
SETS="${SETS:-LR}"
COLS="${COLS:-1,2,3,5,6}"

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate dolores
cd "$BASE"

for t in 1kb 5kb 10kb; do
    [[ -s "${INVDIR}/INV_len${t}_0.1-0.9_CHA.tsv" ]] \
        || { echo "MISSING: ${INVDIR}/INV_len${t}_0.1-0.9_CHA.tsv" >&2; exit 1; }
done

python scripts/inv_overlap.py \
    --stage dolores_in_c1.0_m0.0_gw dolores_in_c1.0_m0.0_prene dolores_in \
    --inv "${INVDIR}/INV_len1kb_0.1-0.9_CHA.tsv" \
          "${INVDIR}/INV_len5kb_0.1-0.9_CHA.tsv" \
          "${INVDIR}/INV_len10kb_0.1-0.9_CHA.tsv" \
    --sets ${SETS} --cols "${COLS}" --thr 12 8 --perm 10000 --out inv_overlap \
    | tee inv_overlap_report.txt

echo
echo "report: ${BASE}/inv_overlap_report.txt   per-region detail: ${BASE}/inv_overlap/"
