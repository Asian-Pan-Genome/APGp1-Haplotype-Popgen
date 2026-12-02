#!/usr/bin/env bash
#SBATCH --job-name=pedigree_compare
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=2-00:00:00
# Usage: bash/sbatch 01.compare_pedigree_phase.sh chr22 [output-root] [sample-ID-or-list]
set -euo pipefail
script_dir=${PEDIGREE_COMPARISON_DIR:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)}
source "${CONFIG:-$script_dir/config.sh}"
[[ -z "$ENV_SETUP" ]] || source "$ENV_SETUP"
exec "$PYTHON" "$script_dir/compare_pedigree_phase.py" run --chrom "${1:?Use chr1..chr22}" \
    --out "${2:-$script_dir/results_pedigree_comparison}" \
    --samples "${3:-$script_dir/inputs/136.probands.list}"
