#!/usr/bin/env bash
#SBATCH --job-name=gz3_phase
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=2-00:00:00
# Usage: bash/sbatch 01.compare_pedigree_phase.sh chr22 [output-root] [sample-ID-or-list]
set -euo pipefail
script_dir=${GZ3_PACKAGE_DIR:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)}
source "${CONFIG:-$script_dir/config.sh}"
[[ -z "$ENV_SETUP" ]] || source "$ENV_SETUP"
exec "$PYTHON" "$script_dir/compare_pedigree_phase.py" run --chrom "${1:?Use chr1..chr22}" \
    --out "${2:-$script_dir/results_gz3_v1}" \
    --samples "${3:-$script_dir/inputs/136.probands.list}"
