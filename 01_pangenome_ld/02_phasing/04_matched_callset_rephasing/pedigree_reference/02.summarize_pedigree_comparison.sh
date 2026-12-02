#!/usr/bin/env bash
#SBATCH --job-name=gz3_merge
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
# Usage: bash/sbatch 02.summarize_pedigree_comparison.sh [output-root] [sample-list] [chr1 chr2 ...]
set -euo pipefail
script_dir=${GZ3_PACKAGE_DIR:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)}
source "${CONFIG:-$script_dir/config.sh}"
[[ -z "$ENV_SETUP" ]] || source "$ENV_SETUP"
root=${1:-$script_dir/results_gz3_v1}
samples=${2:-$script_dir/inputs/136.probands.list}
if (( $# >= 2 )); then shift 2; else set --; fi
chroms=("$@")
if (( ${#chroms[@]} == 0 )); then chroms=(chr{1..22}); fi
exec "$PYTHON" "$script_dir/summarize_pedigree_comparison.py" --root "$root" --samples "$samples" \
    --chromosomes "${chroms[@]}" --bootstraps "$BOOTSTRAPS"
