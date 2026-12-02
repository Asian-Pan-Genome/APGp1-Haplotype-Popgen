#!/usr/bin/env bash
#SBATCH --job-name=gz3_replot
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:00:00
# Run from the GZ3 main directory, or directly from this plotting package.
set -euo pipefail
script_dir=${GZ3_PLOTS_DIR:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)}
[[ -z "${ENV_SETUP:-}" ]] || source "$ENV_SETUP"
exec "${PYTHON:-python3}" "$script_dir/plot_gz3_nonflip_fer.py" "$@"
