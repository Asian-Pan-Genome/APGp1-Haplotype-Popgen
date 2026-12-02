#!/usr/bin/env bash
#SBATCH --job-name=gz3_replot
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:00:00
# Usage: bash/sbatch 03.plot_switch_flip_rates.sh --summary TABLE --outdir DIRECTORY
set -euo pipefail
script_dir=${GZ3_PACKAGE_DIR:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)}
source "${CONFIG:-$script_dir/config.sh}"
[[ -z "$ENV_SETUP" ]] || source "$ENV_SETUP"
exec "$PYTHON" "${GZ3_PLOTS_DIR:-$script_dir/plots}/plot_switch_flip_rates.py" "$@"
