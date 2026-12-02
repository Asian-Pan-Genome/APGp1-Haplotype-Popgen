#!/usr/bin/env bash
#SBATCH --job-name=C069_gz3_input
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
# Run from the existing GZ3 package: bash THIS_SCRIPT "$PWD" chr22
set -euo pipefail
gz3_dir=$(cd -- "${1:?GZ3 package directory required}" && pwd)
script_dir="$gz3_dir/archived_input_repair"
chr=${2:?Use chr1..chr22}
source "${CONFIG:-$gz3_dir/config.sh}"
[[ -z "${ENV_SETUP:-}" ]] || source "$ENV_SETUP"
exec "${PYTHON:-python3}" "$script_dir/restore_C069_gz3_inputs.py" \
    --root "${PEDIGREE_RESULTS:?PEDIGREE_RESULTS missing in GZ3 config}" \
    --workflow-dir "${PEDIGREE_PACKAGE:?PEDIGREE_PACKAGE missing in GZ3 config}" \
    --chromosomes "$chr"
