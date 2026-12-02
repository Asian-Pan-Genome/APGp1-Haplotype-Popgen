#!/usr/bin/env bash
# Usage: bash 00.check_inputs.sh [chr22] [sample-ID-or-list]
set -euo pipefail
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "${CONFIG:-$script_dir/config.sh}"
[[ -z "$ENV_SETUP" ]] || source "$ENV_SETUP"
exec "$PYTHON" "$script_dir/gz3_pipeline.py" check --chrom "${1:-chr22}" \
    --samples "${2:-$script_dir/inputs/136.probands.list}"
