#!/usr/bin/env bash
# Apply the same discovery workflow to one neutral replicate.
set -euo pipefail
task_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
REVISED_CONFIG="${1:?Usage: bash run/14_neutral_replicate.sh replicate_config.yaml}"
source "$task_root/revised_observed_v1/activate.sh"
exec "$task_python" "$task_root/revised_observed_v1/revise_observed.py" --config "$task_settings" --task all
