#!/usr/bin/env bash
# Apply the same discovery workflow to one neutral replicate.
set -euo pipefail
task_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
REVISED_CONFIG="${1:?Usage: bash run/04_calibrate_neutral_replicate.sh replicate_config.yaml}"
source "$task_root/calibration/environment.sh"
exec "$task_python" "$task_root/calibration/calibrate_scores.py" --config "$task_settings" --task all
