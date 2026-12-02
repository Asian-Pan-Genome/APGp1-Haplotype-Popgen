#!/usr/bin/env bash
set -euo pipefail
task_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
source "$task_root/calibration/environment.sh"
exec "$task_python" "$task_root/calibration/calibrate_scores.py" --config "$task_settings" --task preflight
