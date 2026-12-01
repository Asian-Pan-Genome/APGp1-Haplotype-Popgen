#!/usr/bin/env bash
set -euo pipefail
task_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
source "$task_root/revised_observed_v1/activate.sh"
exec "$task_python" "$task_root/revised_observed_v1/revise_observed.py" --config "$task_settings" --task preflight
