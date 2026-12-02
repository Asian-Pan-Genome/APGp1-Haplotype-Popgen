#!/usr/bin/env bash
# Usage: bash 05.replot.sh OUTPUT_ROOT [04.plot_results.py options]
set -euo pipefail
result_root=${1:?Usage: bash 05.replot.sh OUTPUT_ROOT [--scope OUT_OF_PANEL ...]}
shift
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
"${PYTHON:-python3}" "$script_dir/04.plot_results.py" \
    --summary-dir "$result_root/autosome" -o "$result_root/plots_v2" "$@"
