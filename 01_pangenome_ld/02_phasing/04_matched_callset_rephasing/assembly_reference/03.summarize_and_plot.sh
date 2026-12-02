#!/usr/bin/env bash
# Usage: bash 03.summarize_and_plot.sh OUTPUT_ROOT SAMPLE_LIST [chr1 chr2 ...]
set -euo pipefail
root=${1:?output root required}
ids=${2:?sample list required}
shift 2
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
PYTHON=${PYTHON:-python3}
chroms=("$@")
if (( ${#chroms[@]} == 0 )); then chroms=(chr{1..22}); fi
# Missing/QC-failed chromosomes are reported, never silently filled with zero.
status=0
"$PYTHON" "$script_dir/02.classify_isolated_flips.py" merge --root "$root/flip_calls" \
    --samples "$ids" --mode assembly --chromosomes "${chroms[@]}" -o "$root/autosome" || status=2
if [[ -f "$root/autosome/ser_fer.individual.assembly.tsv" ]]; then
    "$PYTHON" "$script_dir/04.plot_switch_flip_rates.py" --summary-dir "$root/autosome" -o "$root/plots" || status=2
fi
exit "$status"
