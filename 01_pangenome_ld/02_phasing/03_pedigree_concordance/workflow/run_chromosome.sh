#!/usr/bin/env bash
# Run one chromosome for selected probands on ALL, IN_PANEL and OUT_OF_PANEL.
# Usage: bash run_chromosome.sh chr22 [absolute-output-root] [proband-list]
set -euo pipefail
chr=${1:?chromosome required}
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
root=${2:-$script_dir/results_bcftools}
ids=${3:-$script_dir/inputs/136.probands.list}
sample=''
source "${CONFIG:-$script_dir/config.sh}"
while read -r sample rest; do
    [[ -n "$sample" && "$sample" != \#* ]] || continue
    # Evaluate pedigree-relative phase before selecting out-of-panel markers.
    bash "$script_dir/01.compare_pedigree_phase.sh" "$chr" "$sample" "$root" strict
    bash "$script_dir/02.compare_out_of_panel_phase.sh" "$root/strict/$chr/$sample" "$PANEL_CATALOGUE"
done < "$ids"
"${PYTHON:-python3}" "$script_dir/03.classify_isolated_flips.py" run \
    --root "$root/strict" --samples "$ids" --mode strict --chromosomes "$chr" \
    --tracks ALL IN_PANEL OUT_OF_PANEL --workflow-dir "$script_dir" -o "$root/flip_calls"
