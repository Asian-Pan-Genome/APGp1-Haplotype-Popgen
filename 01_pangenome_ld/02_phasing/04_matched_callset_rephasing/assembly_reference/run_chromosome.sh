#!/usr/bin/env bash
# SER/FER and flip classification for one chromosome, one sample or a list.
set -euo pipefail
chr=${1:?chromosome required}
selection=${2:?sample ID or list required}
root=${3:-results_assembly_scaffold_serfer_v1}
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "${CONFIG:-$script_dir/config.sh}"
ids=$selection
temporary=""
if [[ ! -f "$ids" ]]; then
    temporary=$(mktemp)
    printf '%s\n' "$selection" > "$temporary"
    ids=$temporary
    trap 'rm -f "$temporary"' EXIT
fi
status=0
bash "$script_dir/01.compare_assembly_phase.sh" "$chr" "$selection" "$root" || status=2
extra=()
[[ -z "${ANNOTATION_TSV:-}" ]] || extra=(--annotation-tsv "$ANNOTATION_TSV")
"$PYTHON" "$script_dir/02.classify_isolated_flips.py" run \
    --root "$root/assembly" --samples "$ids" --mode assembly --chromosomes "$chr" \
    --workflow-dir "$script_dir" "${extra[@]}" -o "$root/flip_calls" || status=2
exit "$status"
