#!/usr/bin/env bash
# Serial chr1-22. Run separate chromosomes as separate jobs for parallelism.
set -euo pipefail
ids=${1:?sample list required}
root=${2:-results_assembly_scaffold_serfer_v1}
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
status=0
for chr in chr{1..22}; do
    bash "$script_dir/run_chromosome.sh" "$chr" "$ids" "$root" || status=2
done
# Always create the coverage report; missing or failed units keep a nonzero status.
bash "$script_dir/03.summarize_and_plot.sh" "$root" "$ids" || status=2
exit "$status"
