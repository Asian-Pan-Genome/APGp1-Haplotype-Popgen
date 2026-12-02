#!/usr/bin/env bash
# Run one chromosome. Submit separate chromosomes as separate jobs for parallelism.
set -euo pipefail
chr=${1:?chromosome required}
ids=${2:-inputs/160.sample.child-01.list}
root=${3:-results_assembly_scaffold_serfer_v1}
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
status=0

bash "$script_dir/run_chr.sh" "$chr" "$ids" "$root" || status=2

exit "$status"
