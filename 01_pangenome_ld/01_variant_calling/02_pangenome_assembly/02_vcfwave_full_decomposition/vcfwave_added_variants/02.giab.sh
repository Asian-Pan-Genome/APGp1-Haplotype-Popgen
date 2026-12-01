#!/usr/bin/env bash
set -euo pipefail
[[ $# -eq 2 ]] || { printf 'Usage: bash 02.giab.sh SNPs|INDELs|SVs 0000|0001|0002|0003\n' >&2; exit 2; }
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/common.sh"
var="$1"
class="$2"
check_type "$var"
check_class "$class"
require_command bcftools
out="$OUTPUT_DIR/$var"
require_file "$out/$class.bcf"
[[ ${#GIAB_STRATA[@]} -eq 6 ]] || fail 'GIAB_STRATA must contain the six configured BED files.'
for bed in "${GIAB_STRATA[@]}"; do require_file "$bed"; done
all="$(bcftools view -H "$out/$class.bcf" | wc -l)"
for bed in "${GIAB_STRATA[@]}"; do
  name="$(basename "$bed" .bed.gz)"
  # Preserve the original -T behavior: use record POS, not the full SV span.
  target="$(bcftools view -T "$bed" -H "$out/$class.bcf" | wc -l)"
  rest=$((all - target))
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$target" "$rest" "$all" "$class" "$var"
done > "$out/$class.giab.stat"
