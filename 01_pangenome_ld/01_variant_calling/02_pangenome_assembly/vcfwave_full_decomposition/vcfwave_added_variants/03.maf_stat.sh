#!/usr/bin/env bash
set -euo pipefail
[[ $# -eq 2 ]] || { printf 'Usage: bash 03.maf_stat.sh SNPs|INDELs|SVs 0000|0001|0002|0003\n' >&2; exit 2; }
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/common.sh"
var="$1"
class="$2"
check_type "$var"
check_class "$class"
require_command bcftools
out="$OUTPUT_DIR/$var"
require_file "$out/$class.bcf"
all="$(bcftools view -H "$out/$class.bcf" | wc -l)"
maf_le_5="$(bcftools view -H -i 'MAF<=0.05' "$out/$class.bcf" | wc -l)"
maf_gt_5="$(bcftools view -H -i 'MAF>0.05' "$out/$class.bcf" | wc -l)"
printf '%s\t%s\t%s\t%s\t%s\n' "$maf_le_5" "$maf_gt_5" "$all" "$class" "$var" > "$out/$class.maf.stat"
if ((maf_le_5 + maf_gt_5 != all)); then
  printf 'WARNING: MAF bins do not sum to all records for %s/%s; inspect missing or invalid MAF values.\n' "$var" "$class" >&2
fi
