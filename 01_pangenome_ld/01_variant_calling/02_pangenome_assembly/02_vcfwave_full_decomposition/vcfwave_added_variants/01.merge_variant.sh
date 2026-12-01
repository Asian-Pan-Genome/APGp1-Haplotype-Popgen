#!/usr/bin/env bash
set -euo pipefail
[[ $# -eq 2 ]] || { printf 'Usage: bash 01.merge_variant.sh SNPs|INDELs|SVs 0000|0001|0002|0003\n' >&2; exit 2; }
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/common.sh"
var="$1"
class="$2"
check_type "$var"
check_class "$class"
require_command bcftools
out="$OUTPUT_DIR/$var"
require_file "$out/$class.list"
bcftools concat -f "$out/$class.list" -Ob -o "$out/$class.bcf" --threads "$THREADS"
bcftools index --csi --force "$out/$class.bcf"
