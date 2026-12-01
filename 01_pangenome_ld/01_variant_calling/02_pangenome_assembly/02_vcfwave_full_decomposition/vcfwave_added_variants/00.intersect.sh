#!/usr/bin/env bash
set -euo pipefail
[[ $# -eq 2 ]] || { printf 'Usage: bash 00.intersect.sh SNPs|INDELs|SVs CHROM\n' >&2; exit 2; }
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/common.sh"
var="$1"
chr="$2"
check_type "$var"
require_command bcftools
primary="$(expand_template "$PRIMARY_VCF_TEMPLATE" "$var" "$chr")"
vcfwave="$(expand_template "$VCFWAVE_VCF_TEMPLATE" "$var" "$chr")"
require_file "$primary"
require_file "$vcfwave"
out="$OUTPUT_DIR/$var/$chr"
mkdir -p "$out"

# Input order is important: 0001 is private to the second (vcfwave) input.
bcftools isec -c none -p "$out" "$primary" "$vcfwave" -Ob --threads "$THREADS"
# isec -p normally writes CSI indexes for BCF; create any missing index explicitly.
for class in 0000 0001 0002 0003; do
  [[ -f "$out/$class.bcf.csi" ]] || bcftools index --csi "$out/$class.bcf"
done
