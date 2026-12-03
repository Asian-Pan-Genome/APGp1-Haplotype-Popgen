#!/usr/bin/env bash
set -euo pipefail
chr=${1:?Usage: bash 01.get_derived.info.sh chrN polarized_CHA_VCF}
vcf=${2:?Provide the polarized CHA VCF}
mkdir -p input
bcftools view -v snps -r "$chr" "$vcf" -Ou \
  | bcftools +fill-tags -Ou -- -t AC,AN \
  | bcftools query -f '%POS\t%INFO/AC\t%INFO/AN\n' > "input/CHA.${chr}.derived.txt"
