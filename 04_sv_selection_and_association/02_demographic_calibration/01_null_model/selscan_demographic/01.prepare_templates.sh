#!/usr/bin/env bash
#set -euo pipefail
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
source "${HERE}/lib.sh"
activate_env "${CONDA_ENV}"

prepare_track () {
  local track="$1" xpF="$2" xpR="$3" wi="$4"
  mkdir -p "${WORK}/templates/${track}/xp" "${WORK}/templates/${track}/within" "${WORK}/templates/${track}/joint"
  for chr in $AUTOSOMES; do
    f=$(expand_chr_pattern "$xpF" "$chr"); r=$(expand_chr_pattern "$xpR" "$chr"); w=$(expand_chr_pattern "$wi" "$chr")
    python "${HERE}/scripts/prepare_family_template.py" \
      --family xp --focal-vcf "$f" --ref-vcf "$r" --chrom "$chr" --bcftools "$BCFTOOLS_BIN" \
      --maf "$MAF" --sv-min-bp "$SV_MIN_BP" --window-bp "$WINDOW_BP" \
      --out "${WORK}/templates/${track}/xp/${chr}.sites.tsv.gz"
    python "${HERE}/scripts/prepare_family_template.py" \
      --family within --focal-vcf "$w" --chrom "$chr" --bcftools "$BCFTOOLS_BIN" \
      --maf "$MAF" --sv-min-bp "$SV_MIN_BP" --window-bp "$WINDOW_BP" \
      --out "${WORK}/templates/${track}/within/${chr}.sites.tsv.gz"
    python "${HERE}/scripts/build_joint_sv_template.py" \
      --xp "${WORK}/templates/${track}/xp/${chr}.sites.tsv.gz" \
      --within "${WORK}/templates/${track}/within/${chr}.sites.tsv.gz" \
      --out "${WORK}/templates/${track}/joint/${chr}.common_sv.tsv.gz"
  done
}

prepare_track assembly "$ASM_XP_FOCAL_VCF_PATTERN" "$ASM_XP_REF_VCF_PATTERN" "$ASM_WITHIN_VCF_PATTERN"
prepare_track pangenie_1kgp "$PG_XP_FOCAL_VCF_PATTERN" "$PG_XP_REF_VCF_PATTERN" "$PG_WITHIN_VCF_PATTERN"

echo "Templates ready under ${WORK}/templates"
echo "finish!"
date
