#!/usr/bin/env bash
#set -euo pipefail
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
source "${HERE}/lib.sh"

if grep -q 'CHANGE_ME' "${HERE}/config.sh"; then
  echo "ERROR: config.sh still contains CHANGE_ME" >&2
  grep -n 'CHANGE_ME' "${HERE}/config.sh" >&2
  exit 2
fi
activate_env "${CONDA_ENV}"
for x in "$SELSCAN_BIN" "$NORM_BIN"; do [[ -x "$x" ]] || { echo "ERROR not executable: $x" >&2; exit 2; }; done
command -v "$BCFTOOLS_BIN" >/dev/null || { echo "ERROR bcftools absent" >&2; exit 2; }
python - <<'PY'
import msprime, demes, stdpopsim, numpy, pandas
print('python deps OK', 'msprime',msprime.__version__,'stdpopsim',stdpopsim.__version__)
PY

activate_env "${CONDA_R_ENV}"
Rscript -e 'suppressPackageStartupMessages(library(qvalue)); cat("R qvalue OK\n")'
activate_env "${CONDA_ENV}"
require_file "$REFERENCE_FAI"; require_file "$RECOMB_BEDGRAPH"; require_file "$ASM_DEMES_MODEL"

check_track () {
  local track="$1" xpF="$2" xpR="$3" xpCF="$4" xpCR="$5" wi="$6" wiC="$7"
  echo "=== marker-set validation: $track ==="
  for chr in $AUTOSOMES; do
    f=$(expand_chr_pattern "$xpF" "$chr"); r=$(expand_chr_pattern "$xpR" "$chr")
    cf=$(expand_chr_pattern "$xpCF" "$chr"); cr=$(expand_chr_pattern "$xpCR" "$chr")
    w=$(expand_chr_pattern "$wi" "$chr"); wc=$(expand_chr_pattern "$wiC" "$chr")
    for z in "$f" "$r" "$cf" "$cr" "$w" "$wc"; do require_file "$z"; done
    python "${HERE}/scripts/check_marker_sets.py" --a "$f" --b "$r" --bcftools "$BCFTOOLS_BIN" --label "$track $chr XP focal-vs-ref"
    python "${HERE}/scripts/check_marker_sets.py" --a "$f" --b "$cf" --bcftools "$BCFTOOLS_BIN" --label "$track $chr XP-EHH-vs-XP-nSL focal"
    python "${HERE}/scripts/check_marker_sets.py" --a "$r" --b "$cr" --bcftools "$BCFTOOLS_BIN" --label "$track $chr XP-EHH-vs-XP-nSL ref"
    python "${HERE}/scripts/check_marker_sets.py" --a "$w" --b "$wc" --bcftools "$BCFTOOLS_BIN" --label "$track $chr nSL-vs-iHH12"
  done
}

check_track assembly "$ASM_XP_FOCAL_VCF_PATTERN" "$ASM_XP_REF_VCF_PATTERN" "$ASM_XP_CHECK_FOCAL_VCF_PATTERN" "$ASM_XP_CHECK_REF_VCF_PATTERN" "$ASM_WITHIN_VCF_PATTERN" "$ASM_WITHIN_CHECK_VCF_PATTERN"
check_track pangenie_1kgp "$PG_XP_FOCAL_VCF_PATTERN" "$PG_XP_REF_VCF_PATTERN" "$PG_XP_CHECK_FOCAL_VCF_PATTERN" "$PG_XP_CHECK_REF_VCF_PATTERN" "$PG_WITHIN_VCF_PATTERN" "$PG_WITHIN_CHECK_VCF_PATTERN"

echo "PRE-FLIGHT PASSED"
echo "finish!"
date
