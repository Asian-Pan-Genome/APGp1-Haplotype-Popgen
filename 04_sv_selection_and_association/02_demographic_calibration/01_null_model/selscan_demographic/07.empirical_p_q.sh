#!/usr/bin/env bash
#set -euo pipefail
set -e
track="$1"
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
source "${HERE}/lib.sh"
activate_env "${CONDA_ENV}"
res="${WORK}/${track}/results"
mkdir -p "$res"

date

for stat in xpehh xpnsl nsl ihh12; do
  python "${HERE}/scripts/empirical_selscan_v2.py" \
    --stat "$stat" \
    --obs-sites "${WORK}/${track}/observed/${stat}/${stat}.sv_sites.tsv.gz" \
    --obs-windows "${WORK}/${track}/observed/${stat}/${stat}.windows.tsv.gz" \
    --null-sites "${WORK}/${track}/null_merged/${stat}.sv_surrogates.tsv.gz" \
    --null-windows "${WORK}/${track}/null_merged/${stat}.windows.tsv.gz" \
    --maf-edges "$MAF_EDGES" --ref-maf-edges "$REF_MAF_EDGES" \
    --recomb-bins "$RECOMB_BINS" --density-bins "$DENSITY_BINS" --min-null-cell "$MIN_NULL_CELL" \
    --out-sites "$res/${stat}.empirical.p.tsv" --out-windows "$res/${stat}.windows.empirical.p.tsv"
  activate_env "${CONDA_R_ENV}"
  Rscript "${HERE}/scripts/add_q_selscan_v2.R" \
    "$res/${stat}.empirical.p.tsv" "$res/${stat}.windows.empirical.p.tsv" \
    "$res/${stat}.empirical.with_q.tsv" "$res/${stat}.empirical.q05.primary.tsv"
  activate_env "${CONDA_ENV}"
done

python "${HERE}/scripts/combine_sv_results_v2.py" \
  --result-dir "$res" --out-all "$res/four_selscan.all_SVs.tsv" --out-common "$res/four_selscan.common_SVs.tsv"

python "${HERE}/scripts/joint_calibration_v2.py" \
  --observed "$res/four_selscan.common_SVs.tsv" \
  --null-joint "${WORK}/${track}/null_merged/joint.common_anchor.tsv.gz" \
  --maf-edges "$MAF_EDGES" --out-prefix "$res/four_selscan.joint_null"
echo "finish!"
date
