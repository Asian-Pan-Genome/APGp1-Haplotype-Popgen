#!/usr/bin/env bash
#set -euo pipefail
set -e
track="$1"
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
source "${HERE}/lib.sh"
activate_env "${CONDA_ENV}"
if [[ "$track" == assembly ]]; then pbs="$ASM_PBS_SV_TABLE"; else pbs="$PG_PBS_SV_TABLE"; fi
res="${WORK}/${track}/results"
[[ -s "$pbs" ]] || { echo "PBS result not found: $pbs" >&2; exit 2; }
python "${HERE}/scripts/merge_pbs_optional.py" \
  --selscan "$res/four_selscan.joint_null.per_sv.tsv" --pbs "$pbs" \
  --out "$res/four_selscan.plus_PBS.tsv"
echo "NOTE: this only attaches calibrated PBS site results. A strict 5-statistic site+SNP-window joint null still requires an explicit PBS SNP-window rule."
echo "finish!"
date
