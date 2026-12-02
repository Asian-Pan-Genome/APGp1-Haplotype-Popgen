#!/usr/bin/env bash
#set -euo pipefail
set -e
track="$1"; rep="$2"; chr="$3"
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
source "${HERE}/lib.sh"
activate_env "${CONDA_ENV}"

dir="${WORK}/${track}/null/rep$(printf '%03d' "$rep")/${chr}"
xf="${dir}/xp/focal.vcf.gz"; xr="${dir}/xp/ref.vcf.gz"; xm="${dir}/xp/sites.map"
wf="${dir}/within/focal.vcf.gz"; wm="${dir}/within/sites.map"
for z in "$xf" "$xr" "$xm" "$wf" "$wm"; do require_file "$z"; done
mkdir -p "${dir}/scores/xpehh" "${dir}/scores/xpnsl" "${dir}/scores/nsl" "${dir}/scores/ihh12"
read -r -a ex1 <<< "$SELSCAN_EXTRA_XPEHH"
read -r -a ex2 <<< "$SELSCAN_EXTRA_XPNSL"
read -r -a ex3 <<< "$SELSCAN_EXTRA_NSL"
read -r -a ex4 <<< "$SELSCAN_EXTRA_IHH12"

"$SELSCAN_BIN" --xpehh --maf "$MAF" --vcf "$xf" --vcf-ref "$xr" --out "${dir}/scores/xpehh/${chr}" --map "$xm" --threads "$SELSCAN_CPUS" "${ex1[@]}"
"$SELSCAN_BIN" --xpnsl --maf "$MAF" --vcf "$xf" --vcf-ref "$xr" --out "${dir}/scores/xpnsl/${chr}" --threads "$SELSCAN_CPUS" "${ex2[@]}"
"$SELSCAN_BIN" --nsl --maf "$MAF" --vcf "$wf" --out "${dir}/scores/nsl/${chr}" --threads "$SELSCAN_CPUS" "${ex3[@]}"
"$SELSCAN_BIN" --ihh12 --maf "$MAF" --vcf "$wf" --out "${dir}/scores/ihh12/${chr}" --map "$wm" --threads "$SELSCAN_CPUS" "${ex4[@]}"

if [[ "$CLEAN_SIM_VCF" == 1 ]]; then rm -f "$xf" "$xr" "$wf"; fi
echo "finish!"
date
