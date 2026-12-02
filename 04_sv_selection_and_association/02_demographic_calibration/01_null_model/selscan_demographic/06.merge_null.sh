#!/usr/bin/env bash
#set -euo pipefail
set -e
track="$1"
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
source "${HERE}/lib.sh"
activate_env "${CONDA_ENV}"
out="${WORK}/${track}/null_merged"
mkdir -p "$out"

date

for stat in xpehh xpnsl nsl ihh12; do
  python "${HERE}/scripts/merge_tables.py" \
    --inputs "${WORK}/${track}/null/rep*/normalized/${stat}/${stat}.sv_sites.tsv.gz" \
    --out "$out/${stat}.sv_surrogates.tsv.gz"
  python "${HERE}/scripts/merge_tables.py" \
    --inputs "${WORK}/${track}/null/rep*/normalized/${stat}/${stat}.windows.tsv.gz" \
    --out "$out/${stat}.windows.tsv.gz"
done
python "${HERE}/scripts/merge_tables.py" \
  --inputs "${WORK}/${track}/null/rep*/normalized/joint.common_anchor.tsv.gz" \
  --out "$out/joint.common_anchor.tsv.gz"
echo "finish!"
date
