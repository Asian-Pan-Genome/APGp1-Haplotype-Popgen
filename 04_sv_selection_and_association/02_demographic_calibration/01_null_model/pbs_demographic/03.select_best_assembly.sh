#!/usr/bin/env bash
#set -euo pipefail
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
source "${CONDA_ACTIVATE}" "${CONDA_ENV}"

date

python "${HERE}/scripts/select_best.py" \
  --fits "${WORK}/assembly/moments/fits" \
  --outdir "${WORK}/assembly/moments/best"

echo "finish!"
date
