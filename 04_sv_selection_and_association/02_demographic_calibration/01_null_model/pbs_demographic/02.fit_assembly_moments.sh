#!/usr/bin/env bash
#set -euo pipefail
set -e
idx="$1"
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
source "${CONDA_ACTIVATE}" "${CONDA_ENV}"

D="${WORK}/assembly"
L=$(cat "${D}/input/callable_length.txt")
uL=$(python - <<PY
print(float("${ASM_MU}")*float("${L}"))
PY
)
seed=$((SEED+idx+1))
mkdir -p "${D}/moments/fits/run_${idx}"

date

python -X faulthandler "${HERE}/scripts/fit_moments.py" \
  --sfs "${D}/sfs/CHA_OTH_AFR.folded.fs" \
  --model "${HERE}/models/assembly.initial.yaml" \
  --options "${HERE}/models/assembly.options.yaml" \
  --uL "${uL}" \
  --perturb "${MOMENTS_PERTURB}" \
  --maxiter "${MOMENTS_MAXITER}" \
  --seed "${seed}" \
  --outdir "${D}/moments/fits/run_${idx}"

echo "finish!"
date
