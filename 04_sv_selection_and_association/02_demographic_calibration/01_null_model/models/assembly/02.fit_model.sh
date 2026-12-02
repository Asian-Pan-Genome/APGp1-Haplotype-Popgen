#!/usr/bin/env bash
# Fit one demographic model to the folded SFS.
# Usage: bash 02.fit_model.sh RUN_INDEX
# uL is the per-base mutation rate multiplied by the merged callable length.
set -e
idx="$1"
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/00.config.sh"

D="${WORK}/assembly"
L=$(cat "${D}/input/callable_length.txt")
uL=$(python - <<PY
print(float("${ASM_MU}")*float("${L}"))
PY
)
seed=$((SEED+idx+1))
mkdir -p "${D}/moments/fits/run_${idx}"

python "${HERE}/scripts/02.fit_moments.py" \
  --sfs "${D}/sfs/CHA_OTH_AFR.folded.fs" \
  --model "${HERE}/initial_model.yaml" \
  --options "${HERE}/optimization_options.yaml" \
  --uL "${uL}" \
  --perturb "${MOMENTS_PERTURB}" \
  --maxiter "${MOMENTS_MAXITER}" \
  --seed "${seed}" \
  --outdir "${D}/moments/fits/run_${idx}"
