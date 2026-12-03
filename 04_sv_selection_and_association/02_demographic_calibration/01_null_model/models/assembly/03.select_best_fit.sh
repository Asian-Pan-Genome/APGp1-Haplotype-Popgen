#!/usr/bin/env bash
# Rank completed model fits by log-likelihood and export the best-fitting model.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/00.config.sh"

python "${HERE}/scripts/03.select_best_fit.py" \
  --fits "${WORK}/assembly/moments/fits" \
  --outdir "${WORK}/assembly/moments/best"
