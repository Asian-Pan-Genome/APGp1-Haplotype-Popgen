#!/usr/bin/env bash
#set -euo pipefail
set -e
track="$1"; rep="$2"; chr="$3"
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
source "${HERE}/lib.sh"
activate_env "${CONDA_ENV}"

od="${WORK}/${track}/null/rep$(printf '%03d' "$rep")/${chr}"
mkdir -p "$od"
if [[ "$track" == assembly ]]; then
  mode=custom; pops="$ASM_POPS"; nind="$ASM_NIND"; model="$ASM_DEMES_MODEL"; mu="$ASM_MU"; offset=1000000
elif [[ "$track" == pangenie_1kgp ]]; then
  mode=stdpopsim; pops="$PG_POPS"; nind="$PG_NIND"; model="OutOfAfrica_3G09"; mu="auto"; offset=2000000
else
  echo "bad track: $track" >&2; exit 2
fi
cnum="${chr#chr}"; seed=$((SEED + offset + rep*1000 + cnum))

python "${HERE}/scripts/simulate_chr_v2.py" \
  --mode "$mode" --model "$model" --pops $pops --nind $nind \
  --chrom "$chr" --fai "$REFERENCE_FAI" --recomb "$RECOMB_BEDGRAPH" --recomb-unit "$RECOMB_UNIT" \
  --xp-template "${WORK}/templates/${track}/xp/${chr}.sites.tsv.gz" \
  --within-template "${WORK}/templates/${track}/within/${chr}.sites.tsv.gz" \
  --joint-template "${WORK}/templates/${track}/joint/${chr}.common_sv.tsv.gz" \
  --maf "$MAF" --maf-edges "$MAF_EDGES" --window-bp "$WINDOW_BP" \
  --mutation-multiplier "$SIM_MUTATION_MULTIPLIER" --pool-factor "$SIM_POOL_FACTOR" --pool-min "$SIM_POOL_MIN" --pool-max "$SIM_POOL_MAX" \
  --mu "$mu" --dtwf "$DTWF_GENERATIONS" --seed "$seed" --outdir "$od" --max-mutation-rounds 10
echo "finish!"
date
