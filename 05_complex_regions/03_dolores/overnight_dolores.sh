#!/bin/bash
#SBATCH --job-name=dol_night
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --partition=cpu64
#SBATCH --cpus-per-task=4
#SBATCH --mem=64g
#SBATCH --time=48:00:00
#SBATCH --array=1-44
#SBATCH --output=/path/to/run_dolores/logs/out.%x.%A_%a
#SBATCH --error=/path/to/run_dolores/logs/err.%x.%A_%a

set -euo pipefail

# Submit with: sbatch --export=ALL,VARIANT=gw overnight_dolores.sh   (or VARIANT=prene)
#
#   gw    - relate_ts/*/*.gw.re.branch.trees: branch lengths re-estimated inside
#           EstimatePopulationSize, 10 iterations under the genome-wide demography
#   prene - relate_ts/*/*_chrN.trees: raw Relate output, no re-estimation.
#           What the paper used. Tests whether fitting the branch lengths to the
#           same demography that defines the null is what inflates the p-values.
#
# Both variants get the SAME genome-wide .popsize and the paper's run parameters,
# so the only difference between them is the branch lengths.

: "${VARIANT:?submit with --export=ALL,VARIANT=gw or VARIANT=prene}"

BASE=/path/to/run_dolores
DOLORES=/path/to/dolores-main
CONDA_ENV=dolores                    # tszip 0.3.0; 0.3.1 breaks against zarr 2.x

CM_LIMIT=1.0; MUTS_PER_KB=0.0; MUT_SPANS=1; USE_GENOTYPE_ID=1

case "$VARIANT" in
  gw)    TS_SUFFIX='.gw.re.branch.trees' ;;
  prene) TS_SUFFIX='.trees' ;;
  *)     echo "ERROR: VARIANT must be gw or prene, got '$VARIANT'" >&2; exit 1 ;;
esac

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV"
export MPLBACKEND=Agg                # headless; DoLoReS plots

IDX="${SLURM_ARRAY_TASK_ID}"
if (( IDX <= 22 )); then SET=LR; C=$IDX; else SET=SR; C=$(( IDX - 22 )); fi
PREFIX="${SET}_chr${C}"
STAGE="${BASE}/dolores_in_c1.0_m0.0_${VARIANT}/${SET}"
OUTDIR="${STAGE}/${PREFIX}_output"
CSV="${OUTDIR}/${PREFIX}_output.csv"
TS_IN="${BASE}/relate_ts/${SET}/${PREFIX}${TS_SUFFIX}"
COAL="${BASE}/relate_result/${SET}/genomewide/demo/${SET}_gw.coal"
POPLABELS="${BASE}/relate_data/${SET}/${PREFIX}.poplabels"
MAP="${BASE}/ratemaps_hapmap/CHB_chr${C}_hapmap.txt"
mkdir -p "$STAGE"

echo "=== ${VARIANT} ${SET} chr${C} | task ${IDX} | $(date) ==="
echo "trees : ${TS_IN}"
echo "coal  : ${COAL}"

# Idempotent: a finished CSV is kept, so rerunning the launcher after a partial
# failure only redoes what is missing. A leftover output dir WITHOUT a CSV is a
# killed run, and run-dolores.py would otherwise reuse its stale chunks.
if [[ -s "$CSV" ]]; then
    echo "already complete, skipping: $CSV"
    exit 0
fi
if [[ -d "$OUTDIR" ]]; then
    echo "removing partial output: $OUTDIR"
    rm -rf "$OUTDIR"
fi

for f in "$TS_IN" "$COAL" "$POPLABELS" "$MAP"; do
    [[ -s "$f" ]] || { echo "MISSING: $f" >&2; exit 1; }
done

# ---- stage ------------------------------------------------------------------
# Edge metadata must be stripped or tskit refuses to simplify. Written to .tmp
# then moved, so a job killed mid-write cannot leave a truncated file that a
# later rerun would mistake for a finished one.
if [[ ! -s "${STAGE}/${PREFIX}.trees" ]]; then
    python "${BASE}/scripts/strip_edge_metadata.py" "$TS_IN" "${STAGE}/${PREFIX}.trees.tmp"
    mv "${STAGE}/${PREFIX}.trees.tmp" "${STAGE}/${PREFIX}.trees"
else
    echo "stripped trees already staged"
fi
ln -sf "$POPLABELS" "${STAGE}/${PREFIX}.poplabels"
python "${BASE}/scripts/coal2popsize.py" "$COAL" "${STAGE}/${PREFIX}.popsize"

# ---- run --------------------------------------------------------------------
# -g is mandatory: the default map is HapMapII_GRCh37, silently wrong on CHM13.
cd "$DOLORES"
python -m run-dolores \
    -C "chr${C}" -n "$PREFIX" -t "$STAGE" -g "$MAP" \
    -c "$CM_LIMIT" -m "$MUTS_PER_KB" -M "$MUT_SPANS" -u "$USE_GENOTYPE_ID"

[[ -s "$CSV" ]] || { echo "ERROR: DoLoReS exited but wrote no CSV" >&2; exit 1; }
echo "=== done | $(date) | $(( $(wc -l < "$CSV") - 1 )) clades ==="
