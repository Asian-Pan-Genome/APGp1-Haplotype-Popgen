#!/bin/bash
#SBATCH --job-name=popsize_gw
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --partition=cpu64
#SBATCH --cpus-per-task=8
#SBATCH --mem=96g
#SBATCH --time=72:00:00
#SBATCH --array=1-2
#SBATCH --output=/path/to/run_dolores/logs/out.popsizegw.%A_%a
#SBATCH --error=/path/to/run_dolores/logs/err.popsizegw.%A_%a

set -euo pipefail

# ===========================================================================
# One demography per DATASET, estimated jointly across all 22 autosomes.
#
# The first run produced 44 separate .coal files, one per chromosome, and
# ReEstimateBranchLengths conditioned on each. That put every chromosome's
# branch lengths on its own inferred clock, so a clade's p-value depended
# partly on which chromosome it sat on -- incoherent for a genome-wide scan,
# since DoLoReS reads coalescence times directly through .popsize.
#
# Demography is a property of the population, not the chromosome. Relate's
# inference (the expensive part) does not change; only steps 6-8 rerun.
#
# VERIFY BEFORE RUNNING: --chr expects a file of chromosome LABELS, and Relate
# builds input paths as <prefix>_chr<label>.anc / .mut. If your Relate build
# uses a different convention the preflight below will catch it.
# ===========================================================================

RELATE=/path/to/relate_v1.2.4_x86_64_static
BASE=/path/to/run_dolores
MU=1.25e-8
SEED=100
THREADS="${SLURM_CPUS_PER_TASK:-8}"

IDX="${SLURM_ARRAY_TASK_ID}"
SET=$([[ "$IDX" -eq 1 ]] && echo LR || echo SR)

GW="${BASE}/relate_result/${SET}/genomewide"
OUTDIR="${GW}/demo"
mkdir -p "$GW" "$OUTDIR" "${BASE}/logs"

echo "=== ${SET} genome-wide demography | $(date) ==="

# ---- flatten the per-chromosome layout with symlinks ----------------------
# Relate wants <prefix>_chr<label>.{anc,mut} side by side in one directory;
# ours are nested under chrN/. Symlinks avoid copying ~600 MB per chromosome.
: > "${GW}/chrlist.txt"
for C in $(seq 1 22); do
    A="${BASE}/relate_result/${SET}/chr${C}/${SET}_chr${C}.anc"
    M="${BASE}/relate_result/${SET}/chr${C}/${SET}_chr${C}.mut"
    [[ -s "$A" && -s "$M" ]] || { echo "MISSING: $A or $M" >&2; exit 1; }
    ln -sf "$A" "${GW}/${SET}_chr${C}.anc"
    ln -sf "$M" "${GW}/${SET}_chr${C}.mut"
    echo "$C" >> "${GW}/chrlist.txt"       # labels, not chrN -- see preflight
done

POPLABELS="${GW}/${SET}.poplabels"
cp "${BASE}/relate_data/${SET}/${SET}_chr1.poplabels" "$POPLABELS"

echo "staged $(wc -l < "${GW}/chrlist.txt") chromosomes into ${GW}"
ls -lL "${GW}/${SET}_chr1.anc" "${GW}/${SET}_chr22.mut" "$POPLABELS"

# ---- preflight: the paths Relate will construct must exist ----------------
while read -r L; do
    for E in anc mut; do
        F="${GW}/${SET}_chr${L}.${E}"
        [[ -s "$F" ]] || {
            echo "ERROR: expected ${F} but it does not exist." >&2
            echo "       The chromosome-label convention in chrlist.txt is wrong." >&2
            echo "       Check how EstimatePopulationSize.sh builds filenames." >&2
            exit 1
        }
    done
done < "${GW}/chrlist.txt"
echo "preflight: all 44 input paths resolve"

# ---- estimate --------------------------------------------------------------
cd "$OUTDIR"
"${RELATE}/scripts/EstimatePopulationSize/EstimatePopulationSize.sh" \
    -i "${GW}/${SET}" \
    -m "$MU" \
    --poplabels "$POPLABELS" \
    --chr "${GW}/chrlist.txt" \
    --seed "$SEED" \
    --threads "$THREADS" \
    --noplot \
    -o "${SET}_gw"

echo "=== ${SET} done | $(date) ==="
ls -l "${OUTDIR}/${SET}_gw.coal"
head -3 "${OUTDIR}/${SET}_gw.coal" | cut -c1-200
