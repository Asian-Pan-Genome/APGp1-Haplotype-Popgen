#!/bin/bash
#SBATCH --job-name=relate
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --partition=cpu64
#SBATCH --cpus-per-task=8
#SBATCH --mem=64g
#SBATCH --time=144:00:00
#SBATCH --array=1-44
#SBATCH --output=/path/to/run_dolores/logs/out.relate.%A_%a
#SBATCH --error=/path/to/run_dolores/logs/err.relate.%A_%a

set -euo pipefail

# ======================= CONFIG - fill these in ============================
RELATE=/path/to/relate_v1.2.4_x86_64_static
RELATE_LIB=/path/to/relate_lib
# Tree-sequence conversion. 'lib' uses relate_lib/bin/Convert. 'builtin' uses
# the release's RelateFileFormats, which stores every tree with fresh nodes and
# so discards branch persistence across trees and per-branch mutation counts.
# 'skip' writes only .anc/.mut -- convert later, the expensive work is done.
TS_CONVERT=lib                            # lib | builtin | skip
MAP_DIR=/path/to/run_dolores/ratemaps
MAP_TPL='CHB_chrCHR_relate.txt'      # CHR is replaced by 1..22
MASK_DIR=''                               # '' disables --mask; see notes
MASK_TPL='mask.chrCHR.fa'

ANC_DIR=/path/to/T2T_Ancestral
ANC_TPL='chrCHR.mleRecon.human_anc.fa'
BASE=/path/to/run_dolores

MU=1.25e-8          # per-base per-generation mutation rate
NE=40000            # haploid effective size (2*Ne for diploids)
SEED=100
MEM_GB=20           # Relate --memory, distance-matrix allowance
POP=CHA             # single population label for every sample
USE_PARALLEL=1      # 1 = RelateParallel.sh (--threads), 0 = Relate --mode All
# ===========================================================================

THREADS="${SLURM_CPUS_PER_TASK:-8}"
IDX="${SLURM_ARRAY_TASK_ID}"
if (( IDX <= 22 )); then SET=LR; C=$IDX; else SET=SR; C=$(( IDX - 22 )); fi
CHR="chr${C}"
PREFIX="${SET}_${CHR}"

case "$SET" in
  LR) VCF="${BASE}/data/LR/bisnp/CHM13-APGp1-HPRCp1-HGSVCp3_MC.${CHR}.diploid.miss10p.downsamp.snvs.cha.comsamp.bisnp.vcf.gz" ;;
  SR) VCF="${BASE}/data/SR/bisnp/CHM13-APGp1.${CHR}.recalibrated.ex_tc.unrelated_CHA.biallelic.addtag.filter.SNP.phased.full.downsamp.m10p.snvs.comsamp.bisnp.vcf.gz" ;;
esac

ANC="${ANC_DIR}/${ANC_TPL/CHR/$C}"
MAP="${MAP_DIR}/${MAP_TPL/CHR/$C}"
DATA_DIR="${BASE}/relate_data/${SET}"
RES_DIR="${BASE}/relate_result/${SET}/${CHR}"
TS_DIR="${BASE}/relate_ts/${SET}"
mkdir -p "$DATA_DIR" "$RES_DIR" "$TS_DIR" "${BASE}/logs"

echo "=== ${SET} ${CHR} | task ${IDX} | $(date) ==="

# ---- preflight ------------------------------------------------------------
for f in "$VCF" "$ANC" "$MAP"; do
    [[ -s "$f" ]] || { echo "MISSING: $f" >&2; exit 1; }
done

# The ancestral FASTA must be in the same coordinate system as the VCF, one
# base per position. A length mismatch means the polarization would silently
# read the wrong base at every site.
if [[ -s "${ANC}.fai" ]]; then
    anc_len=$(cut -f2 "${ANC}.fai" | head -1)
    vcf_len=$(bcftools view -h "$VCF" | sed -n "s/^##contig=<ID=${CHR},.*length=\([0-9]*\).*/\1/p" | head -1)
    if [[ -n "$vcf_len" && "$anc_len" -ne "$vcf_len" ]]; then
        echo "ERROR: ancestral FASTA is ${anc_len} bp, VCF contig ${CHR} is ${vcf_len} bp" >&2
        exit 1
    fi
    echo "preflight: ancestral length ${anc_len} matches VCF contig"
fi

# Relate has no defined genetic position for a variant outside the map, so the
# map must bracket every SNP. make_relate_map.sh pads to the full chromosome,
# which should make this hold by construction -- this catches an unpadded or
# mismatched map before Relate silently extrapolates.
HAPS_IN="${DATA_DIR}/${PREFIX}.input.haps"
[[ -s "$HAPS_IN" ]] || { echo "MISSING: $HAPS_IN - run run_prep.sh first" >&2; exit 1; }
map_first=$(awk 'NR==2 {print $1; exit}' "$MAP")
map_last=$(awk 'END {print $1}' "$MAP")
snp_first=$(head -1 "$HAPS_IN" | awk '{print $3}')
snp_last=$(tail -1 "$HAPS_IN" | awk '{print $3}')
if (( snp_first < map_first || snp_last > map_last )); then
    echo "ERROR: SNPs span ${snp_first}-${snp_last} but map spans ${map_first}-${map_last}" >&2
    exit 1
fi
echo "preflight: SNPs ${snp_first}-${snp_last} lie inside map ${map_first}-${map_last}"

if [[ "$TS_CONVERT" == "lib" && ! -x "${RELATE_LIB}/bin/Convert" ]]; then
    echo "ERROR: TS_CONVERT=lib but ${RELATE_LIB}/bin/Convert is not executable." >&2
    echo "       Set TS_CONVERT=skip to run Relate now and convert later." >&2
    exit 1
fi

# Prep (VCF -> polarized haps/sample) is run_prep.sh. It is deliberately NOT
# repeated here: it filters half-called genotypes, detects the .sample layout,
# and asserts consistency before polarizing. This script consumes what it left
# in relate_data/ and starts at inference.
n_pol=$(wc -l < "${DATA_DIR}/${PREFIX}.input.haps")
echo "input: ${n_pol} polarized SNPs from ${DATA_DIR}/${PREFIX}.input.haps"

# ---- 4. Relate ------------------------------------------------------------
# -o must be a bare name: Relate writes temp dirs named after the prefix into
# the current directory, so each chromosome gets its own working directory.
cd "$RES_DIR"
ARGS=(-m "$MU" -N "$NE"
      --haps "${DATA_DIR}/${PREFIX}.input.haps"
      --sample "${DATA_DIR}/${PREFIX}.input.sample"
      --map "$MAP" --seed "$SEED" --memory "$MEM_GB" -o "$PREFIX")
if [[ -s "${DATA_DIR}/${PREFIX}.input.dist" ]]; then
    ARGS+=(--dist "${DATA_DIR}/${PREFIX}.input.dist")
fi

if (( USE_PARALLEL )); then
    "${RELATE}/scripts/RelateParallel/RelateParallel.sh" "${ARGS[@]}" --threads "$THREADS"
else
    "${RELATE}/bin/Relate" --mode All "${ARGS[@]}"
fi

# ---- 5. tree sequence, before branch-length re-estimation ------------------
to_trees() {   # to_trees <anc/mut prefix> <output prefix>
    case "$TS_CONVERT" in
      lib)     "${RELATE_LIB}/bin/Convert" --mode ConvertToTreeSequence \
                   --anc "${1}.anc" --mut "${1}.mut" -o "$2" ;;
      builtin) "${RELATE}/bin/RelateFileFormats" --mode ConvertToTreeSequence \
                   -i "$1" -o "$2" ;;
      skip)    echo "TS_CONVERT=skip - leaving ${1}.anc / ${1}.mut unconverted" ;;
      *)       echo "ERROR: TS_CONVERT must be lib, builtin or skip" >&2; exit 1 ;;
    esac
}
to_trees "${RES_DIR}/${PREFIX}" "${TS_DIR}/${PREFIX}"

# ---- 6. coalescence rates / population size -------------------------------
mkdir -p "${RES_DIR}/demo"
cd "${RES_DIR}/demo"
"${RELATE}/scripts/EstimatePopulationSize/EstimatePopulationSize.sh" \
    -i "${RES_DIR}/${PREFIX}" \
    -m "$MU" \
    --poplabels "${DATA_DIR}/${PREFIX}.poplabels" \
    --seed "$SEED" \
    --noplot \
    -o "$PREFIX"

# ---- 7. re-estimate branch lengths under the inferred demography ----------
cd "$RES_DIR"
"${RELATE}/scripts/SampleBranchLengths/ReEstimateBranchLengths.sh" \
    -i "${RES_DIR}/${PREFIX}" \
    -o "${RES_DIR}/${PREFIX}.re.branch" \
    -m "$MU" \
    --coal "${RES_DIR}/demo/${PREFIX}.coal" \
    --seed "$SEED"

# ---- 8. tree sequence, after re-estimation --------------------------------
to_trees "${RES_DIR}/${PREFIX}.re.branch" "${TS_DIR}/${PREFIX}.re.branch"

echo "=== ${SET} ${CHR} done | $(date) ==="
echo "trees: ${TS_DIR}/${PREFIX}.trees  and  ${TS_DIR}/${PREFIX}.re.branch.trees"
