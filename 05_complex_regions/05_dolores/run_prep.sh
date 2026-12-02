#!/bin/bash
#SBATCH --job-name=relprep
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --partition=cpu64
#SBATCH --cpus-per-task=2
#SBATCH --mem=32g
#SBATCH --time=12:00:00
#SBATCH --array=1-44
#SBATCH --output=/path/to/run_dolores/logs/out.relprep.%A_%a
#SBATCH --error=/path/to/run_dolores/logs/err.relprep.%A_%a

set -euo pipefail

# ======================= CONFIG - fill these in ============================
RELATE=/path/to/relate_v1.2.4_x86_64_static
MASK_DIR=''                               # '' disables --mask
MASK_TPL='mask.chrCHR.fa'

ANC_DIR=/path/to/T2T_Ancestral
ANC_TPL='chrCHR.mleRecon.human_anc.fa'
BASE=/path/to/run_dolores
POP=CHA                                   # single population label for every sample
# ===========================================================================

IDX="${SLURM_ARRAY_TASK_ID}"
if (( IDX <= 22 )); then SET=LR; C=$IDX; else SET=SR; C=$(( IDX - 22 )); fi
CHR="chr${C}"
PREFIX="${SET}_${CHR}"

case "$SET" in
  LR) VCF="${BASE}/data/LR/bisnp/CHM13-APGp1-HPRCp1-HGSVCp3_MC.${CHR}.diploid.miss10p.downsamp.snvs.cha.comsamp.bisnp.vcf.gz" ;;
  SR) VCF="${BASE}/data/SR/bisnp/CHM13-APGp1.${CHR}.recalibrated.ex_tc.unrelated_CHA.biallelic.addtag.filter.SNP.phased.full.downsamp.m10p.snvs.comsamp.bisnp.vcf.gz" ;;
esac

ANC="${ANC_DIR}/${ANC_TPL/CHR/$C}"
DATA_DIR="${BASE}/relate_data/${SET}"
mkdir -p "$DATA_DIR" "${BASE}/logs"

echo "=== ${SET} ${CHR} | task ${IDX} | $(date) ==="

# ---- preflight ------------------------------------------------------------
for f in "$VCF" "$ANC"; do
    [[ -s "$f" ]] || { echo "MISSING: $f" >&2; exit 1; }
done

# A length mismatch means polarization would read the wrong base at every site.
if [[ -s "${ANC}.fai" ]]; then
    anc_len=$(cut -f2 "${ANC}.fai" | head -1)
    vcf_len=$(bcftools view -h "$VCF" | sed -n "s/^##contig=<ID=${CHR},.*length=\([0-9]*\).*/\1/p" | head -1)
    if [[ -n "$vcf_len" && "$anc_len" -ne "$vcf_len" ]]; then
        echo "ERROR: ancestral FASTA is ${anc_len} bp, VCF contig ${CHR} is ${vcf_len} bp" >&2
        exit 1
    fi
    echo "preflight: ancestral length ${anc_len} matches VCF contig ${CHR}"
fi

# ---- 0. remove missing and half-called genotypes ---------------------------
# The .haps format has no encoding for a missing allele. ConvertFromVcf silently
# emits one entry per CALLED allele, so a half-call such as 0|. shortens that row
# by one and a fully missing call shortens it by two, leaving a ragged .haps and
# a short .sample. setGT promotes half-calls to fully missing; F_MISSING=0 then
# drops every site carrying any missing call.
NOMISS="${DATA_DIR}/${PREFIX}.nomiss.vcf.gz"
bcftools +setGT "$VCF" -Ou -- -t ./x -n . \
    | bcftools view -i 'F_MISSING=0' -Oz -o "$NOMISS"
bcftools index -f -t "$NOMISS"

n_vcf=$(bcftools index -n "$VCF")
n_nomiss=$(bcftools index -n "$NOMISS")
printf 'missing-genotype filter: %d -> %d sites (dropped %d)\n' \
       "$n_vcf" "$n_nomiss" "$(( n_vcf - n_nomiss ))"

# ---- 1. VCF -> haps/sample ------------------------------------------------
cd "$DATA_DIR"
"${RELATE}/bin/RelateFileFormats" \
    --mode ConvertFromVcf \
    --haps "${PREFIX}.haps" \
    --sample "${PREFIX}.sample" \
    --chr "$C" \
    -i "${NOMISS%.vcf.gz}"

# ConvertFromVcf writes either one .sample row per INDIVIDUAL (ID_2 = the sample
# name) or one row per HAPLOTYPE (ID_2 = NA) -- which one depends on the input,
# so detect it rather than assume. The expected row count and the .poplabels sex
# column both follow from this. The .haps column count is 2 x n_samples either
# way; a ragged .haps means a genotype encoding slipped through the filter above.
n_vcfsamp=$(bcftools query -l "$NOMISS" | wc -l)
n_widths=$(awk '{print NF}' "${PREFIX}.haps" | sort -un | wc -l)
n_hapcol=$(head -1 "${PREFIX}.haps" | awk '{print NF - 5}')
n_samprow=$(( $(wc -l < "${PREFIX}.sample") - 2 ))

if awk 'NR > 2 && $2 == "NA" { found = 1; exit } END { exit !found }' "${PREFIX}.sample"; then
    SEXCOL=1;  LAYOUT='haplotype-level'; exp_samprow=$(( 2 * n_vcfsamp ))
else
    SEXCOL=NA; LAYOUT='individual-level'; exp_samprow=$n_vcfsamp
fi

if (( n_widths != 1 )); then
    echo "ERROR: .haps is ragged - widths $(awk '{print NF}' "${PREFIX}.haps" | sort | uniq -c | tr '\n' ' ')" >&2
    exit 1
fi
if (( n_hapcol != 2 * n_vcfsamp )); then
    echo "ERROR: ${n_vcfsamp} VCF samples imply $(( 2 * n_vcfsamp )) haplotype columns, .haps has ${n_hapcol}" >&2
    exit 1
fi
if (( n_samprow != exp_samprow )); then
    echo "ERROR: ${LAYOUT} .sample should have ${exp_samprow} rows, has ${n_samprow}" >&2
    exit 1
fi
echo "haps: ${n_hapcol} columns, uniform across all rows | .sample: ${LAYOUT}, ${n_samprow} rows"

# ---- 2. poplabels, built from .sample so the order cannot drift -----------
# Relate's convention: sex=1 for haplotype-level rows, sex=NA for individual-
# level rows. SEXCOL was set by the layout detection above. Getting it wrong
# makes Relate expect twice (or half) the haplotypes the .haps actually holds,
# which surfaces as an assertion failure inside GenerateSNPAnnotations.
{ echo "sample population group sex"
  awk -v p="$POP" -v s="$SEXCOL" '
      NR == 1                { next }        # header
      $1 == "0" && $2 == "0" { next }        # placeholder row, if present
                             { print $1, p, p, s }' "${PREFIX}.sample"
} > "${PREFIX}.poplabels"

n_pop=$(( $(wc -l < "${PREFIX}.poplabels") - 1 ))
if [[ "$SEXCOL" == "1" ]]; then expect=$n_pop; else expect=$(( 2 * n_pop )); fi
if (( expect != n_hapcol )); then
    echo "ERROR: ${LAYOUT} poplabels with ${n_pop} rows implies ${expect} haplotypes," >&2
    echo "       but .haps carries ${n_hapcol} haplotype columns" >&2
    exit 1
fi
echo "poplabels: ${n_pop} rows, sex=${SEXCOL} -> ${expect} haplotypes, matches .haps"

# ---- 3. polarize against the ancestral genome (+ optional mask) -----------
PREP=(--haps "${PREFIX}.haps" --sample "${PREFIX}.sample"
      --ancestor "$ANC" --poplabels "${PREFIX}.poplabels" -o "${PREFIX}.input")
if [[ -n "$MASK_DIR" ]]; then PREP+=(--mask "${MASK_DIR}/${MASK_TPL/CHR/$C}"); fi
"${RELATE}/scripts/PrepareInputFiles/PrepareInputFiles.sh" "${PREP[@]}"

for ext in haps sample dist annot; do
    if [[ -s "${PREFIX}.input.${ext}.gz" ]]; then gunzip -f "${PREFIX}.input.${ext}.gz"; fi
done

# ---- site attrition, written per task to avoid a write race ---------------
# Record individuals and haplotypes separately, both derived from layout-
# independent sources: a .sample row count would mean different things in the
# two layouts and would look like a sample mismatch when aggregating LR vs SR.
n_haps=$(wc -l < "${PREFIX}.haps")
n_pol=$(wc -l < "${PREFIX}.input.haps")

printf '%s\t%s\t%d\t%d\t%d\t%d\t%.4f\t%d\t%d\t%s\n' \
    "$SET" "$CHR" "$n_vcf" "$n_nomiss" "$n_haps" "$n_pol" \
    "$(awk -v a="$n_pol" -v b="$n_vcf" 'BEGIN{print (b?a/b:0)}')" \
    "$n_vcfsamp" "$n_hapcol" "$LAYOUT" \
    > "${DATA_DIR}/${PREFIX}.prep_stats.tsv"

printf 'sites: vcf %d -> no-missing %d -> haps %d -> polarized %d\n' \
       "$n_vcf" "$n_nomiss" "$n_haps" "$n_pol"
printf 'samples: %d individuals, %d haplotypes (%s .sample)\n' \
       "$n_vcfsamp" "$n_hapcol" "$LAYOUT"
echo "=== ${SET} ${CHR} done | $(date) ==="
