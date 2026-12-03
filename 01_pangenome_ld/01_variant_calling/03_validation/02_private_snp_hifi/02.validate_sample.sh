#!/usr/bin/env bash
#SBATCH -J lrval
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 20-00:00:00
#SBATCH --array=1-160
set -euo pipefail

date

SCRIPT_DIR="${PIPELINE_DIR:-${SLURM_SUBMIT_DIR:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)}}"
source "${SCRIPT_DIR}/00.config.sh"
sample=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${WORK}/samples.160.txt")
[[ -n "${sample}" ]] || exit 1
hifi="${sample}-01"

resolve_bam(){
  local s="$1" hs="$2" x
  for x in "${BAM_ROOT}/${hs}.align.bam" "${BAM_ROOT}/${s}.align.bam" "${BAM_ROOT}/${hs}.bam" "${BAM_ROOT}/${s}.bam"; do
    [[ -s "$x" ]] && { echo "$x"; return 0; }
  done
  mapfile -t hits < <(find "${BAM_ROOT}" -maxdepth 3 -type f \( -name "${hs}*.bam" -o -name "${s}*.bam" \) ! -name "*.bai" | sort)
  [[ ${#hits[@]} -eq 1 ]] && { echo "${hits[0]}"; return 0; }
  # Preserve every successful original resolution before trying the confirmed
  # primary-BAM layout; ambiguous original matches must still fail.
  x="${HIFI_VCF_ROOT}/${hs}/01.align/aln.primary_alignments.sorted.bam"
  [[ ${#hits[@]} -eq 0 && -s "$x" ]] && { echo "$x"; return 0; }
  echo "ERROR: BAM resolution for ${s}: ${#hits[@]} hits" >&2; printf '%s\n' "${hits[@]}" >&2; return 1
}
BAM=$(resolve_bam "${sample}" "${hifi}")
[[ -s "${BAM}.bai" ]] || samtools index -@ 4 "${BAM}"

mkdir -p "${WORK}/results/${sample}"

for c in $(seq 1 22); do
  chr="chr${c}"
  dv="${HIFI_VCF_ROOT}/${hifi}/02.deepvariant/germline_${chr}.vcf.bgz"
  [[ -s "${dv}" ]] || { echo "ERROR missing ${dv}" >&2; exit 1; }
  [[ -s "${dv}.tbi" || -s "${dv}.csi" ]] || bcftools index -t -f "${dv}"
  private="${WORK}/targets/private/${sample}/${chr}.targets.tsv.gz"
  shared="${WORK}/targets/shared/${sample}/${chr}.targets.tsv.gz"
  out="${WORK}/results/${sample}/${chr}.validation.tsv.gz"
  args=()
  [[ -s "${private}" ]] && args+=(--targets "${private}")
  [[ -s "${shared}" ]] && args+=(--targets "${shared}")
  if [[ ${#args[@]} -eq 0 ]]; then
    printf "SAMPLE\tSET\tSITE\tCHROM\tPOS\tREF\tALT\tPGT\tPDOSE\tAC\tAN\tMAC\tMAF\tPRIMARY\tFINAL_STATUS\tDV_STATUS\tDV_GT\tDV_GQ\tDV_DP\tBAM_DP\tBAM_REF\tBAM_ALT\tBAM_VAF\n" | gzip -c > "${out}"
    continue
  fi
  "${PYTHON}" "${SCRIPT_DIR}/02.validate_targets.py" --sample "${sample}" "${args[@]}" \
    --dv "${dv}" --bam "${BAM}" --ref "${REF}" --out "${out}" \
    --min-gq "${MIN_GQ}" --min-dp "${MIN_DP}" --min-mapq "${MIN_MAPQ}" --min-bq "${MIN_BQ}" \
    --min-alt-reads "${MIN_ALT_READS}" --min-alt-frac "${MIN_ALT_FRAC}"
done

echo "finish!"
date
