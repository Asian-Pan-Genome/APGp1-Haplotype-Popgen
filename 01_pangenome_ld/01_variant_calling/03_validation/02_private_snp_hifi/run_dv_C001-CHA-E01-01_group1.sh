#!/usr/bin/env bash
#SBATCH --job-name=dv_group1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
set -euo pipefail
SCRIPT_DIR="${PIPELINE_DIR:-${SLURM_SUBMIT_DIR:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)}}"
source "${SCRIPT_DIR}/00.config.sh"
require_paths ALIGN_REF HIFI_VCF_ROOT DV_IMAGE CONTAINER_BIND
sample="${1:-C001-CHA-E01-01}"
bam="${HIFI_VCF_ROOT}/${sample}/01.align/aln.primary_alignments.sorted.bam"
outdir="${HIFI_VCF_ROOT}/${sample}/02.deepvariant"
[[ -s "${bam}" ]] || { echo "ERROR: missing primary-alignment BAM ${bam}" >&2; exit 1; }
mkdir -p "${outdir}"
# This remains the supplied chr1-chr4 example; it does not generate chr5-chr22.
for chr in chr1 chr2 chr3 chr4; do
  "${CONTAINER_RUNTIME}" exec --bind "${CONTAINER_BIND}" "${DV_IMAGE}" "${DV_RUNNER}" \
    --model_type=PACBIO --ref="${ALIGN_REF}" --reads="${bam}" --regions="${chr}" \
    --output_vcf="${outdir}/germline_${chr}.vcf" --num_shards=8
  bgzip -c "${outdir}/germline_${chr}.vcf" > "${outdir}/germline_${chr}.vcf.bgz"
  tabix -p vcf "${outdir}/germline_${chr}.vcf.bgz"
done
