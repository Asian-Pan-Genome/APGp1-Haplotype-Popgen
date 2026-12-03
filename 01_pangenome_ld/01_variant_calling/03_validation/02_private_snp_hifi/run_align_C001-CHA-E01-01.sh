#!/usr/bin/env bash
#SBATCH --job-name=align
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
set -euo pipefail
SCRIPT_DIR="${PIPELINE_DIR:-${SLURM_SUBMIT_DIR:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)}}"
source "${SCRIPT_DIR}/00.config.sh"
require_paths ALIGN_REF HIFI_FASTQ_ROOT HIFI_VCF_ROOT
# Original example sample retained; an optional argument reuses the same interface.
sample="${1:-C001-CHA-E01-01}"
outdir="${HIFI_VCF_ROOT}/${sample}/01.align"
mkdir -p "${outdir}"
shopt -s nullglob
reads=("${HIFI_FASTQ_ROOT}/${sample}/"*.fastq.gz)
[[ ${#reads[@]} -gt 0 ]] || { echo "ERROR: no prepared 30x FASTQ files for ${sample}" >&2; exit 1; }
minimap2 -t 16 -R "@RG\tID:${sample}\tSM:${sample}" -ax map-hifi --cs \
  "${ALIGN_REF}" "${reads[@]}" | samtools sort -@ 16 -o "${outdir}/aln.mergeSorted.bam" -
samtools view -@ 16 -bh -F 0x900 "${outdir}/aln.mergeSorted.bam" > "${outdir}/aln.primary_alignments.sorted.bam"
samtools index -@ 16 "${outdir}/aln.mergeSorted.bam"
samtools index -@ 16 "${outdir}/aln.primary_alignments.sorted.bam"
