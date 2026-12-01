#!/usr/bin/env bash
set -euo pipefail

# Private paths may be supplied in HIFI_CONFIG (shell assignments only), or as
# environment variables. Keep the private file outside this module/repository.
if [[ -n "${HIFI_CONFIG:-}" ]]; then
  [[ -r "${HIFI_CONFIG}" ]] || { echo "ERROR: unreadable HIFI_CONFIG" >&2; return 1; }
  source "${HIFI_CONFIG}"
fi

PANG_ROOT="${PANG_ROOT:-/path/to/normalized_SNP_comparison}"
HIFI_VCF_ROOT="${HIFI_VCF_ROOT:-/path/to/hifi_sample_directories}"
BAM_ROOT="${BAM_ROOT:-/path/to/primary_hifi_bams}"
REF="${REF:-/path/to/exact_validation_CHM13v2.0.fa}"
EASY="${EASY:-/path/to/CHM13_notinalldifficultregions.bed.gz}"
DIFFICULT="${DIFFICULT:-/path/to/CHM13_alldifficultregions.bed.gz}"
TANDEM="${TANDEM:-/path/to/CHM13_AllTandemRepeats.bed.gz}"
HOMOPOLYMER="${HOMOPOLYMER:-/path/to/CHM13_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz}"
LOWMAP="${LOWMAP:-/path/to/CHM13_lowmappabilityall.bed.gz}"
SEGDUP="${SEGDUP:-/path/to/CHM13_segdups.bed.gz}"
WORK="${WORK:-/path/to/new_validation_run}"

# Executables are resolved through PATH; optionally prepend one tools directory.
if [[ -n "${TOOLS_BIN:-}" ]]; then export PATH="${TOOLS_BIN}:${PATH}"; fi
PYTHON="${PYTHON:-python3}"

# Optional read-alignment / DeepVariant example inputs. Prepared 30x FASTQ only;
# downsampling commands and seed were not supplied. No downsampling is performed.
HIFI_FASTQ_ROOT="${HIFI_FASTQ_ROOT:-/path/to/prepared_30x_hifi_fastq}"
ALIGN_REF="${ALIGN_REF:-/path/to/exact_alignment_CHM13v2.0.fa}"
DV_IMAGE="${DV_IMAGE:-/path/to/deepvariant_1.6.0.sif}"
CONTAINER_RUNTIME="${CONTAINER_RUNTIME:-singularity}"
# Directory containing the data/resources to expose at the same container paths.
CONTAINER_BIND="${CONTAINER_BIND:-/path/to/data_and_references}"
DV_RUNNER="${DV_RUNNER:-/opt/deepvariant/bin/run_deepvariant}"

# See resources.tsv for verified GIAB v3.6 URLs and release MD5 values.
# AUTHOR_INPUT_NEEDED: original FASTA identity/checksum and local resource manifests.
# All references, BCF/VCF/BAM files and BED masks must use CHM13v2.0 chr1-chr22.
# VCF POS is 1-based; BED intervals are 0-based, half-open. No liftover is done.
# Confirm sequence identity between REF and ALIGN_REF before real-data execution.

# Original study thresholds: unchanged, including the dosage-compatibility rules
# in 02.validate_targets.py (het <=0.80, hom-alt >=0.80).
MIN_GQ=20
MIN_DP=8
MIN_MAPQ=20
MIN_BQ=20
MIN_ALT_READS=3
MIN_ALT_FRAC=0.20

require_paths(){
  local key value
  for key in "$@"; do
    value="${!key}"
    if [[ -z "$value" || "$value" == /path/to/* ]]; then
      echo "ERROR: configure ${key} in HIFI_CONFIG or the environment" >&2
      return 1
    fi
  done
}
# Slurm partition/account/QoS are site choices. Use the standard SBATCH_PARTITION,
# SBATCH_ACCOUNT and SBATCH_QOS environment variables when invoking bash cmd.
# CPU/memory/time/array directives remain in the original job scripts.
