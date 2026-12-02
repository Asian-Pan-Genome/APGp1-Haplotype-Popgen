#!/usr/bin/env bash

set -euo pipefail

########################################
# Per-sample germline SV calling with Manta
#
# Usage (from 01_short_read/):
#   bash scripts/08.manta_call.sh config/chm13.config SAMPLE [BAM]
#
# Input:
#   Coordinate-sorted, indexed BAM and the exact alignment reference FASTA.
#   Default BAM: bam/SAMPLE/SAMPLE.rmdup.sorted.bam (step 02 output).
#   Supply BAM explicitly to use another layout, e.g. SAMPLE.sorted.mkdup.bam.
#
# Local configuration:
#   REFERENCE=/path/to/exact_alignment_reference.fa
#   CONDA_ACTIVATE=/path/to/conda/bin/activate
#   MANTA_ENV=manta
#   MANTA_CONFIG=configManta.py
#   MANTA_DIR=manta
#   MANTA_MEM_GB=16
#   THREADS=8
#
# REF is accepted as an alias for REFERENCE. SLURM_CPUS_PER_TASK overrides
# THREADS when set. Set MANTA_ENV="" to use tools already available in PATH.
# Manta defaults and environment setup are included here; 00.config.sh
# is not required. Existing sample run directories are not overwritten.
#
# Output:
#   MANTA_DIR/SAMPLE/results/variants/diploidSV.vcf.gz
########################################

usage() {
    echo "Usage: bash $0 CONFIG SAMPLE [BAM]"
}

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
    usage
    exit 0
fi
[[ $# -ge 2 && $# -le 3 ]] || { usage >&2; exit 1; }

CONFIG=$1
SAMPLE=$2

[[ -r "${CONFIG}" ]] || { echo "[ERROR] Unreadable configuration: ${CONFIG}" >&2; exit 1; }
[[ -n "${SAMPLE}" && "${SAMPLE}" != */* && "${SAMPLE}" != "." && "${SAMPLE}" != ".." ]] || {
    echo "[ERROR] SAMPLE must be a non-empty sample ID without path separators" >&2
    exit 1
}

source "${CONFIG}"

########################################
# Manta-specific configuration
########################################

REFERENCE="${REFERENCE:-${REF:-}}"
CONDA_ROOT="${CONDA_ROOT:-/path/to/conda}"
CONDA_ACTIVATE="${CONDA_ACTIVATE:-${CONDA_ROOT}/bin/activate}"
MANTA_ENV="${MANTA_ENV-manta}"
MANTA_CONFIG="${MANTA_CONFIG:-configManta.py}"
MANTA_DIR="${MANTA_DIR:-manta}"
MANTA_MEM_GB="${MANTA_MEM_GB:-16}"
THREADS="${SLURM_CPUS_PER_TASK:-${THREADS:-8}}"

INPUT_BAM="${3:-bam/${SAMPLE}/${SAMPLE}.rmdup.sorted.bam}"
RUN_DIR="${MANTA_DIR}/${SAMPLE}"

[[ -n "${REFERENCE}" ]] || { echo "[ERROR] Set REFERENCE (or REF) in ${CONFIG}" >&2; exit 1; }
[[ -s "${REFERENCE}" ]] || { echo "[ERROR] Missing reference FASTA: ${REFERENCE}" >&2; exit 1; }
[[ -s "${INPUT_BAM}" ]] || { echo "[ERROR] Missing BAM: ${INPUT_BAM}" >&2; exit 1; }
[[ "${THREADS}" =~ ^[1-9][0-9]*$ ]] || { echo "[ERROR] THREADS must be a positive integer" >&2; exit 1; }
[[ "${MANTA_MEM_GB}" =~ ^[1-9][0-9]*$ ]] || { echo "[ERROR] MANTA_MEM_GB must be a positive integer" >&2; exit 1; }
[[ ! -e "${RUN_DIR}" ]] || {
    echo "[ERROR] Run directory already exists: ${RUN_DIR}; choose a fresh MANTA_DIR" >&2
    exit 1
}

activate_manta_env() {
    [[ -n "${MANTA_ENV}" ]] || return 0
    [[ "${CONDA_DEFAULT_ENV:-}" != "${MANTA_ENV}" ]] || return 0
    [[ -r "${CONDA_ACTIVATE}" ]] || {
        echo "[ERROR] Conda activation script not found: ${CONDA_ACTIVATE}" >&2
        return 1
    }

    local status=0
    set +u
    source "${CONDA_ACTIVATE}" "${MANTA_ENV}" || status=$?
    set -u
    hash -r
    if [[ "${status}" -ne 0 ]]; then
        echo "[ERROR] Failed to activate Manta environment: ${MANTA_ENV}" >&2
        return "${status}"
    fi
}

activate_manta_env
command -v "${MANTA_CONFIG}" >/dev/null 2>&1 || {
    echo "[ERROR] Manta configuration executable not found: ${MANTA_CONFIG}" >&2
    exit 1
}

mkdir -p "${RUN_DIR}"

date
echo "[INFO] Calling germline SVs: ${SAMPLE}"

"${MANTA_CONFIG}" \
    --bam "${INPUT_BAM}" \
    --referenceFasta "${REFERENCE}" \
    --runDir "${RUN_DIR}"

"${RUN_DIR}/runWorkflow.py" -m local -j "${THREADS}" -g "${MANTA_MEM_GB}"

RESULT="${RUN_DIR}/results/variants/diploidSV.vcf.gz"
[[ -s "${RESULT}" ]] || { echo "[ERROR] Manta output not found: ${RESULT}" >&2; exit 1; }
echo "[INFO] Manta result: ${RESULT}"
date
