#!/usr/bin/env bash
# Shared path/configuration helpers; study thresholds stay in the original scripts.
set -euo pipefail
BC_MODULE_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
BC_CONFIG=${BLOCK_COMPARE_CONFIG:-"${BC_MODULE_DIR}/config.local.sh"}
if [[ ! -f "${BC_CONFIG}" ]]; then
    echo "Missing configuration: ${BC_CONFIG}. Copy config.example.sh first." >&2
    exit 2
fi
# A local shell configuration is supplied deliberately by the operator.
source "${BC_CONFIG}"
: "${PLINK_BIN:=plink}"
: "${BEDTOOLS_BIN:=bedtools}"
: "${OUTPUT_ROOT:?Set OUTPUT_ROOT in the local configuration}"
: "${SAMPLE_KEEP:?Set SAMPLE_KEEP in the local configuration}"
: "${BC_CONDITION:?The calling script must identify its source condition}"
case "${BC_CONDITION}" in
    APGp1) BC_VCF_ROOT=${VCF_ROOT_ORIGINAL:?Set VCF_ROOT_ORIGINAL} ;;
    APGp1_TR_homopolymer|APGp1_str) BC_VCF_ROOT=${VCF_ROOT_FILTERED:?Set VCF_ROOT_FILTERED} ;;
    *) echo "Unknown condition: ${BC_CONDITION}" >&2; exit 2 ;;
esac
BC_BLOCK_ROOT="${OUTPUT_ROOT}/${BC_CONDITION}/block"

bc_args() {
    if [[ "$1" -ne "$2" ]]; then
        echo "Wrong argument count for ${BASH_SOURCE[1]}; see its source interface." >&2
        exit 2
    fi
}
bc_chr() {
    if [[ ! "$1" =~ ^chr([1-9]|1[0-9]|2[0-2])$ ]]; then
        echo "Expected an autosome chr1..chr22, got: $1" >&2
        exit 2
    fi
}
bc_label() {
    if [[ ! "$1" =~ ^[A-Za-z0-9_.-]+$ || "$1" == '.' || "$1" == '..' ]]; then
        echo "Invalid condition/output label: $1" >&2
        exit 2
    fi
}
bc_file() {
    [[ -f "$1" ]] || { echo "Missing input: $1" >&2; exit 2; }
}
bc_pairs() {
    # The same active rows as the final source commands: first two or last five.
    if [[ "${BC_CONDITION}" == APGp1_str ]]; then
        tail -n 5 "${BC_MODULE_DIR}/${BC_CONDITION}/pair.txt"
    else
        head -n 2 "${BC_MODULE_DIR}/${BC_CONDITION}/pair.txt"
    fi
}
bc_groups() {
    printf '%s\n' snp
    bc_pairs | cut -f 2
}
