#!/usr/bin/env bash
# Shared path/configuration handling. Analysis steps remain in the numbered files.
set -euo pipefail

VCFWAVE_SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
VCFWAVE_CONFIG="${VCFWAVE_CONFIG:-$VCFWAVE_SCRIPT_DIR/config.sh}"
fail() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
[[ -r "$VCFWAVE_CONFIG" ]] || fail "Copy config.example.sh to config.sh and set your paths, or export VCFWAVE_CONFIG."
# This is a user-edited Bash configuration file.
source "$VCFWAVE_CONFIG"
: "${PRIMARY_VCF_TEMPLATE:?Set PRIMARY_VCF_TEMPLATE in the configuration}"
: "${VCFWAVE_VCF_TEMPLATE:?Set VCFWAVE_VCF_TEMPLATE in the configuration}"
: "${SOURCE_VCF:?Set SOURCE_VCF in the configuration}"
: "${OUTPUT_DIR:?Set OUTPUT_DIR in the configuration}"
THREADS="${THREADS:-4}"
PYTHON="${PYTHON:-python3}"
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || fail 'THREADS must be a positive integer.'

require_file() { [[ -r "$1" ]] || fail "Missing or unreadable input: $1"; }
require_command() { command -v "$1" >/dev/null 2>&1 || fail "Required command is not available: $1"; }
check_type() {
  case "$1" in SNPs|INDELs|SVs) ;; *) fail "Unknown variant type: $1" ;; esac
}
check_class() {
  case "$1" in 0000|0001|0002|0003) ;; *) fail "Unknown isec subset: $1" ;; esac
}
expand_template() {
  local value="$1"
  value="${value//\{chrom\}/$3}"
  printf '%s\n' "${value//\{type\}/$2}"
}
