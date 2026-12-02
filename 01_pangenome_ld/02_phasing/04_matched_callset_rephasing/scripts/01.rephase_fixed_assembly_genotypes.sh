#!/usr/bin/env bash
# Reuse the actual assembly-native scaffold; do not rebuild it from panel positions.
# Usage: bash 01.rephase_fixed_assembly_genotypes.sh chr22 NATIVE.bcf SCAFFOLD.bcf MAP.gz OUTPUT_PREFIX
set -euo pipefail
chr=${1:?chromosome required}
native=${2:?native BCF required}
scaffold=${3:?actual scaffold BCF required}
map=${4:?genetic map required}
prefix=${5:?new output prefix required}
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
phase_common=${PHASE_COMMON:-phase_common_static}
bcftools=${BCFTOOLS:-bcftools}
python=${PYTHON:-python3}
mkdir -p -- "$(dirname -- "$prefix")"
sha256sum -- "$native" "$scaffold" "$map" > "${prefix}.inputs.sha256"
"$bcftools" --version > "${prefix}.bcftools.version.txt"
"$phase_common" --help > "${prefix}.shapeit.help.txt" 2>&1
"$phase_common" --input "$native" --scaffold "$scaffold" --output "${prefix}.bcf" \
    --thread "${THREADS:-24}" --map "$map" --region "$chr" --log "${prefix}.shapeit.log"
"$bcftools" index -f "${prefix}.bcf"
"$python" "$script_dir/audit_fixed_genotypes.py" --native "$native" --rephased "${prefix}.bcf" \
    --chrom "$chr" --expected-samples "${EXPECTED_SAMPLES:-160}" --scaffold "$scaffold" \
    --out "${prefix}.genotype_audit"
