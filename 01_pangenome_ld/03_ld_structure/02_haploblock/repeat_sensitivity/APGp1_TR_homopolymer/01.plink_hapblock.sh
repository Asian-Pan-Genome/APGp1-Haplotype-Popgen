#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
BC_CONDITION=APGp1_TR_homopolymer
source "${SCRIPT_DIR}/../common.sh"
bc_args 2 "$#"
chr=$1
bc_chr "${chr}"
group=$2
bc_label "${group}"

input="${BC_BLOCK_ROOT}/${chr}/CHM13-APGp1_MC.${chr}.ex_tc.final.SNPs.biallelic.addtag.filter.rm_tr.qc_passed"
out="${BC_BLOCK_ROOT}/${group}"

date
mkdir -p "${out}"

for ext in bed bim fam; do bc_file "${input}.${ext}"; done
mkdir -p "${out}"
"${PLINK_BIN}" --bfile "${input}" --chr ${chr} --out "${out}/${chr}.snp.ld_block" --blocks-min-maf 0.05 --blocks-max-kb 10000 --blocks 'no-pheno-req' --threads 8

#plink --bfile "${input}" --chr ${chr} --out "${out}/${chr}.snp.ld_block.50mb" --blocks-min-maf 0.05 --blocks-max-kb 50000 --blocks 'no-pheno-req' --threads 8
status=$?

echo

if [ $status -eq 0 ]; then
    echo "Steps all completed successfully."
    echo
    echo "finish!"
    echo
    echo $(date)
else
    echo "Step exited with error."
    echo
    echo "exit with error!!"
    echo
    echo $(date)
fi
