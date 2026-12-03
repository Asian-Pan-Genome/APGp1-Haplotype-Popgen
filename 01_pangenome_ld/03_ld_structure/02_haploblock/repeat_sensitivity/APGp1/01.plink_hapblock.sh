#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
BC_CONDITION=APGp1
source "${SCRIPT_DIR}/../common.sh"
bc_args 2 "$#"
chr=$1
bc_chr "${chr}"
group=$2
bc_label "${group}"

input="${BC_BLOCK_ROOT}/${chr}/CHM13-APGp1_MC.${chr}.ex_tc.final.SNPs.biallelic.addtag.filter.qc_passed"
out="${BC_BLOCK_ROOT}/${group}"

#input1=
#out1=block/snp_indel

#input2=
#out2=snp_indel_sv

for ext in bed bim fam; do bc_file "${input}.${ext}"; done
mkdir -p "${out}"
"${PLINK_BIN}" --bfile "${input}" --chr ${chr} --out "${out}/${chr}.snp.ld_block" --blocks-min-maf 0.05 --blocks-max-kb 10000 --blocks 'no-pheno-req' --threads 4

if [ $? -ne 0 ]; then
    echo "Error: plink step1 failed. Please check your VCF file and parameters."
    exit 1
fi

#plink --bfile ${input1} --chr ${chr} --out ${out1}/${chr}.snp.ld_block --blocks-min-maf 0.05 --blocks-max-kb 5000 --blocks 'no-pheno-req' --threads 4

#plink --bfile ${input2} --chr ${chr} --out ${out2}/${chr}.snp.ld_block --blocks-min-maf 0.05 --blocks-max-kb 5000 --blocks 'no-pheno-req' --threads 4
