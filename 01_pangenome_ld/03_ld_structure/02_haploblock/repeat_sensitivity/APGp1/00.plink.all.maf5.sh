#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
BC_CONDITION=APGp1
source "${SCRIPT_DIR}/../common.sh"
bc_args 2 "$#"
chr=$1
bc_chr "${chr}"
var_type=$2
bc_label "${var_type}"
vcf="${BC_VCF_ROOT}/${chr}/CHM13-APGp1_MC.${chr}.ex_tc.final.dip.${var_type}.vcf.gz"
in="${BC_BLOCK_ROOT}/${chr}"
out="${BC_BLOCK_ROOT}/${chr}/maf5"
maf=0.05
geno=0.1
mind=0.1

date

mkdir -p "${out}"

## qc
"${PLINK_BIN}" --bfile "${in}/$(basename "${vcf}" .vcf.gz)" \
      --double-id \
      --maf ${maf} \
      --geno ${geno} \
      --mind ${mind} \
      --hwe 1e-6 \
      --make-bed \
      --allow-extra-chr \
      --threads 4 \
      --out "${out}/$(basename "${vcf}" .vcf.gz).qc_passed"

status=$?

echo

if [ $status -eq 0 ]; then
    echo "Step2 completed successfully."
    echo
    echo "finish!"
    echo
    echo $(date)
else
    echo "Step2 exited with error."
    echo
    echo "exit with error!!"
    echo
    echo $(date)
fi
