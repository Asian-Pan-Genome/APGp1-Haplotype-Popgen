#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
BC_CONDITION=APGp1_TR_homopolymer
source "${SCRIPT_DIR}/../common.sh"
bc_args 2 "$#"
chr=$1
bc_chr "${chr}"
var_type=$2
bc_label "${var_type}"
vcf="${BC_VCF_ROOT}/${chr}/CHM13-APGp1_MC.${chr}.ex_tc.final.dip.${var_type}.rm_tr.vcf.gz"
out="${BC_BLOCK_ROOT}/${chr}"
maf=0.01
geno=0.1
mind=0.1

date

mkdir -p "${out}"

## format change
bc_file "${vcf}"
bc_file "${SAMPLE_KEEP}"
"${PLINK_BIN}" --vcf "${vcf}" \
      --make-bed \
      --vcf-half-call m \
      --keep "${SAMPLE_KEEP}" \
      --double-id \
      --threads 4 \
      --out "${out}/$(basename "${vcf}" .vcf.gz)"

if [ $? -ne 0 ]; then
    echo "Error: plink step1 failed. Please check your VCF file and parameters."
    exit 1
fi

## qc
"${PLINK_BIN}" --bfile "${out}/$(basename "${vcf}" .vcf.gz)" \
      --maf ${maf} \
      --geno ${geno} \
      --mind ${mind} \
      --hwe 1e-6 \
      --make-bed \
      --allow-extra-chr \
      --threads 4 \
      --out "${out}/$(basename "${vcf}" .vcf.gz).qc_passed"

if [ $? -ne 0 ]; then
    echo "Error: QC step failed. Please check your VCF file and parameters."
    exit 1
fi

## ld pruning
"${PLINK_BIN}" --bfile "${out}/$(basename "${vcf}" .vcf.gz).qc_passed" \
      --indep-pairwise 50 5 0.2 \
      --threads 4 \
      --out "${out}/$(basename "${vcf}" .vcf.gz).qc_passed.prune"

"${PLINK_BIN}" --bfile "${out}/$(basename "${vcf}" .vcf.gz).qc_passed" \
      --extract "${out}/$(basename "${vcf}" .vcf.gz).qc_passed.prune.prune.in" \
      --make-bed \
      --threads 4 \
      --out "${out}/$(basename "${vcf}" .vcf.gz).qc_passed.pruned"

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
