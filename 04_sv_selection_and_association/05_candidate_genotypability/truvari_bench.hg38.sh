#!/bin/bash
set -euo pipefail

date
vcf1=$1
vcf2=$2

truvari bench \
 --base ${vcf1} \
 --comp ${vcf2} \
 --pctovl 0.5 \
 --pctsize 0.7 \
 --refdist 1000 \
 -o truvari_out_hg38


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

