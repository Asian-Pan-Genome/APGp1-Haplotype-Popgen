#!/bin/bash
set -euo pipefail

## download chain from https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/chain/v1_nflo/chm13v2-grch38.chain
chain=chm13v2-grch38.chain
hg38=GRCh38.p14.fasta
final_sv_set=$1
out_vcf=$2
CrossMap vcf ${chain} ${final_sv_set}  ${hg38}  ${out_vcf}

bcftools view ${out_vcf} -Oz -o ${out_vcf}.gz -W=tbi

echo "finished"

date
