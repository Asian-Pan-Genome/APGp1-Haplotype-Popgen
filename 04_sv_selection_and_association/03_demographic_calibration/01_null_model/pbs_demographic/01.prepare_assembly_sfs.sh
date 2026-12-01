#!/usr/bin/env bash
#set -euo pipefail
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
source "${CONDA_ACTIVATE}" "${CONDA_ENV}"

D="${WORK}/assembly"
mkdir -p "${D}/input/chrom"

date

cat "${WORK}/samples/CHA.txt" \
    "${WORK}/samples/non_EAS_AFR.txt" \
    "${WORK}/samples/AFR.txt" > "${D}/input/all.samples.txt"

awk 'NF{print $1"\tCHA"}' "${WORK}/samples/CHA.txt" > "${D}/input/popfile.txt"
awk 'NF{print $1"\tOTH"}' "${WORK}/samples/non_EAS_AFR.txt" >> "${D}/input/popfile.txt"
awk 'NF{print $1"\tAFR"}' "${WORK}/samples/AFR.txt" >> "${D}/input/popfile.txt"

# Verify every sample is present in the neutral SNP VCF.
bcftools query -l "${ASM_NEUTRAL_SNP_VCF}" | sort > "${D}/input/vcf.samples"
sort "${D}/input/all.samples.txt" > "${D}/input/requested.samples"
comm -23 "${D}/input/requested.samples" "${D}/input/vcf.samples" > "${D}/input/missing.samples"
[[ ! -s "${D}/input/missing.samples" ]] || {
    echo "Samples absent from ASM_NEUTRAL_SNP_VCF:" >&2
    cat "${D}/input/missing.samples" >&2
    exit 1
}

# Exact callable length used in uL.
zcat -f "${ASM_NEUTRAL_BED}" \
 | awk '$1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ {print $1"\t"$2"\t"$3}' \
 | sort -k1,1V -k2,2n | bedtools merge -i - \
 | bgzip -c > "${D}/input/neutral.autosomes.bed.gz"
tabix -f -p bed "${D}/input/neutral.autosomes.bed.gz"

zcat "${D}/input/neutral.autosomes.bed.gz" \
 | awk '{s+=($3-$2)} END{printf "%.0f\n",s}' \
 > "${D}/input/callable_length.txt"

# SNPs only, biallelic, no MAF filtering.
bcftools view -S "${D}/input/all.samples.txt" \
    -R "${D}/input/neutral.autosomes.bed.gz" \
    -m2 -M2 -v snps -f PASS,. \
    -Oz -o "${D}/input/neutral.snps.vcf.gz" \
    "${ASM_NEUTRAL_SNP_VCF}"
bcftools index -f -t "${D}/input/neutral.snps.vcf.gz"

for chr in ${AUTOSOMES}; do
    bcftools view -r "${chr}" \
      -Oz -o "${D}/input/chrom/${chr}.vcf.gz" \
      "${D}/input/neutral.snps.vcf.gz"
    bcftools index -f -t "${D}/input/chrom/${chr}.vcf.gz"
done

python "${HERE}/scripts/build_sfs.py" \
  --vcf-dir "${D}/input/chrom" \
  --popfile "${D}/input/popfile.txt" \
  --pops CHA OTH AFR \
  --projection "${ASM_SFS_PROJ}" \
  --chroms ${AUTOSOMES} \
  --out "${D}/sfs/CHA_OTH_AFR.folded.fs"

echo "finish!"
date
