#!/usr/bin/env bash
# Prepare the folded CHA/OTH/AFR site-frequency spectrum from callable SNPs.
# Run in an environment containing BCFtools, bedtools, HTSlib and moments.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/00.config.sh"
D="${WORK}/assembly"
mkdir -p "${WORK}/samples" "${D}/input/chrom" "${D}/sfs"

# Use the study's population membership; non_EAS_AFR is labelled OTH in the model.
cp "${HERE}/samples/CHA.txt" "${WORK}/samples/CHA.txt"
cp "${HERE}/samples/non_EAS_AFR.txt" "${WORK}/samples/non_EAS_AFR.txt"
cp "${HERE}/samples/AFR.txt" "${WORK}/samples/AFR.txt"

cat "${WORK}/samples/CHA.txt" \
    "${WORK}/samples/non_EAS_AFR.txt" \
    "${WORK}/samples/AFR.txt" > "${D}/input/all.samples.txt"

awk 'NF{print $1"\tCHA"}' "${WORK}/samples/CHA.txt" > "${D}/input/popfile.txt"
awk 'NF{print $1"\tOTH"}' "${WORK}/samples/non_EAS_AFR.txt" >> "${D}/input/popfile.txt"
awk 'NF{print $1"\tAFR"}' "${WORK}/samples/AFR.txt" >> "${D}/input/popfile.txt"

# Merge callable autosomal intervals and measure their total length for uL.
zcat -f "${ASM_NEUTRAL_BED}" \
 | awk '$1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ {print $1"\t"$2"\t"$3}' \
 | sort -k1,1V -k2,2n | bedtools merge -i - \
 | bgzip -c > "${D}/input/neutral.autosomes.bed.gz"
tabix -f -p bed "${D}/input/neutral.autosomes.bed.gz"

zcat "${D}/input/neutral.autosomes.bed.gz" \
 | awk '{s+=($3-$2)} END{printf "%.0f\n",s}' \
 > "${D}/input/callable_length.txt"

# Retain callable biallelic SNPs without a MAF filter, preserving rare alleles.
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

python "${HERE}/scripts/01.build_sfs.py" \
  --vcf-dir "${D}/input/chrom" \
  --popfile "${D}/input/popfile.txt" \
  --pops CHA OTH AFR \
  --projection "${ASM_SFS_PROJ}" \
  --chroms ${AUTOSOMES} \
  --out "${D}/sfs/CHA_OTH_AFR.folded.fs"
