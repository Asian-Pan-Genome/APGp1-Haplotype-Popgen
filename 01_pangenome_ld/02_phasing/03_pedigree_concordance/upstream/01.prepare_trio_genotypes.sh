#!/usr/bin/env bash
set -euo pipefail

date

chr=${1:?Usage: bash 01.prepare_trio_genotypes.sh chr1}
threads=${THREADS:-16}

vcf=${SMALL_VCF:?Set SMALL_VCF to the original 408-person-compatible small-variant VCF}
sv=${SV_VCF:?Set SV_VCF to the PanGenie SV VCF with verified parent sample identities}
samples=${SAMPLE_LIST:?Set SAMPLE_LIST to the 408-person list derived from the pedigree}

out=${OUT_ROOT:-.}/${chr}
mkdir -p "${out}"

small=${out}/${chr}.recalibrated.small.addtag.filter.vcf.gz
sv_sub=${out}/${chr}.pangenie.SVs.subset.vcf.gz
final=${out}/${chr}.recalibrated.all.addtag.filter.vcf.gz

old_id=C108-CZA-03
new_id=C108-CZA08-03

# Local temporary files; leave original VCFs and sample list unchanged.
requested=${out}/.requested.408.samples.txt
snp_samples=${out}/.snp.408.original_ids.txt
rename_map=${out}/.snp.rename.map.txt
small_pre=${out}/.snp.pre-rename.vcf.gz
snp_ids=${out}/.input.snp.samples.txt
sv_ids=${out}/.input.sv.samples.txt

cleanup() {
    rm -f "${requested}" "${snp_samples}" "${rename_map}" "${small_pre}" \
          "${snp_ids}" "${sv_ids}"
}
trap cleanup EXIT

# 0. Normalize sample list and build the old-ID version for SNP VCF.
awk 'NF { gsub(/\r/, "", $1); print $1 }' "${samples}" > "${requested}"

awk -v old="${old_id}" -v new="${new_id}" \
    '{if ($0==new) print old; else print}' "${requested}" > "${snp_samples}"
printf '%s\t%s\n' "${old_id}" "${new_id}" > "${rename_map}"

# 2. SNP/Indel: subset 408 using original ID; filter monomorphic sites.
#    Rename only the subset, avoiding a full-size renamed copy of the input VCF.
echo "[$(date)] Subsetting SNP/Indel VCF..."
bcftools view -S "${snp_samples}" -Ou "${vcf}" | \
    bcftools view -c 1:nonmajor -Oz -o "${small_pre}" \
    --threads "${threads}"

bcftools reheader -s "${rename_map}" -o "${small}" "${small_pre}"
bcftools index -f -t "${small}"

# 3. PanGenie SV: subset the same 408 final sample IDs; filter monomorphic sites.
echo "[$(date)] Subsetting SV VCF..."
bcftools view -S "${requested}" -Ou "${sv}" | \
    bcftools view -c 1:nonmajor -Oz -o "${sv_sub}" \
    --threads "${threads}" -W=tbi

# 5. Merge records and sort by genomic coordinates.
echo "[$(date)] Concatenating SNP/Indel and SV VCFs..."
bcftools concat -a -Ou "${small}" "${sv_sub}" | \
    bcftools sort -m 4G -T "${out}/sort.XXXXXX" \
    -Ou | bcftools +fill-tags -Oz -o "${final}" -- -t AC,AN
# Coordinate sorting precedes AC/AN recalculation on the merged genotypes.
bcftools index -f -t "${final}"

# 6. Summary and final check.
echo "SNP/Indel sites: $(bcftools index -n "${small}")"
echo "SV sites:        $(bcftools index -n "${sv_sub}")"
echo "Combined sites:  $(bcftools index -n "${final}")"
echo "Combined samples: $(bcftools query -l "${final}" | wc -l)"
echo "Output: ${final}"
date
