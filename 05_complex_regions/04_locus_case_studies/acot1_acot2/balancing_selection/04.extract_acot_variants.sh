#!/usr/bin/env bash
set -euo pipefail
# All VCFs must be indexed and use CHM13v2.0 coordinates.
: "${ASSEMBLY_VCF:?Set ASSEMBLY_VCF to the chr14 SNP/SV VCF}"
: "${HPRC2_VCF:?Set HPRC2_VCF to the HPRC2 VCF}"
scan=${1:-unfolded}
base="CHA.autosomes.beta1.std.${scan}"
mkdir -p locus ld
# Retain the original strict BED bounds for the ACOT candidate sites.
awk '$1=="chr14" && $2>67735000 && $3<67793500' "$base.top1pct.bed" > locus/acot.top1pct.bed
# Include the deletion VCF record anchor and candidate SNPs.
# .bed filenames explicitly specify zero-based, half-open coordinates.
{ printf 'chr14\t67735536\t67735537\n'; cut -f1-3 locus/acot.top1pct.bed; } \
  | sort -k1,1 -k2,2n -k3,3n -u > locus/acot.with_deletion.bed
bcftools view -R locus/acot.top1pct.bed --regions-overlap 0 -Oz \
  -o locus/HPRC2.acot.candidate_snps.vcf.gz "$HPRC2_VCF"
bcftools index -t locus/HPRC2.acot.candidate_snps.vcf.gz
bcftools view -r chr14:67735000-67793500 -v indels -Oz \
  -o locus/HPRC2.acot.indels.vcf.gz "$HPRC2_VCF"
bcftools index -t locus/HPRC2.acot.indels.vcf.gz
bcftools view -R locus/acot.with_deletion.bed --regions-overlap 0 -Ou "$ASSEMBLY_VCF" \
  | bcftools norm -m -any --multi-overlaps 0 -Oz -o ld/acot.snps_and_deletion.vcf.gz
bcftools index -t ld/acot.snps_and_deletion.vcf.gz
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' ld/acot.snps_and_deletion.vcf.gz \
  > ld/acot.genotypes.tsv
bcftools query -l ld/acot.snps_and_deletion.vcf.gz > ld/samples.txt
# Optional African allele-frequency comparison from the original cmd.
if [[ -n ${AFR_SAMPLES:-} ]]; then
    bcftools view -R locus/acot.with_deletion.bed --regions-overlap 0 -S "$AFR_SAMPLES" -Ou "$ASSEMBLY_VCF" \
      | bcftools +fill-tags -Ou -- -t AN,AC,AF,MAF,F_MISSING,MAC \
      | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%AF\n' > locus/AFR.snps_and_deletion.af.tsv
    if [[ -n ${POLARIZED_SNP_VCF:-} ]]; then
        bcftools view -R locus/acot.top1pct.bed --regions-overlap 0 -v snps -S "$AFR_SAMPLES" -Ou "$POLARIZED_SNP_VCF" \
          | bcftools +fill-tags -Ou -- -t AN,AC,AF,MAF,F_MISSING,MAC \
          | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%AF\n' > locus/AFR.polarized_snps.af.tsv
    fi
fi
