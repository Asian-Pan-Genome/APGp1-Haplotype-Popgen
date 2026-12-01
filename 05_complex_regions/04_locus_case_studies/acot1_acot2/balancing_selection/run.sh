#!/usr/bin/env bash
set -euo pipefail
# Run from this directory. VCF_ROOT contains chr1/ ... chr22/.
# Set BETASCAN to BetaScan.py; use the original polarized, PanMask-filtered CHA cohort.
: "${VCF_ROOT:?Set VCF_ROOT to the polarized VCF directory}"
: "${BETASCAN:?Set BETASCAN to the path of BetaScan.py}"
export BETASCAN
scan=${1:-unfolded}
for i in {1..22}; do
    chr="chr${i}"
    vcf="$VCF_ROOT/$chr/CHM13-APGp1-HPRCp1-HGSVCp3_MC.${chr}.ex_tc.final.SNPs_SVs.biallelic.addtag.filter.unrelated.CHA.polar.panmasked.vcf.gz"
    bash 01.get_derived.info.sh "$chr" "$vcf"
    bash 02.betascan.sh "$chr" "$scan"
done
bash 03.merge.sh "$scan"
# Run the locus extraction separately after setting ASSEMBLY_VCF and HPRC2_VCF.
