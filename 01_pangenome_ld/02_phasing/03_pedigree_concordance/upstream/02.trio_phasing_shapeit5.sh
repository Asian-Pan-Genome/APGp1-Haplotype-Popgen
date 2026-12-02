#!/usr/bin/env bash
# SHAPEIT5 pedigree-informed joint phasing of the merged SNP/indel/SV VCF.
# Usage: bash 02.trio_phasing_shapeit5.sh chr1 [threads]
# Run autosomes separately. All outputs are written under BASE_DIR/chrN/.
# Environment overrides: BASE_DIR, PEDIGREE, MAP, PHASE_COMMON, BCFTOOLS,
#                       THREADS, EXPORT_VCF.
# The study uses an HMM effective population size of 135,000.
# Documentation: https://odelaneau.github.io/shapeit/docs/documentation/phase_common/

set -euo pipefail
export LC_ALL=C
note() { printf '[%s] %s\n' "$(date '+%F %T')" "$*"; }

chr=${1:?Usage: bash 02.trio_phasing_shapeit5.sh chr1 [threads]}
base=${BASE_DIR:-/path/to/APGp1/trio_nl}
out_dir=${base}/${chr}
input=${out_dir}/${chr}.recalibrated.all.addtag.filter.vcf.gz
pedigree=${PEDIGREE:-${base}/136_trio-01.sample.fam}
map=${MAP:-/path/to/APGp1/resources/maps/${chr}.t2t.scaled.gmap.gz}
phase_common=${PHASE_COMMON:-phase_common_static}
bcftools=${BCFTOOLS:-bcftools}
threads=${2:-${THREADS:-${SLURM_CPUS_PER_TASK:-8}}}
export_vcf=${EXPORT_VCF:-1}

mkdir -p "$out_dir"
prefix=${out_dir}/${chr}.recalibrated.all.addtag.filter.trio.phased
phased_bcf=${prefix}.bcf
phased_vcf=${prefix}.vcf.gz
shapeit_log=${prefix}.shapeit5.log
summary=${prefix}.summary.tsv
samples=${prefix}.input.samples.txt
ped_used=${prefix}.pedigree.fam

"$bcftools" query -l "$input" > "$samples"
n_samples=$(awk 'END {print NR+0}' "$samples")

# Keep the source pedigree unchanged. Remove CRLF, blank lines and comments.
# Required columns: childID fatherID motherID (NOT six-column PLINK FAM).
awk 'BEGIN {OFS="\t"} {sub(/\r$/, "")} /^[[:space:]]*($|#)/ {next} {print $1,$2,$3}' \
    "$pedigree" > "$ped_used"
n_trios=$(awk 'END {print NR+0}' "$ped_used")

# --filter-maf requires AC/AN. The preceding merge script updates these when
# subsetting to 408 samples. These fields must describe the current genotypes.
n_input=$("$bcftools" index -n "$input")

# With 408 diploid samples, even a singleton has MAF >= 1/816 > 0.001.
# PBWT MAC=5 selects PBWT conditioning markers; it is not a site-exclusion MAC.
# Use the study MCMC, PBWT and HMM settings with the CHM13 genetic map.
# No --filter-snp: include biallelic SNPs, indels and SVs.
# No --reference: keep target variants absent from the SNP/indel-only panel.
"$phase_common" \
    --input "$input" \
    --output "$phased_bcf" \
    --thread "$threads" \
    --filter-maf 0.001 \
    --mcmc-iterations '10b,1p,1b,1p,1b,1p,1b,1p,10m' \
    --pbwt-modulo 0.1 \
    --pbwt-depth 8 \
    --pbwt-mac 5 \
    --pbwt-mdr 0.1 \
    --region "$chr" \
    --pbwt-window 5 \
    --hmm-window 5 \
    --hmm-ne 135000 \
    --map "$map" \
    --pedigree "$ped_used" \
    --log "$shapeit_log"

# Separate indexing avoids depending on newer automatic-index options.
"$bcftools" index -f "$phased_bcf"
"$bcftools" query -l "$phased_bcf" > "${prefix}.output.samples.txt"
n_phased=$("$bcftools" index -n "$phased_bcf")

if [[ "$export_vcf" == 1 ]]; then
    note "Exporting phased VCF..."
    "$bcftools" view --threads "$threads" -Oz -o "$phased_vcf" "$phased_bcf"
    "$bcftools" index -f -t "$phased_vcf"
fi

{
    printf 'metric\tvalue\n'
    printf 'chromosome\t%s\n' "$chr"
    printf 'samples\t%s\n' "$n_samples"
    printf 'trios\t%s\n' "$n_trios"
    printf 'input_records\t%s\n' "$n_input"
    printf 'output_records\t%s\n' "$n_phased"
    printf 'filter_maf\t0.001\n'
    printf 'hmm_ne\t135000\n'
    printf 'input\t%s\n' "$input"
    printf 'pedigree\t%s\n' "$ped_used"
    printf 'map\t%s\n' "$map"
    printf 'phased_bcf\t%s\n' "$phased_bcf"
    if [[ "$export_vcf" == 1 ]]; then printf 'phased_vcf\t%s\n' "$phased_vcf"; fi
} > "$summary"

note "Completed: $phased_bcf"
if [[ "$export_vcf" == 1 ]]; then note "Completed: $phased_vcf"; fi
note "Summary: $summary"
