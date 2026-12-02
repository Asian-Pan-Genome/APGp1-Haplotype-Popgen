#!/usr/bin/env bash
# Copy to config.sh and replace /path/to/... with your own paths.
# Templates use literal {chrom} and {type}; do not replace these tokens.
PRIMARY_VCF_TEMPLATE='/path/to/primary/{chrom}/primary.{chrom}.{type}.vcf.gz'
VCFWAVE_VCF_TEMPLATE='/path/to/vcfwave/{chrom}/vcfwave.{chrom}.{type}.vcf.gz'
SOURCE_VCF='/path/to/source.multiallelic.vcf.gz'
OUTPUT_DIR='/path/to/results/vcfwave_added_variants'

# GIAB genome stratifications v3.6, CHM13@all (T2T-CHM13 coordinates).
# Release: https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/
GIAB_DIR='/path/to/genome-stratifications/v3.6/CHM13@all'
GIAB_STRATA=(
  "$GIAB_DIR/Union/CHM13_notinalldifficultregions.bed.gz"
  "$GIAB_DIR/Union/CHM13_alldifficultregions.bed.gz"
  "$GIAB_DIR/LowComplexity/CHM13_AllTandemRepeats.bed.gz"
  "$GIAB_DIR/LowComplexity/CHM13_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz"
  "$GIAB_DIR/Mappability/CHM13_lowmappabilityall.bed.gz"
  "$GIAB_DIR/SegmentalDuplications/CHM13_segdups.bed.gz"
)

VARIANT_TYPES=(SNPs INDELs SVs)
# Preserve the original chromosome scope: intersections include X/Y;
# concatenation, summaries and bubble-count analyses use autosomes only.
INTERSECT_CHROMS=(chr{1..22} chrX chrY)
SUMMARY_CHROMS=(chr{1..22})
THREADS=4
PYTHON=python3
