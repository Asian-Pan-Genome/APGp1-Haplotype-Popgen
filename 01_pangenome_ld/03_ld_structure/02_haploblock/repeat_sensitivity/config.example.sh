#!/usr/bin/env bash
# Copy to config.local.sh (ignored by Git). Use absolute paths in local overrides.
PLINK_BIN="plink"
BEDTOOLS_BIN="bedtools"
VCF_ROOT_ORIGINAL="/path/to/pangenome_callsets"
VCF_ROOT_FILTERED="/path/to/pangenome_callsets/ex_tc"
OUTPUT_ROOT="/path/to/block_comparison_work"
# This existing repository list matches the supplied archive's 155 FID/IID rows.
SAMPLE_KEEP="${BC_MODULE_DIR}/../155.unrelated.APGp1.sample.list"

# Resource filename/version observed in the original block/cmd; set its local path.
PANMASK_EASY_BED="/path/to/chm13.pm151a-v2.easy.bed"
PANMASK_EASY_URL=""

# AUTHOR_INPUT_NEEDED: actual GIAB resources are not recorded in the source cmd.
# The revision response cites v3.6 and CHM13 coordinates; preserve these as metadata.
GIAB_DOCUMENTED_RELEASE="v3.6"
REFERENCE_COORDINATES="T2T-CHM13v2.0"
GIAB_TR_HP_BED=""
GIAB_TR_HP_URL=""
GIAB_TR_HP_SHA256=""
GIAB_STR_BED=""
GIAB_STR_URL=""
GIAB_STR_SHA256=""
UPSTREAM_TR_HP_SCRIPT=""
UPSTREAM_STR_SCRIPT=""
ORIGINAL_VS_EX_TC_NOTE=""

# AUTHOR_INPUT_NEEDED: metadata slots only; no new coverage algorithm is implied.
FINAL_COVERAGE_SCRIPT=""
FINAL_COVERAGE_USAGE=""
BEDTOOLS_STUDY_VERSION=""
