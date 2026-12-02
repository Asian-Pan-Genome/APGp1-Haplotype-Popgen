#!/usr/bin/env bash
# Defaults for the existing assembly-scaffold experiment; env vars override paths.
BCFTOOLS=${BCFTOOLS:-bcftools}
WHATSHAP=${WHATSHAP:-whatshap}
PYTHON=${PYTHON:-python3}
THREADS=${THREADS:-2}
# Use chromosome for ligated chromosome-wide phase without explicit PS tags.
MISSING_PS=${MISSING_PS:-chromosome}
APGP1_DATA_ROOT=${APGP1_DATA_ROOT:-/path/to/APGp1}
ASSEMBLY_ROOT=${ASSEMBLY_ROOT:-${APGP1_DATA_ROOT}/assembly_160}
base=CHM13-APGp1_MC.${chr}.ex_tc.final.SNPs_INDELs_SVs.filtered.norm.rename
REFERENCE=${REFERENCE:-${ASSEMBLY_ROOT}/${chr}/${base}.bcf}
ESTIMATE=${ESTIMATE:-${ASSEMBLY_ROOT}/${chr}/${base}.1kg.in_panel_scaffolding.phased.full.bcf}
SCAFFOLD=${SCAFFOLD:-${ASSEMBLY_ROOT}/${chr}/${base}.1kg.in_panel.no_missing.bcf}
PANEL=${PANEL:-${APGP1_DATA_ROOT}/resources/1KGP.CHM13v2.0.whole_genome.recalibrated.snp_indel.pass.phased.native_maps.3202.bcf.gz}
