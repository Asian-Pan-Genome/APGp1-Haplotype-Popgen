#!/usr/bin/env bash
# Override an input through an environment variable, or edit its default here.
# Sourced after chr/sample/script_dir have been assigned by 01.compare_pedigree_phase.sh.
BCFTOOLS=${BCFTOOLS:-bcftools}
WHATSHAP=${WHATSHAP:-whatshap}
THREADS=${THREADS:-2}
PEDIGREE=${PEDIGREE:-${script_dir}/inputs/136_trio-01.sample.fam}
APGP1_DATA_ROOT=${APGP1_DATA_ROOT:-/path/to/APGp1}
TRIO_ROOT=${TRIO_ROOT:-${APGP1_DATA_ROOT}/trio_nl}
STAT_ROOT=${STAT_ROOT:-${APGP1_DATA_ROOT}/sr_160}
ASSEMBLY_ROOT=${ASSEMBLY_ROOT:-${APGP1_DATA_ROOT}/assembly_160}
PANEL_CATALOGUE=${PANEL_CATALOGUE:-${APGP1_DATA_ROOT}/resources/1KGP.CHM13v2.0.whole_genome.recalibrated.snp_indel.pass.phased.native_maps.3202.bcf.gz}
base=CHM13-APGp1.${chr}.recalibrated.addtag.filter.ex_tc.all
RAW=${RAW:-${TRIO_ROOT}/${chr}/${chr}.recalibrated.all.addtag.filter.vcf.gz}
TRIO=${TRIO:-${TRIO_ROOT}/${chr}/${chr}.recalibrated.all.addtag.filter.trio.phased.bcf}
ASSEMBLY=${ASSEMBLY:-${ASSEMBLY_ROOT}/${chr}/CHM13-APGp1_MC.${chr}.ex_tc.final.SNPs_INDELs_SVs.filtered.norm.rename.bcf}
PLAIN=${PLAIN:-${STAT_ROOT}/${chr}/${base}.plain.phased.bcf}
PANEL_ONLY=${PANEL_ONLY:-${STAT_ROOT}/${chr}/${base}.1kgp.phased.bcf}
PANEL_SCAFFOLD=${PANEL_SCAFFOLD:-${STAT_ROOT}/${chr}/${base}.1kgp.scaffold.phased.bcf}
