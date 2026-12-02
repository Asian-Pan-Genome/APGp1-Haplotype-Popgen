#!/usr/bin/env bash
# Edit defaults here, or export variables before bash/sbatch. No new region mask.
pedigree_config_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
ASSEMBLY_PACKAGE=${ASSEMBLY_PACKAGE:-${pedigree_config_dir}/../assembly_reference}
PEDIGREE_PACKAGE=${PEDIGREE_PACKAGE:-${pedigree_config_dir}/../../03_pedigree_concordance/workflow}
export ASSEMBLY_RESULTS=${ASSEMBLY_RESULTS:-${ASSEMBLY_PACKAGE}/results_assembly_scaffold_serfer_v1}
export PEDIGREE_RESULTS=${PEDIGREE_RESULTS:-${PEDIGREE_PACKAGE}/results_bcftools}
export BCFTOOLS=${BCFTOOLS:-bcftools}
export WHATSHAP=${WHATSHAP:-whatshap}
export PYTHON=${PYTHON:-python3}
export THREADS=${THREADS:-2}
# Use chromosome only for input phases ligated across the whole chromosome.
export MISSING_PS=${MISSING_PS:-chromosome}
# Optional original allele-keyed classification annotation; blank uses assembly INFO.
export ANNOTATION_TSV=${ANNOTATION_TSV:-}
export KEEP_INTERMEDIATE=${KEEP_INTERMEDIATE:-0}
export BOOTSTRAPS=${BOOTSTRAPS:-5000}
# Optional shell file to activate your existing environment on compute nodes.
# Wrappers source this file before starting Python.
ENV_SETUP=${ENV_SETUP:-}
