#!/usr/bin/env bash
set -euo pipefail
date

chr="$1"
selection="${2:-all}"
outdir="${3:-concordance_v3_2}"
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
python_bin="${PYTHON_BIN:-python3}"
data_root="${DATA_ROOT:-/path/to/APGp1/assembly_160}"
base="CHM13-APGp1_MC.${chr}.ex_tc.final.SNPs_INDELs_SVs.filtered.norm.rename"
reference="${REFERENCE_VCF:-${data_root}/${chr}/${base}.bcf}"
estimate="${ESTIMATE_VCF:-${data_root}/${chr}/${base}.1kg.in_panel_scaffolding.phased.full.bcf}"
scaffold="${SCAFFOLD_VCF:-${data_root}/${chr}/${base}.1kg.in_panel.no_missing.bcf}"
panel="${PANEL_SITES_VCF:-/path/to/APGp1/resources/1KGP.CHM13v2.0.whole_genome.recalibrated.snp_indel.pass.phased.native_maps.3202.bcf.gz}"
label=cohort
args=(--reference "$reference" --estimate "$estimate" --scaffold "$scaffold" --chrom "$chr"
      --alignment "${ALIGNMENT:-whatshap}" --target-scope "${TARGET_SCOPE:-all-non-scaffold}"
      --missing-ps "${MISSING_PS:-error}" --min-anchors "${MIN_ANCHORS:-2}"
      --duplicate-policy "${DUPLICATE_POLICY:-exclude-conflicts}")
if [[ -f "$selection" ]]; then
    args+=(--samples "$selection")
elif [[ "$selection" == "all" || "$selection" == "-" ]]; then
    :
else
    args+=(--sample "$selection")
    label="$selection"
fi
if [[ "$panel" != "-" ]]; then args+=(--panel-sites "$panel"); fi
if [[ -n "${TARGETS_VCF:-}" ]]; then args+=(--targets "$TARGETS_VCF"); fi
# In the supplied assembly experiment, SHAPEIT5 --input was the assembly BCF.
# Override INPUT_VCF when the real upstream genotype input differs.
if [[ "${CHECK_INPUT_GT:-1}" == "1" ]]; then args+=(--input-genotypes "${INPUT_VCF:-$reference}"); fi
if [[ -n "${ANNOTATION_TSV:-}" ]]; then args+=(--annotation-tsv "$ANNOTATION_TSV"); fi
if [[ "${WRITE_SITES:-0}" == "1" ]]; then args+=(--write-sites); fi
if [[ "${FORCE:-0}" == "1" ]]; then args+=(--force); fi
args+=(--out-prefix "${outdir}/${chr}/${label}")
"$python_bin" "${script_dir}/classify_scaffold_phase.py" "${args[@]}"

echo "finish"
date
