#!/usr/bin/env bash
set -euo pipefail
date

chr="$1"
sample="$2"
outdir="${3:-legacy_whatshap_v3_2}"
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
python_bin="${PYTHON_BIN:-python3}"
root="${WHATSHAP_ROOT:-/path/to/APGp1/legacy_out_of_panel}"
stem="${root}/${chr}/${sample}.assem.1kgp.out_of_panel"
data_root="${DATA_ROOT:-/path/to/APGp1/assembly_160}"
base="CHM13-APGp1_MC.${chr}.ex_tc.final.SNPs_INDELs_SVs.filtered.norm.rename"
scaffold="${SCAFFOLD_VCF:-${data_root}/${chr}/${base}.1kg.in_panel.no_missing.bcf}"
panel="${PANEL_SITES_VCF:-/path/to/APGp1/resources/1KGP.CHM13v2.0.whole_genome.recalibrated.snp_indel.pass.phased.native_maps.3202.bcf.gz}"
echo 'Legacy TSV subset: out-of-panel only. Use run_chr.sh for complete non-scaffold evaluation.' >&2
args=(--longest-block "${LONGEST_BLOCK_TSV:-${stem}.longest-block.tsv}" --pairwise "${PAIRWISE_TSV:-${stem}.pairwise.tsv}"
      --sample "$sample" --chrom "$chr" --alignment "${ALIGNMENT:-whatshap}" --position-base "${POSITION_BASE:-0}"
      --duplicate-policy "${DUPLICATE_POLICY:-exclude-conflicts}"
      --min-anchors "${MIN_ANCHORS:-2}" --scaffold "$scaffold" --out-prefix "${outdir}/${chr}/${sample}")
if [[ "$panel" != "-" ]]; then args+=(--panel-sites "$panel"); fi
if [[ -n "${TARGETS_VCF:-}" ]]; then args+=(--targets "$TARGETS_VCF"); fi
if [[ -n "${REFERENCE_VCF:-}" ]]; then args+=(--reference "$REFERENCE_VCF"); fi
if [[ -n "${ESTIMATE_VCF:-}" ]]; then args+=(--estimate "$ESTIMATE_VCF"); fi
if [[ -n "${INPUT_VCF:-}" ]]; then args+=(--input-genotypes "$INPUT_VCF"); fi
if [[ -n "${ANNOTATION_TSV:-}" ]]; then args+=(--annotation-tsv "$ANNOTATION_TSV"); fi
if [[ "${ALLOW_LONGEST_BLOCK_ONLY:-0}" == "1" ]]; then args+=(--allow-longest-block-only); fi
if [[ "${FORCE:-0}" == "1" ]]; then args+=(--force); fi
"$python_bin" "${script_dir}/classify_whatshap_tsv.py" "${args[@]}"

echo "finish"
date
