#!/usr/bin/env bash
# Classifies already-generated WhatsHap results. Never computes switch/flip counts.
# Usage: bash 02.discordance.sh /absolute/or/relative/results/strict/chr22/SAMPLE
set -euo pipefail
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
out=$(cd "${1:?completed sample/chromosome output directory required}" && pwd)
[[ -e "$out/SER_FER.complete" ]] || { echo 'SER/FER stage is incomplete' >&2; exit 1; }
chr=$(awk -F '\t' '$1=="chromosome" {print $2}' "$out/run_info.tsv")
sample=$(awk -F '\t' '$1=="sample" {print $2}' "$out/run_info.tsv")
source "${CONFIG:-${script_dir}/config.sh}"
PYTHON=${PYTHON:-python3}
for group in ALL IN_PANEL; do
    g=$out/$group
    [[ ! -e "$g/NO_ASSESSABLE_PAIRS.txt" ]] || continue
    methods=(assembly plain panel_scaffold)
    [[ "$group" != IN_PANEL ]] || methods+=(panel_only)
    for method in "${methods[@]}"; do
        args=(--context matched-benchmark --sample "$sample" --chrom "$chr"
              --longest-block "$g/${method}.longest-block.tsv" --pairwise "$g/${method}.pairwise.tsv"
              --reference "$g/reference.bcf" --estimate "$g/${method}.bcf"
              --targets "$g/reference.bcf" --input-genotypes "$out/input/raw.eligible.bcf"
              --alignment whatshap --position-base 0 --out-prefix "$g/${method}.classification")
        [[ -z "${ANNOTATION_TSV:-}" ]] || args+=(--annotation-tsv "$ANNOTATION_TSV")
        "$PYTHON" "$script_dir/classification/classify_matched_tsv.py" "${args[@]}"
        gzip -cd "$g/${method}.classification.whatshap_sites.tsv.gz" |
            awk 'BEGIN{FS=OFS="\t"} {sub(/\r$/,"")} NR==1 {for(i=1;i<=NF;i++) col[$i]=i;next}
                 $(col["status"])=="DISCORDANT" {print $(col["chrom"]),$(col["vcf_pos"])}' \
            > "$g/${method}.discordant.positions.tsv"
        for dataset in reference "$method"; do
            if [[ -s "$g/${method}.discordant.positions.tsv" ]]; then
                "$BCFTOOLS" view --targets-overlap 0 -T "$g/${method}.discordant.positions.tsv" \
                    -Ob -o "$g/${method}.discordant.${dataset}.bcf" "$g/${dataset}.bcf"
            else
                "$BCFTOOLS" view -h "$g/${dataset}.bcf" |
                    "$BCFTOOLS" view -Ob -o "$g/${method}.discordant.${dataset}.bcf" -
            fi
            "$BCFTOOLS" index -f "$g/${method}.discordant.${dataset}.bcf"
        done
    done
done
touch "$out/DISCORDANCE.complete"
