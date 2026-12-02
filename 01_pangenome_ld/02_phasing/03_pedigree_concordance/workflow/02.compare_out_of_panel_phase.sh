#!/usr/bin/env bash
# Re-evaluate matched markers absent from the full reference-panel catalogue.
# Put this script beside normalize_allele_case.awk and summarize_pairwise.awk.
# Usage: bash 02.compare_out_of_panel_phase.sh UNIT_DIR PANEL_CATALOGUE [OUTPUT_DIR]
# UNIT_DIR: results/strict/chr22/SAMPLE (or the corresponding joint directory).
# PANEL_CATALOGUE: the full panel actually used for phasing/scaffolding, on the
# same assembly and with the same allele normalization as the evaluation VCFs.
# Membership uses every panel record, regardless of the target sample's GT.
# This computes SER/FER AFTER subsetting; it does not attribute ALL-track errors.
set -euo pipefail
export LC_ALL=C

unit=${1:?Usage: bash 02.compare_out_of_panel_phase.sh UNIT_DIR PANEL_CATALOGUE [OUTPUT_DIR]}
panel=${2:?Full panel catalogue VCF.gz or BCF required}
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
unit=$(cd -- "$unit" && pwd)
sample=$(basename -- "$unit")
chr=$(basename -- "$(dirname -- "$unit")")
out=${3:-${unit}/OUT_OF_PANEL}
BCFTOOLS=${BCFTOOLS:-bcftools}
WHATSHAP=${WHATSHAP:-whatshap}

mkdir -p -- "$out"
out=$(cd -- "$out" && pwd)
exec > >(tee "$out/run.log") 2>&1

printf 'metric\tvalue\nsource_unit\t%s\npanel_catalogue\t%s\nchromosome\t%s\nsample\t%s\nmembership\tCHROM_POS_REF_ALT_exact\nmetric_context\tOUT_OF_PANEL_only_recomputed\n' \
    "$unit" "$panel" "$chr" "$sample" > "$out/run_info.tsv"

# Remove panel genotypes; keep its complete chromosome allele catalogue.
# Split multiallelic records without altering any evaluated phase or genotype.
# This does not replace reference-based left normalization: input representations
# must already match the panel representation used by the phasing workflow.
"$BCFTOOLS" view -r "$chr" -G -Ov "$panel" |
    awk -v report="$out/panel.case_changes.tsv" -f "$script_dir/normalize_allele_case.awk" |
    "$BCFTOOLS" norm -m -any -Ob -o "$out/panel.catalogue.bcf" -
"$BCFTOOLS" index -f "$out/panel.catalogue.bcf"

# Apply the same exact-allele complement to the four already matched inputs.
for dataset in reference assembly plain panel_scaffold; do
    "$BCFTOOLS" isec -c none -C -w1 -Ob -o "$out/$dataset.bcf" \
        "$unit/ALL/$dataset.bcf" "$out/panel.catalogue.bcf"
    "$BCFTOOLS" index -f "$out/$dataset.bcf"
    "$BCFTOOLS" query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$out/$dataset.bcf" > "$out/$dataset.keys.tsv"
    cmp "$out/reference.keys.tsv" "$out/$dataset.keys.tsv"
done

n_all=$("$BCFTOOLS" index -n "$unit/ALL/reference.bcf")
n_out=$("$BCFTOOLS" index -n "$out/reference.bcf")
printf 'metric\tvalue\nALL_matched_markers\t%s\nOUT_OF_PANEL_markers\t%s\nIN_catalogue_within_ALL\t%s\n' \
    "$n_all" "$n_out" "$((n_all-n_out))" > "$out/marker_counts.tsv"
if (( n_out < 2 )); then
    echo 'Fewer than two out-of-panel markers; SER/FER are NA.' > "$out/NO_ASSESSABLE_PAIRS.txt"
    touch "$out/OUT_OF_PANEL.complete"
    exit 0
fi

for method in assembly plain panel_scaffold; do
    "$WHATSHAP" compare --sample "$sample" --names "pedigree,$method" \
        --tsv-pairwise "$out/$method.pairwise.tsv" \
        --switch-error-bed "$out/$method.switches.bed" \
        --longest-block-tsv "$out/$method.longest-block.tsv" \
        "$out/reference.bcf" "$out/$method.bcf" > "$out/$method.whatshap.log" 2>&1
done

# Rates: SER=S/P, nonflip_SER=s/P, FER_per_variant=F/N.
awk -f "$script_dir/summarize_pairwise.awk" "$out/"*.pairwise.tsv > "$out/SER_FER.tsv"
touch "$out/OUT_OF_PANEL.complete"
echo "Completed: $out/SER_FER.tsv"
