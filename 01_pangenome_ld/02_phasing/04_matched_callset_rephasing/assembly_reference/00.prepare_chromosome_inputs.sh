#!/usr/bin/env bash
# Cohort-wide preparation once per chromosome.
set -euo pipefail
export LC_ALL=C
chr=${1:?Use chr1..chr22}
root=${2:-results_assembly_scaffold_serfer_v1}
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "${CONFIG:-$script_dir/config.sh}"
mkdir -p "$root/prepared"
p=$root/prepared/$chr
mkdir -p "$p"
"$PYTHON" "$script_dir/prepare_assembly_inputs.py" manifest --chrom "$chr" \
    --missing-ps "$MISSING_PS" --files "$REFERENCE" "$ESTIMATE" "$SCAFFOLD" "$PANEL" \
    --output "$p/source_manifest.json"
index_bcf() { "$BCFTOOLS" index -f "$1"; }
for label in reference statistical; do
    file=$REFERENCE
    [[ "$label" != statistical ]] || file=$ESTIMATE
    "$BCFTOOLS" view -r "$chr" -m2 -M2 -Ov "$file" |
        awk -v report="$p/$label.case_changes.tsv" -f "$script_dir/normalize_allele_case.awk" |
        "$BCFTOOLS" view --threads "$THREADS" -Ob -o "$p/$label.raw.bcf" -
    index_bcf "$p/$label.raw.bcf"
    "$BCFTOOLS" query -f '%CHROM\t%POS\n' "$p/$label.raw.bcf" |
        awk 'BEGIN{OFS="\t"} $1==c && $2==p {if(!reported) print $1,$2;reported=1;next} {c=$1;p=$2;reported=0}' \
        > "$p/$label.duplicate_positions.tsv"
done
cat "$p/reference.duplicate_positions.tsv" "$p/statistical.duplicate_positions.tsv" |
    sort -k1,1 -k2,2n -u > "$p/excluded_positions.tsv"
for label in reference statistical; do
    args=()
    [[ ! -s "$p/excluded_positions.tsv" ]] || args=(--targets-overlap 0 -T "^$p/excluded_positions.tsv")
    "$BCFTOOLS" view "${args[@]}" --threads "$THREADS" -Ob -o "$p/$label.clean.bcf" "$p/$label.raw.bcf"
    index_bcf "$p/$label.clean.bcf"
done
# Membership only: every actual scaffold allele stays fixed, even with missing GT.
for label in scaffold panel; do
    file=$SCAFFOLD
    [[ "$label" != panel ]] || file=$PANEL
    "$PYTHON" "$script_dir/prepare_assembly_inputs.py" sites --input "$file" --chrom "$chr" \
        --output "$p/$label.sites.bcf" --report "$p/$label.membership.json"
    index_bcf "$p/$label.sites.bcf"
done
# Exclude every scaffold allele, including alleles absent from the panel.
"$BCFTOOLS" isec -c none -n=1 -w1 -Ob -o "$p/scaffold_not_in_panel.bcf" \
    "$p/scaffold.sites.bcf" "$p/panel.sites.bcf"
index_bcf "$p/scaffold_not_in_panel.bcf"
"$BCFTOOLS" query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$p/scaffold_not_in_panel.bcf" > "$p/scaffold_not_in_panel.keys.tsv"
"$BCFTOOLS" isec -c none -n=1 -w1 -Ob -o "$p/reference.non_scaffold.bcf" \
    "$p/reference.clean.bcf" "$p/scaffold.sites.bcf"
index_bcf "$p/reference.non_scaffold.bcf"
printf 'metric\tvalue\nexcluded_duplicate_POS\t%s\nactual_scaffold_alleles_outside_panel\t%s\nreference_non_scaffold_records\t%s\n' \
    "$(wc -l < "$p/excluded_positions.tsv")" \
    "$("$BCFTOOLS" index -n "$p/scaffold_not_in_panel.bcf")" \
    "$("$BCFTOOLS" index -n "$p/reference.non_scaffold.bcf")" > "$p/summary.tsv"
touch "$p/PREPARE.complete"
echo "Prepared: $p"
