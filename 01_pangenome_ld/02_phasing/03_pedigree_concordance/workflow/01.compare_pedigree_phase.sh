#!/usr/bin/env bash
# Match genotypes with BCFtools and count phase switches/flips with WhatsHap.
# Usage: bash 01.compare_pedigree_phase.sh chr22 SAMPLE [output_root] [strict|joint]
set -euo pipefail

date

export LC_ALL=C
chr=${1:?chromosome required}
sample=${2:?sample required}
root=${3:-results_bcftools}
mode=${4:-strict}
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)

source "${CONFIG:-${script_dir}/config.sh}"
# Find the listed father and mother for this proband.
if ! parents=$(awk -v s="$sample" '{sub(/\r$/,"")} NF && $1==s {print $2,$3;n++} END{if(n!=1) exit 1}' "$PEDIGREE"); then
    printf 'ERROR: child %s does not have exactly one row in pedigree %s; both strict and joint require a listed trio.\n' "$sample" "$PEDIGREE" >&2
    exit 1
fi
read -r father mother <<< "$parents"
out=${root}/${mode}/${chr}/${sample}
mkdir -p "$out/input"
out=$(cd "$out" && pwd)
exec > >(tee "$out/run.log") 2>&1
"$BCFTOOLS" --version
"$WHATSHAP" --version
printf 'reference_mode\t%s\nchromosome\t%s\nsample\t%s\nworkflow_version\t2.1\n' "$mode" "$chr" "$sample" > "$out/run_info.tsv"
index_bcf() { "$BCFTOOLS" index -f "$1"; }
# Check duplicate POS BEFORE a GT filter or isec could choose/hide a copy.
collision_positions() {
    "$BCFTOOLS" query -f '%CHROM\t%POS\n' "$1" |
        awk 'BEGIN{OFS="\t"} $1==c && $2==p {if (!reported) print $1,$2; reported=1; next}
             {c=$1;p=$2;reported=0}' > "$2"
}
# Subset first; evaluate sample-index expressions in a SEPARATE invocation.
"$BCFTOOLS" view -r "$chr" -s "$sample,$father,$mother" -m2 -M2 \
    -Ov "$RAW" |
    awk -v report="$out/input/raw.case_changes.tsv" -f "$script_dir/normalize_allele_case.awk" |
    "$BCFTOOLS" view -Ob -o "$out/input/raw.trio.bcf" -
index_bcf "$out/input/raw.trio.bcf"
collision_positions "$out/input/raw.trio.bcf" "$out/input/raw.duplicate_positions.tsv"
child_het='(GT[0]="0/1" || GT[0]="1/0" || GT[0]="0|1" || GT[0]="1|0")'
if [[ "$mode" == strict ]]; then
    informative='((GT[1]="RR" && (GT[2]="RA" || GT[2]="AA")) ||
                  (GT[1]="AA" && (GT[2]="RA" || GT[2]="RR")) ||
                  (GT[2]="RR" && (GT[1]="RA" || GT[1]="AA")) ||
                  (GT[2]="AA" && (GT[1]="RA" || GT[1]="RR")))'
    raw_expression="${child_het} && ${informative}"
else
    raw_expression=$child_het
fi
"$BCFTOOLS" view -i "$raw_expression" -Ou "$out/input/raw.trio.bcf" |
    "$BCFTOOLS" view -s "$sample" -Ob -o "$out/input/raw.eligible.bcf" -
index_bcf "$out/input/raw.eligible.bcf"
# Exact diploid phased heterozygotes, including SNPs, indels and SVs together.
names=(trio assembly plain panel_scaffold panel_only)
files=("$TRIO" "$ASSEMBLY" "$PLAIN" "$PANEL_SCAFFOLD" "$PANEL_ONLY")
printf 'source\tn_biallelic_records\tn_phased_hets\tn_duplicate_positions\n' > "$out/input_counts.tsv"
for i in "${!names[@]}"; do
    name=${names[$i]}
    "$BCFTOOLS" view -r "$chr" -s "$sample" -m2 -M2 -Ov "${files[$i]}" |
        awk -v report="$out/input/${name}.case_changes.tsv" -f "$script_dir/normalize_allele_case.awk" |
        "$BCFTOOLS" view -Ob -o "$out/input/${name}.single.bcf" -
    index_bcf "$out/input/${name}.single.bcf"
    collision_positions "$out/input/${name}.single.bcf" "$out/input/${name}.duplicate_positions.tsv"
    "$BCFTOOLS" view -i 'GT="0|1" || GT="1|0"' -Ob -o "$out/input/${name}.het.bcf" "$out/input/${name}.single.bcf"
    index_bcf "$out/input/${name}.het.bcf"
    printf '%s\t%s\t%s\t%s\n' "$name" \
        "$("$BCFTOOLS" index -n "$out/input/${name}.single.bcf")" \
        "$("$BCFTOOLS" index -n "$out/input/${name}.het.bcf")" \
        "$(wc -l < "$out/input/${name}.duplicate_positions.tsv")" >> "$out/input_counts.tsv"
done
# Keep the EXISTING trio phase, only at ORIGINAL-GT-eligible exact alleles.
"$BCFTOOLS" isec -c none -n=2 -w1 -Ob -o "$out/input/reference.bcf" \
    "$out/input/trio.het.bcf" "$out/input/raw.eligible.bcf"
index_bcf "$out/input/reference.bcf"
for group in ALL IN_PANEL; do
    mkdir -p "$out/$group"
    g=$out/$group
    methods=(assembly plain panel_scaffold)
    [[ "$group" != IN_PANEL ]] || methods+=(panel_only)
    source_files=("$out/input/reference.bcf")
    duplicate_files=("$out/input/raw.duplicate_positions.tsv" "$out/input/trio.duplicate_positions.tsv")
    for method in "${methods[@]}"; do
        source_files+=("$out/input/${method}.het.bcf")
        duplicate_files+=("$out/input/${method}.duplicate_positions.tsv")
    done
    "$BCFTOOLS" isec -c none -n="${#source_files[@]}" -p "$g/isec" -Ob "${source_files[@]}"
    cat "${duplicate_files[@]}" | sort -k1,1 -k2,2n -u > "$g/excluded_positions.tsv"
    labels=(reference "${methods[@]}")
    for i in "${!labels[@]}"; do
        printf -v number '%04d' "$i"
        src=$g/isec/${number}.bcf
        if [[ -s "$g/excluded_positions.tsv" ]]; then
            "$BCFTOOLS" view --targets-overlap 0 -T "^$g/excluded_positions.tsv" \
                -Ob -o "$g/${labels[$i]}.bcf" "$src"
        else
            "$BCFTOOLS" view -Ob -o "$g/${labels[$i]}.bcf" "$src"
        fi
        index_bcf "$g/${labels[$i]}.bcf"
        "$BCFTOOLS" query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$g/${labels[$i]}.bcf" > "$g/${labels[$i]}.keys.tsv"
        cmp "$g/reference.keys.tsv" "$g/${labels[$i]}.keys.tsv"
    done
    n=$("$BCFTOOLS" index -n "$g/reference.bcf")
    before=$("$BCFTOOLS" index -n "$g/isec/0000.bcf")
    printf 'metric\tvalue\ncommon_before_duplicate_filter\t%s\ncommon_after_duplicate_filter\t%s\nexcluded_common_records\t%s\n' \
        "$before" "$n" "$((before-n))" > "$g/marker_counts.tsv"
    if (( n<2 )); then
        echo 'No assessable marker pair; rates are NA.' > "$g/NO_ASSESSABLE_PAIRS.txt"
        continue
    fi
    for method in "${methods[@]}"; do
        "$WHATSHAP" compare --sample "$sample" --names "pedigree,$method" \
            --tsv-pairwise "$g/${method}.pairwise.tsv" \
            --switch-error-bed "$g/${method}.switches.bed" \
            --longest-block-tsv "$g/${method}.longest-block.tsv" \
            "$g/reference.bcf" "$g/${method}.bcf" > "$g/${method}.whatshap.log" 2>&1
    done
done
touch "$out/SER_FER.complete"
echo "Completed bcftools + WhatsHap: $out"
date
