#!/usr/bin/env bash
# Usage: bash 01.compare_assembly_phase.sh chr22 SAMPLE_OR_LIST [OUTPUT_ROOT]
set -euo pipefail
export LC_ALL=C
chr=${1:?chromosome required}
selection=${2:?sample ID or list required}
root=${3:-results_assembly_scaffold_serfer_v1}
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "${CONFIG:-$script_dir/config.sh}"
bash "$script_dir/00.prepare_chromosome_inputs.sh" "$chr" "$root"
p=$root/prepared/$chr
if [[ -f "$selection" ]]; then
    mapfile -t samples < <(awk 'NF && $1 !~ /^#/ {sub(/\r$/,""); print $1}' "$selection")
else
    samples=("$selection")
fi
run_one() (
    set -euo pipefail
    sample=$1
    out=$root/assembly/$chr/$sample
    mkdir -p "$out/input"
    exec > >(tee "$out/run.log") 2>&1
    "$WHATSHAP" --version
    printf 'reference_mode\tassembly\nchromosome\t%s\nsample\t%s\nworkflow_version\t1.0.0\nmissing_ps\t%s\n' \
        "$chr" "$sample" "$MISSING_PS" > "$out/run_info.tsv"
    "$BCFTOOLS" view -s "$sample" -Ob -o "$out/input/reference.single.bcf" "$p/reference.non_scaffold.bcf"
    "$BCFTOOLS" view -s "$sample" -Ob -o "$out/input/statistical.single.bcf" "$p/statistical.clean.bcf"
    for label in reference statistical; do
        "$PYTHON" "$script_dir/prepare_assembly_inputs.py" calls --input "$out/input/$label.single.bcf" \
            --report "$out/input/$label.call_qc.tsv" --missing-ps "$MISSING_PS"
        "$BCFTOOLS" view -i 'GT="0|1" || GT="1|0"' -Ob -o "$out/input/$label.het.bcf" "$out/input/$label.single.bcf"
        "$BCFTOOLS" index -f "$out/input/$label.het.bcf"
    done
    "$BCFTOOLS" isec -c none -n=2 -p "$out/input/isec" -Ob "$out/input/reference.het.bcf" "$out/input/statistical.het.bcf"
    for scope in ALL_NON_SCAFFOLD OUT_OF_PANEL IN_PANEL_NON_SCAFFOLD; do
        g=$out/$scope
        mkdir -p "$g"
        for label in reference statistical; do
            number=0000
            [[ "$label" != statistical ]] || number=0001
            input=$out/input/isec/$number.bcf
            if [[ "$scope" == ALL_NON_SCAFFOLD ]]; then
                "$BCFTOOLS" view -Ob -o "$g/$label.bcf" "$input"
            else
                n=1
                [[ "$scope" != IN_PANEL_NON_SCAFFOLD ]] || n=2
                "$BCFTOOLS" isec -c none -n="$n" -w1 -Ob -o "$g/$label.bcf" "$input" "$p/panel.sites.bcf"
            fi
            "$BCFTOOLS" index -f "$g/$label.bcf"
            "$BCFTOOLS" query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$g/$label.bcf" > "$g/$label.keys.tsv"
        done
        cmp "$g/reference.keys.tsv" "$g/statistical.keys.tsv"
        n=$("$BCFTOOLS" index -n "$g/reference.bcf")
        printf 'metric\tvalue\nmatched_input_markers\t%s\n' "$n" > "$g/marker_counts.tsv"
        if (( n < 2 )); then
            echo "Fewer than two markers: no covered phase block; rates are NA." > "$g/NO_ASSESSABLE_PAIRS.txt"
            continue
        fi
        "$WHATSHAP" compare --sample "$sample" --names assembly,statistical \
            --tsv-pairwise "$g/statistical.pairwise.tsv" \
            --switch-error-bed "$g/statistical.switches.bed" \
            --longest-block-tsv "$g/statistical.longest-block.tsv" \
            "$g/reference.bcf" "$g/statistical.bcf" > "$g/statistical.whatshap.log" 2>&1
    done
    touch "$out/SER_FER.complete"
    echo "Completed: $out"
)
for sample in "${samples[@]}"; do
    run_one "$sample"
done
