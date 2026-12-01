#!/usr/bin/env bash
set -euo pipefail
: "${BAM_ROOT:?Set BAM_ROOT to the directory containing HiFi2CHM13 and ONT2CHM13}"
manifest=${1:-samples.tsv}
outdir=${2:-bam}
region=chr14:67735000-67793500
mkdir -p "$outdir"
while IFS=$'\t' read -r sample platform parent path; do
    [[ "$sample" == sample ]] && continue
    suffix=""
    if [[ "$platform" == ONT ]]; then
        suffix=".ont.${parent}"
    fi
    out="$outdir/${sample}.align.acot1_acot2${suffix}.bam"
    samtools view -b -o "$out" "$BAM_ROOT/$path" "$region"
    samtools index "$out"
done < "$manifest"
