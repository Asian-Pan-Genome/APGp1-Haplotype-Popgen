#!/usr/bin/env bash
set -euo pipefail
scan=${1:-unfolded}
base="CHA.autosomes.beta1.std.${scan}"
# Require all 22 chromosome outputs before writing the genome-wide table.
for i in {1..22}; do
    test -s "$scan/CHA.chr${i}.beta1.txt" || { echo "Missing chr${i} output" >&2; exit 1; }
done
{
    printf 'CHROM\tPOS\tBeta1\tBeta1_std\n'
    for i in {1..22}; do
        awk -v chr="chr${i}" 'BEGIN{OFS="\t"} NR>1 {print chr,$1,$2,$3}' \
            "$scan/CHA.chr${i}.beta1.txt"
    done
} > "$base.tsv"
# Use the original nearest-rank percentile convention, retaining ties.
# Fail rather than silently include undefined scores in the ranking.
awk 'NR>1 && $4 !~ /^[-+]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][-+]?[0-9]+)?$/ {bad++} END{if (bad) {print "Non-numeric standardized scores: " bad > "/dev/stderr"; exit 1} if(NR<2) exit 1}' "$base.tsv"
for pct in 1 5; do
    cutoff=$(awk 'NR>1 {print $4}' "$base.tsv" | LC_ALL=C sort -g | \
        awk -v q="$((100-pct))" '{a[NR]=$1} END {print a[int((NR*q+99)/100)]}')
    echo "Genome-wide top ${pct}% threshold: $cutoff"
    awk -v p="$cutoff" 'NR==1 || $4>=p' "$base.tsv" > "$base.top${pct}pct.tsv"
    awk 'BEGIN{OFS="\t"} NR>1 {print $1,$2-1,$2,$3,$4}' "$base.top${pct}pct.tsv" > "$base.top${pct}pct.bed"
done
