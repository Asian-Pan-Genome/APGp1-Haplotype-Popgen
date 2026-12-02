#!/bin/bash
#SBATCH --job-name=mkmap
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --partition=cpu64
#SBATCH --cpus-per-task=2
#SBATCH --mem=8g
#SBATCH --time=01:00:00
#SBATCH --array=1-22
#SBATCH --output=/path/to/run_dolores/logs/out.mkmap.%A_%a
#SBATCH --error=/path/to/run_dolores/logs/err.mkmap.%A_%a

set -euo pipefail

PYRHO_DIR=/path/to/pyrho_maps/CHB_masked
PYRHO_TPL='CHB_chrCHR_masked.txt'
OUT_DIR=/path/to/run_dolores/ratemaps
OUT_TPL='CHB_chrCHR_relate.txt'
FAI_DIR=/path/to/T2T_Ancestral
FAI_TPL='chrCHR.mleRecon.human_anc.fa.fai'

C="${SLURM_ARRAY_TASK_ID}"
IN="${PYRHO_DIR}/${PYRHO_TPL/CHR/$C}"
OUT="${OUT_DIR}/${OUT_TPL/CHR/$C}"
FAI="${FAI_DIR}/${FAI_TPL/CHR/$C}"
mkdir -p "$OUT_DIR"

[[ -s "$IN"  ]] || { echo "MISSING: $IN"  >&2; exit 1; }
[[ -s "$FAI" ]] || { echo "MISSING: $FAI" >&2; exit 1; }
if head -1 "$IN" | grep -qiE 'COMBINED_rate|Genetic_Map'; then
    echo "ERROR: $IN already looks like Relate .map format - nothing to convert" >&2
    exit 1
fi

CHRLEN=$(cut -f2 "$FAI" | head -1)
TMPD=$(mktemp -d "${OUT_DIR}/.mkmap.${C}.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT

echo "=== chr${C} | $(date) ==="
echo "in : $IN"

# Total genetic length as the file itself reports it, for cross-checking the
# re-accumulated total below. Taken before sorting, since the file accumulates
# in row order and its largest value is therefore its last row.
ORIG_TOTAL=$(awk -F, 'NR>1 && $6+0 > m { m = $6+0 } END { printf "%.6f", m+0 }' "$IN")

# ===========================================================================
# Input is comma-separated:
#   Chromosome,Start,End,Rec.Rate,cM,cumulative.cM
#
# The rows are NOT in position order, and cumulative.cM was accumulated in row
# order, so it is not the genetic position along the chromosome and cannot be
# used. The per-interval cM column is a property of the interval alone and is
# order-independent, so the map is rebuilt by sorting on Start and summing cM.
#
# Relate wants one row per position: the rate applying from that position to
# the next, in cM/Mb, plus the cumulative genetic position there.
#   cM/Mb = Rec.Rate * 1e8      (1 Morgan = 100 cM, so 1e-8/bp -> 1 cM/Mb)
#
# Each emitted point carries the rate applying onward from it, so masked gaps
# get a filler point at rate 0 and the map is padded to the full chromosome --
# a variant past the final row has no defined genetic position, and what Relate
# does in that case is not worth finding out the hard way. Every row satisfies
#   r[i] = (rdist[i+1] - rdist[i]) / (p[i+1] - p[i]) * 1e6
# by construction. Sort is O(n log n); the pass over it is O(n), O(1) memory.
# ===========================================================================
sort -t, -k2,2n -k3,3n -S 2G -T "$TMPD" "$IN" \
| awk -v out="$OUT" -v chrlen="$CHRLEN" -v orig_total="$ORIG_TOTAL" '
function isnum(x) { return (x ~ /^[+-]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][+-]?[0-9]+)?$/) }
function emit(p, c, rt) {
    if (rt < 0) rt = 0
    if (have && c < pc) c = pc
    if (have) printf "%d %.8g %.12g\n", pp, pr, pc > out
    pp = p; pc = c; pr = rt; have = 1
}
BEGIN { FS = ","; cum = 0; print "pos COMBINED_rate Genetic_Map" > out }
{
    if (!isnum($2) || !isnum($3) || !isnum($4) || !isnum($5)) next   # header/blank
    s = $2 + 0; e = $3 + 0; r = $4 + 0; dcm = $5 + 0
    if (e <= s) next

    # Genuine overlap after sorting: keep the earlier interval for the shared
    # bases and scale this one cM down to the part it still contributes.
    if (started && s < prev_e) {
        ov++; ov_bp += ((e < prev_e) ? e : prev_e) - s
        if (e <= prev_e) next
        dcm *= (e - prev_e) / (e - s)
        s = prev_e
    }

    if (!started) {
        first_s = s
        if (s > 0) emit(0, 0, 0)
        started = 1
    } else if (s > prev_e) {
        emit(prev_e, cum, 0)                      # masked gap, zero rate
        gaps++; gap_bp += s - prev_e
    }

    emit(s, cum, r * 1e8)                         # cum is the position at s
    cum += dcm
    prev_e = e
    n++; span += e - s; wsum += r * (e - s)
}
END {
    if (!started) { print "ERROR: no numeric intervals parsed" > "/dev/stderr"; exit 1 }
    emit(prev_e, cum, 0)
    if (chrlen > prev_e) emit(chrlen, cum, 0)
    printf "%d %.8g %.12g\n", pp, pr, pc > out
    printf "intervals %d | gaps %d (%.1f kb) | overlaps clipped %d (%.1f kb)\n",
           n, gaps+0, gap_bp/1e3, ov+0, ov_bp/1e3
    printf "pyrho covers %d-%d (%.1f Mb of %.1f Mb, %.2f%%); padded to 0-%d\n",
           first_s, prev_e, span/1e6, chrlen/1e6, 100*span/chrlen, chrlen
    printf "total %.4f cM (file reports %.4f cM)\n", cum, orig_total
    printf "mean rate over covered bases %.4g per bp per gen = %.4f cM/Mb\n",
           wsum/span, (wsum/span)*1e8
}'

echo "out: $OUT"
head -4 "$OUT"
echo "rows: $(wc -l < "$OUT")"
