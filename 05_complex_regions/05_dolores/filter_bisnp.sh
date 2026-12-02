#!/bin/bash
#SBATCH --job-name=bisnp
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --partition=cpu64
#SBATCH --cpus-per-task=4
#SBATCH --mem=8g
#SBATCH --time=02:00:00
#SBATCH --array=1-22
#SBATCH --output=logs/out.bisnp.%A_%a
#SBATCH --error=logs/err.bisnp.%A_%a

set -euo pipefail

BASE=/path/to/run_dolores/data
CHR="chr${SLURM_ARRAY_TASK_ID}"
THREADS="${SLURM_CPUS_PER_TASK:-4}"
DROP_PADDED=1   # 0 keeps SNPs written in non-minimal form; Relate rejects those

LR_IN="${BASE}/LR/CHM13-APGp1-HPRCp1-HGSVCp3_MC.${CHR}.diploid.miss10p.downsamp.snvs.cha.comsamp.vcf.gz"
SR_IN="${BASE}/SR/CHM13-APGp1.${CHR}.recalibrated.ex_tc.unrelated_CHA.biallelic.addtag.filter.SNP.phased.full.downsamp.m10p.snvs.comsamp.vcf.gz"
LR_OUTDIR="${BASE}/LR/bisnp"
SR_OUTDIR="${BASE}/SR/bisnp"
TMPDIR_JOB="${BASE}/tmp/${CHR}.$$"
mkdir -p "$LR_OUTDIR" "$SR_OUTDIR" "$TMPDIR_JOB" "${BASE}/logs"
trap 'rm -rf "$TMPDIR_JOB"' EXIT

# ===========================================================================
# classify(REF,ALT): right-trim the longest common suffix, then left-trim the
# longest common prefix, each leaving >=1 base; SNP iff both remainders are a
# single base from {A,C,G,T} and differ. Same reduction htslib applies, so this
# rule and `bcftools view -v snps` cannot disagree. O(L) per record.
#   MULTI  ALT holds >=2 alleles        NONSNP  indel / MNP / symbolic / * / N
#   PAD    real SNP, padded alleles     SNP     minimal, 1bp REF and ALT
# Rows sharing a CHROM/POS are dropped wholesale (split multiallelic site).
#   TOTAL = DUP_ROWS + MULTI_ROWS + NONSNP_ROWS + PAD_ROWS + KEPT
# VCFs are position-sorted, so same-position rows arrive contiguously: the
# buffer is O(1) and the exclusion list comes out sorted, as `-T` requires.
# ===========================================================================
CLASSIFY_BODY='
function classify(ref, alt,   lr, la, s, p, rb, ab) {
    if (alt ~ /,/) return "MULTI"
    ref = toupper(ref); alt = toupper(alt)
    lr = length(ref); la = length(alt)
    s = 0
    while (s < lr-1 && s < la-1 && substr(ref, lr-s, 1) == substr(alt, la-s, 1)) s++
    lr -= s; la -= s
    p = 0
    while (p < lr-1 && p < la-1 && substr(ref, p+1, 1) == substr(alt, p+1, 1)) p++
    lr -= p; la -= p
    if (lr != 1 || la != 1) return "NONSNP"
    rb = substr(ref, p+1, 1); ab = substr(alt, p+1, 1)
    if (rb !~ /^[ACGT]$/ || ab !~ /^[ACGT]$/ || rb == ab) return "NONSNP"
    return (s == 0 && p == 0) ? "SNP" : "PAD"
}'

CLASSIFY_AWK='BEGIN { FS = "\t" }'"$CLASSIFY_BODY"'
function flush(   c) {
    if (nbuf == 0) return
    if (nbuf > 1) {
        dup_rows += nbuf; dup_sites++
        print cur_chrom "\t" cur_pos > exclfile
        nbuf = 0; return
    }
    c = classify(buf_ref[1], buf_alt[1])
    if      (c == "MULTI")  multi_rows++
    else if (c == "NONSNP") { nonsnp_rows++; print cur_chrom "\t" cur_pos > exclfile }
    else if (c == "PAD")    { pad_rows++
                              print cur_chrom "\t" cur_pos "\t" buf_ref[1] "\t" buf_alt[1] > padfile
                              if (droppad) print cur_chrom "\t" cur_pos > exclfile }
    else                    kept++
    nbuf = 0
}
{
    total++
    if ($1 != cur_chrom || $2 != cur_pos) { flush(); cur_chrom = $1; cur_pos = $2 }
    nbuf++; buf_ref[nbuf] = $3; buf_alt[nbuf] = $4
}
END {
    flush()
    printf "TOTAL=%d\nDUP_SITES=%d\nDUP_ROWS=%d\nMULTI_ROWS=%d\nNONSNP_ROWS=%d\nPAD_ROWS=%d\nEXPECT_KEPT=%d\n",
           total+0, dup_sites+0, dup_rows+0, multi_rows+0, nonsnp_rows+0, pad_rows+0,
           kept + (droppad ? 0 : pad_rows+0)
}'

VERIFY_AWK='BEGIN { FS = "\t" }'"$CLASSIFY_BODY"'
{
    n++
    if ($1 == pc && $2 == pp) dup++
    pc = $1; pp = $2
    if (length($3) > 1 || length($4) > 1) long++
    c = classify($3, $4)
    if      (c == "MULTI")  multi++
    else if (c == "NONSNP") nonsnp++
    else if (c == "PAD")    pad++
}
END {
    printf "OUT_N=%d\nOUT_DUP=%d\nOUT_MULTI=%d\nOUT_NONSNP=%d\nOUT_PAD=%d\nOUT_LONG=%d\n",
           n+0, dup+0, multi+0, nonsnp+0, pad+0, long+0
}'

check() {  # check <label> <observed> <expected>
    if [[ "$2" -eq "$3" ]]; then
        printf '  [ OK ] %-45s %10d\n' "$1" "$2"
    else
        printf '  [FAIL] %-45s %10d  (expected %d)\n' "$1" "$2" "$3"
        FAIL=1
    fi
}

filter_one() {
    local in="$1" outdir="$2" tag="$3"
    local base out excl padlog stats vstats bcf_nonsnp n_miss

    base="$(basename "$in" .vcf.gz)"
    out="${outdir}/${base}.bisnp.vcf.gz"
    excl="${outdir}/${base}.excluded_positions.tsv"
    padlog="${outdir}/${base}.padded_snps.tsv"
    stats="${TMPDIR_JOB}/${base}.stats"
    vstats="${TMPDIR_JOB}/${base}.vstats"

    echo
    echo "=== ${CHR} | ${tag} ==="
    echo "input : $in"

    # pass 1 - classify; emit the exclusion list and the padded-record log
    : > "$excl"; : > "$padlog"
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$in" \
        | awk -v exclfile="$excl" -v padfile="$padlog" -v droppad="$DROP_PADDED" \
              "$CLASSIFY_AWK" > "$stats"
    # shellcheck disable=SC1090
    source "$stats"

    # pass 2 - subtract those positions; type filter as a backstop
    if [[ -s "$excl" ]]; then bcftools view -T "^${excl}" -Ou "$in"
    else                      bcftools view -Ou "$in"
    fi | bcftools view -m2 -M2 -v snps --threads "$THREADS" -Oz -o "$out"
    bcftools index -f -t "$out"

    # pass 3 - re-derive every predicate on the output, from scratch
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$out" | awk "$VERIFY_AWK" > "$vstats"
    # shellcheck disable=SC1090
    source "$vstats"

    # pass 4 - second opinion from htslib's own type classifier, plus missingness
    bcf_nonsnp=$(bcftools view -H -v indels,mnps,other "$out" | wc -l)
    n_miss=$(bcftools view -H -i 'F_MISSING>0' "$out" | wc -l)

    printf 'input rows                                   : %10d\n' "$TOTAL"
    printf '  removed: multiallelic, split across rows    : %10d  (at %d positions)\n' "$DUP_ROWS" "$DUP_SITES"
    printf '  removed: multiallelic, single row           : %10d\n' "$MULTI_ROWS"
    printf '  removed: non-SNP (indel/MNP/symbolic/*/N)   : %10d\n' "$NONSNP_ROWS"
    printf '  %s: SNP in non-minimal (padded) form  : %10d\n' \
           "$( [[ $DROP_PADDED -eq 1 ]] && echo 'removed' || echo 'KEPT   ' )" "$PAD_ROWS"
    printf '  kept   : biallelic SNPs                     : %10d\n' "$EXPECT_KEPT"
    printf 'output rows                                  : %10d\n' "$OUT_N"

    FAIL=0
    check "output rows == expected kept"           "$OUT_N"      "$EXPECT_KEPT"
    check "rows at a repeated position in output"  "$OUT_DUP"    0
    check "rows with >1 ALT in output"             "$OUT_MULTI"  0
    check "non-SNP rows in output (trimmed rule)"  "$OUT_NONSNP" 0
    check "non-SNP rows in output (bcftools -v)"   "$bcf_nonsnp" 0
    if [[ "$DROP_PADDED" -eq 1 ]]; then
        check "REF and ALT both 1bp (Relate needs)" "$OUT_LONG"  0
        check "padded SNPs in output"               "$OUT_PAD"   0
    else
        printf '  [WARN] %-45s %10d  Relate will reject these\n' "records with REF or ALT >1bp" "$OUT_LONG"
    fi
    if [[ "$n_miss" -eq 0 ]]; then
        printf '  [ OK ] %-45s %10d\n' "sites with missing genotypes" 0
    else
        printf '  [WARN] %-45s %10d  .haps cannot encode these\n' "sites with missing genotypes" "$n_miss"
    fi

    if [[ "$FAIL" -ne 0 ]]; then
        echo "ERROR: verification failed for $out" >&2
        return 1
    fi
    echo "excluded positions : $excl"
    echo "padded SNP records : $padlog"
    echo "output             : $out"
}

filter_one "$LR_IN" "$LR_OUTDIR" "LR"
filter_one "$SR_IN" "$SR_OUTDIR" "SR"

echo
echo "[$(date +%T)] ${CHR} done"
