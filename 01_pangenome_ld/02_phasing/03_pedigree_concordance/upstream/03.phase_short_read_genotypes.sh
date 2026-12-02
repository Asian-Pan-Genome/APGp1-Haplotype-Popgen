#!/usr/bin/env bash
set -euo pipefail

# Usage: bash 03.phase_short_read_genotypes.sh chr1 [all|prepare|plain|ref|scaffold] /path/to/160.sample.child-01.list
chr=${1:?Usage: bash $0 chr1 [all|prepare|plain|ref|scaffold] /path/to/160.sample.child-01.list}
mode=${2:-all}
samples_in=${3:-160.sample.child-01.list}
threads=${THREADS:-16}

root=${OUT_ROOT:?Set OUT_ROOT to a new SR 160-person output directory}
out=${root}/${chr}
gatk=${SMALL_VCF:?Set SMALL_VCF to the 160-person-compatible GATK VCF}
sv=${SV_VCF:?Set SV_VCF to the input PanGenie SV VCF}
panel=${PANEL_CATALOGUE:?Set PANEL_CATALOGUE to the CHM13-native 1KGP panel}
map=${MAP:?Set MAP to the CHM13 chromosome map}
shapeit=${PHASE_COMMON:-phase_common_static}

mkdir -p "$out"
samples=${out}/160.sample.child-01.list
base=CHM13-APGp1.${chr}.recalibrated.addtag.filter.ex_tc.all
small=${out}/${chr}.gatk.160.subset.vcf.gz
sv_sub=${out}/${chr}.pangenie.SVs.160.subset.vcf.gz
merged=${out}/${base}.vcf.gz
plain=${out}/${base}.plain.phased.bcf
ref=${out}/${base}.1kgp.phased.bcf
full=${out}/${base}.1kgp.scaffold.phased.bcf

log() { printf '[%s] %s\n' "$(date '+%F %T')" "$*" >&2; }
prepare() {
    local samples_tmp
    samples_tmp=$(mktemp "${out}/.samples.XXXXXX")
    awk 'NF {gsub(/\r/,"",$1); print $1}' "$samples_in" > "$samples_tmp"
    mv -f "$samples_tmp" "$samples"
    log '1/4: Subsetting GATK SNP/indel genotypes (160 samples)'
    bcftools view -S "$samples" -Ou "$gatk" | \
        bcftools view -c 1:nonmajor -Oz -o "$small" --threads "$threads"
    bcftools index -f -t "$small"

    log '2/4: Subsetting PanGenie SV genotypes (160 samples)'
    bcftools view -S "$samples" -Ou "$sv" | \
        bcftools view -c 1:nonmajor -Oz -o "$sv_sub" --threads "$threads"
    bcftools index -f -t "$sv_sub"

    log '3/4: Concatenating and sorting (retaining distinct INFO/FORMAT fields)'
    # Sort the combined SNP, indel and SV records by genomic coordinate.
    bcftools concat -a -Ou "$small" "$sv_sub" | \
        bcftools sort -m 4G -T "${out}/sort.XXXXXX" -Oz -o "$merged"
    bcftools index -f -t "$merged"
    log "Merged: $(bcftools index -n "$merged") variants; 160 samples"
}

phase_plain() {
    log '4A: Phasing without reference/scaffold'
    "$shapeit" --input "$merged" --output "$plain" \
        --map "$map" --region "$chr" --thread "$threads" \
        --log "${out}/${base}.plain.log"
    bcftools index -f "$plain"
}

phase_ref() {
    log '4B: 1KGP reference-assisted phasing (shared variants only)'
    "$shapeit" --input "$merged" --reference "$panel" --output "$ref" \
        --map "$map" --region "$chr" --thread "$threads" \
        --log "${out}/${base}.1kgp.log"
    bcftools index -f "$ref"
}

phase_scaffold() {
    log '4C: Phasing the complete merged callset using 1KGP-based scaffold'
    "$shapeit" --input "$merged" --scaffold "$ref" --output "$full" \
        --map "$map" --region "$chr" --thread "$threads" \
        --log "${out}/${base}.1kgp.scaffold.log"
    bcftools index -f "$full"
}

case "$mode" in
    prepare)  prepare ;;
    plain)    phase_plain ;;
    ref)      phase_ref ;;
    scaffold) phase_scaffold ;;
    all)      prepare; phase_plain; phase_ref; phase_scaffold ;;
    *) echo "ERROR: invalid mode '$mode' (choose all, prepare, plain, ref, scaffold)" >&2; exit 2 ;;
esac
log "Finished mode=$mode chr=$chr"
