# Normalize only sequence bases in REF/ALT. Do not change GT or symbolic IDs.
# bcftools view ... -Ov input.bcf | awk -f normalize_allele_case.awk | bcftools view -Ob ... -
BEGIN { FS=OFS="\t" }
function allele_case(a,    i,ch,inside,out) {
    if (a ~ /^[ACGTNacgtn.]+$/) return toupper(a)
    # Symbolic identifiers are case-sensitive: leave <INS:ME:Alu>, etc. intact.
    if (a ~ /^</) return a
    # For breakends, uppercase local sequence but preserve remote contig names.
    if (a ~ /[\[\]]/) {
        out="";inside=0
        for (i=1;i<=length(a);i++) {
            ch=substr(a,i,1)
            if (ch=="[" || ch=="]") {inside=!inside;out=out ch}
            else out=out (inside ? ch : toupper(ch))
        }
        return out
    }
    return a
}
/^#/ {print;next}
{
    n_records++
    old_ref=$4;old_alt=$5
    $4=allele_case($4)
    n_alt=split($5,alts,",");new_alt=""
    for (i=1;i<=n_alt;i++) new_alt=new_alt (i>1 ? "," : "") allele_case(alts[i])
    $5=new_alt
    n_ref_changed+=($4!=old_ref);n_alt_changed+=($5!=old_alt)
    print
}
END {
    if (report!="") {
        print "metric","value" > report
        print "records",n_records+0 > report
        print "REF_case_changed",n_ref_changed+0 > report
        print "ALT_case_changed",n_alt_changed+0 > report
    }
}
