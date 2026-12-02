# awk -f summarize_pairwise.awk files... > summary.tsv
# Reads WhatsHap counts only; never recomputes phasing errors from GTs.
BEGIN {
    FS=OFS="\t"
    print "sample","scope","method","N_variants","P_pairs","S_switches","nonflip_switches","F_flips","H_hamming","SER","FER_per_variant","nonflip_SER","switchflip_event_rate","Hamming_rate","n_chromosomes"
}
function div(a,b) { return b ? sprintf("%.12g",a/b) : "NA" }
FNR==1 {
    delete h
    for(i=1;i<=NF;i++) {name=$i;sub(/^#/,"",name);sub(/\r$/,"",name);h[name]=i}
    if(!("sample" in h) || !("all_switchflips" in h)) {print "Not a pairwise TSV: "FILENAME > "/dev/stderr";bad=1;exit 1}
    npath=split(FILENAME,path,"/");scope=path[npath-1]
    next
}
{
    split($(h["all_switchflips"]),sf,"/")
    sample=$(h["sample"]);method=$(h["dataset_name1"]);chrom=$(h["chromosome"])
    key=sample SUBSEP scope SUBSEP method
    if(seen[key SUBSEP chrom]++) {print "Repeated sample/method/chromosome: "FILENAME > "/dev/stderr";bad=1;exit 1}
    s=$(h["all_switches"])+0
    if(s!=sf[1]+2*sf[2]) {print "Invalid S=s+2F: "FILENAME > "/dev/stderr";bad=1;exit 1}
    N[key]+=$(h["covered_variants"]);P[key]+=$(h["all_assessed_pairs"]);S[key]+=s
    A[key]+=sf[1];F[key]+=sf[2];H[key]+=$(h["blockwise_hamming"]);C[key]++
}
END {
    if(!bad) for(key in N) {
        split(key,k,SUBSEP)
        print k[1],k[2],k[3],N[key],P[key],S[key],A[key],F[key],H[key],div(S[key],P[key]),div(F[key],N[key]),div(A[key],P[key]),div(A[key]+F[key],P[key]),div(H[key],N[key]),C[key]
    }
}
