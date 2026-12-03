#!/usr/bin/env python3
import argparse,gzip,os,subprocess,tempfile
from collections import defaultdict

HEADER=("SAMPLE\tSET\tSITE\tCHROM\tPOS\tREF\tALT\tPGT\tPDOSE\tAC\tAN\tMAC\tMAF\tPRIMARY\t"
        "FINAL_STATUS\tDV_STATUS\tDV_GT\tDV_GQ\tDV_DP\tBAM_DP\tBAM_REF\tBAM_ALT\tBAM_VAF\n")

def op(p,m="rt"): return gzip.open(p,m) if p.endswith(".gz") else open(p,m)
def num(x):
    try: return None if x in ("",".") else float(x)
    except: return None
def gtdose(gt):
    if gt in ("",".","./.",".|."): return None
    a=gt.replace("|","/").split("/")
    if len(a)!=2 or "." in a: return None
    try: a=[int(x) for x in a]
    except: return None
    if any(x not in (0,1) for x in a): return None
    return sum(a)

def pile_counts(s,ref):
    counts=defaultdict(int); refmatch=0; i=0
    while i<len(s):
        c=s[i]
        if c=="^": i+=2
        elif c=="$": i+=1
        elif c in "+-":
            i+=1; j=i
            while j<len(s) and s[j].isdigit(): j+=1
            if j==i: continue
            n=int(s[i:j]); i=j+n
        elif c in ".,": refmatch+=1; i+=1
        elif c.upper() in "ACGTN": counts[c.upper()]+=1; i+=1
        else: i+=1
    refn=refmatch+counts.get(ref.upper(),0)
    usable=refmatch+sum(counts.values())
    return usable,refn,counts

ap=argparse.ArgumentParser()
ap.add_argument("--sample",required=True)
ap.add_argument("--targets",action="append",default=[])
ap.add_argument("--dv",required=True)
ap.add_argument("--bam",required=True)
ap.add_argument("--ref",required=True)
ap.add_argument("--out",required=True)
ap.add_argument("--min-gq",type=float,default=20)
ap.add_argument("--min-dp",type=int,default=8)
ap.add_argument("--min-mapq",type=int,default=20)
ap.add_argument("--min-bq",type=int,default=20)
ap.add_argument("--min-alt-reads",type=int,default=3)
ap.add_argument("--min-alt-frac",type=float,default=0.20)
a=ap.parse_args()

targets=[]; bykey=defaultdict(list)
for p in a.targets:
    if not os.path.exists(p): continue
    with op(p) as f:
        hdr=f.readline().rstrip().split("\t"); idx={x:i for i,x in enumerate(hdr)}
        for line in f:
            z=line.rstrip().split("\t"); r={k:z[i] for k,i in idx.items()}
            r["POS"]=int(r["POS"]); r["PDOSE"]=int(r["PDOSE"])
            targets.append(r); bykey[(r["CHROM"],r["POS"],r["REF"],r["ALT"])].append(r)

os.makedirs(os.path.dirname(os.path.abspath(a.out)),exist_ok=True)
if not targets:
    with op(a.out,"wt") as o:o.write(HEADER)
    raise SystemExit

positions=sorted({(r["CHROM"],r["POS"]) for r in targets},key=lambda x:(x[0],x[1]))

with tempfile.TemporaryDirectory(prefix="lrval.") as td:
    bed=os.path.join(td,"targets.bed")
    with open(bed,"w") as b:
        for c,p in positions:b.write(f"{c}\t{p-1}\t{p}\n")

    fmt=r"%CHROM\t%POS\t%REF\t%ALT\t%FILTER[\t%GT\t%GQ\t%DP]\n"
    p1=subprocess.Popen(["bcftools","view","-R",bed,"-Ou",a.dv],stdout=subprocess.PIPE)
    p2=subprocess.Popen(["bcftools","query","-f",fmt],stdin=p1.stdout,stdout=subprocess.PIPE,text=True)
    p1.stdout.close()
    exact=defaultdict(list); posseen=set()
    for line in p2.stdout:
        f=line.rstrip().split("\t")
        if len(f)!=8: raise SystemExit("Expected one DeepVariant sample and 8 query fields")
        c,p,ref,alt,flt,gt,gq,dp=f[:8]; p=int(p)
        posseen.add((c,p)); exact[(c,p,ref,alt)].append((flt,gt,num(gq),num(dp)))
    p2.stdout.close(); rc2=p2.wait(); rc1=p1.wait()
    if rc1 or rc2: raise SystemExit("bcftools DeepVariant target query failed")

    state={}; unresolved=set()
    for key,rows in bykey.items():
        pdose=rows[0]["PDOSE"]; best=None; rank=-1
        for flt,gt,gq,dp in exact.get(key,[]):
            d=gtdose(gt); good=(gq is not None and dp is not None and gq>=a.min_gq and dp>=a.min_dp)
            if flt=="PASS" and good and d is not None and d>0:
                st="DV_EXACT_GT" if d==pdose else "DV_ALT_GT_DISCORDANT"; rk=5 if st=="DV_EXACT_GT" else 4
            elif flt in ("PASS","RefCall") and good and d==0:
                st="DV_CONFIDENT_REF"; rk=3
            else:
                st="DV_LOWCONF"; rk=1
            if rk>rank: best=(st,gt,gq,dp); rank=rk
        if best and best[0] in ("DV_EXACT_GT","DV_ALT_GT_DISCORDANT","DV_CONFIDENT_REF"):
            state[key]=(best[0],best[0],best[1],best[2],best[3])
        else:
            dvst=best[0] if best else ("DV_OTHER_ALLELE" if (key[0],key[1]) in posseen else "DV_MISSING")
            gt=best[1] if best else "."; gq=best[2] if best else None; dp=best[3] if best else None
            state[key]=(None,dvst,gt,gq,dp); unresolved.add((key[0],key[1]))

    pile={}
    if unresolved:
        ub=os.path.join(td,"unresolved.bed")
        with open(ub,"w") as b:
            for c,p in sorted(unresolved,key=lambda x:(x[0],x[1])): b.write(f"{c}\t{p-1}\t{p}\n")
        cmd=["samtools","mpileup","-f",a.ref,"-q",str(a.min_mapq),"-Q",str(a.min_bq),"-d","100000","-l",ub,a.bam]
        pr=subprocess.Popen(cmd,stdout=subprocess.PIPE,text=True)
        for line in pr.stdout:
            f=line.rstrip().split("\t")
            if len(f)<5: continue
            c,p,rb,bases=f[0],int(f[1]),f[2],f[4]
            pile[(c,p)]=pile_counts(bases,rb)
        pr.stdout.close()
        if pr.wait(): raise SystemExit("samtools mpileup failed")

    with op(a.out,"wt") as o:
        o.write(HEADER)
        for r in targets:
            key=(r["CHROM"],r["POS"],r["REF"],r["ALT"])
            strong,dvst,dvgt,dvgq,dvdp=state[key]
            bdp=bref=balt=bvaf="."
            if strong:
                final=strong
            else:
                pp=pile.get((r["CHROM"],r["POS"]))
                if pp is None: final="NON_EVALUABLE"
                else:
                    usable,refn,counts=pp; altn=counts.get(r["ALT"].upper(),0)
                    bdp,bref,balt=usable,refn,altn
                    if usable<a.min_dp: final="NON_EVALUABLE"
                    else:
                        vaf=altn/usable if usable else 0.0; bvaf=f"{vaf:.6g}"
                        if altn>=a.min_alt_reads and vaf>=a.min_alt_frac:
                            compat=((r["PDOSE"]==1 and vaf<=0.80) or (r["PDOSE"]==2 and vaf>=0.80))
                            final="BAM_ALT_SUPPORTED_GT_COMPATIBLE" if compat else "BAM_ALT_SUPPORTED_GT_MISMATCH"
                        elif altn==0: final="BAM_NO_ALT"
                        else: final="BAM_AMBIGUOUS"
            o.write(f"{a.sample}\t{r['SET']}\t{r['SITE']}\t{r['CHROM']}\t{r['POS']}\t{r['REF']}\t{r['ALT']}\t{r['PGT']}\t{r['PDOSE']}\t{r['AC']}\t{r['AN']}\t{r['MAC']}\t{r['MAF']}\t{r['PRIMARY']}\t{final}\t{dvst}\t{dvgt}\t{'.' if dvgq is None else dvgq}\t{'.' if dvdp is None else dvdp}\t{bdp}\t{bref}\t{balt}\t{bvaf}\n")
