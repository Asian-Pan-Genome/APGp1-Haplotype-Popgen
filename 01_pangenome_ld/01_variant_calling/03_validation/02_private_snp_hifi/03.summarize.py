#!/usr/bin/env python3
import argparse,bisect,csv,gzip,glob,os
from collections import Counter,defaultdict

DV_SUPPORT={"DV_EXACT_GT","DV_ALT_GT_DISCORDANT"}
BAM_SUPPORT={"BAM_ALT_SUPPORTED_GT_COMPATIBLE","BAM_ALT_SUPPORTED_GT_MISMATCH"}
REFDISC={"DV_CONFIDENT_REF","BAM_NO_ALT"}
AMBIG={"BAM_AMBIGUOUS"}
NONEVAL={"NON_EVALUABLE"}
DV_GT_EVAL={"DV_EXACT_GT","DV_ALT_GT_DISCORDANT","DV_CONFIDENT_REF"}

def opent(p): return gzip.open(p,"rt") if p.endswith(".gz") else open(p)
class BedIndex:
    def __init__(self,p):
        x=defaultdict(list)
        with opent(p) as f:
            for line in f:
                if not line.strip() or line.startswith("#"): continue
                a=line.rstrip().split("\t")
                if len(a)<3: continue
                try:s,e=int(a[1]),int(a[2])
                except:continue
                if e>s:x[a[0]].append((s,e))
        self.d={}
        for c,iv in x.items():
            iv.sort(); m=[]
            for s,e in iv:
                if not m or s>m[-1][1]:m.append([s,e])
                elif e>m[-1][1]:m[-1][1]=e
            self.d[c]=([z[0] for z in m],[z[1] for z in m])
    def has(self,c,pos1):
        if c not in self.d:return False
        starts,ends=self.d[c]; p=pos1-1; i=bisect.bisect_right(starts,p)-1
        return i>=0 and p<ends[i]

def cats(r,m):
    c=["ALL"]; chrom=r["CHROM"]; pos=int(r["POS"]); maf=float(r["MAF"]); mac=int(r["MAC"])
    if m["EASY"].has(chrom,pos):c.append("EASY")
    if m["DIFFICULT"].has(chrom,pos):c.append("DIFFICULT")
    if m["HOMOPOLYMER"].has(chrom,pos):c.append("HOMOPOLYMER")
    if m["LOWMAP"].has(chrom,pos):c.append("LOWMAPPABILITY")
    if m["SEGDUP"].has(chrom,pos):c.append("SEGDUP")
    if m["TANDEM"].has(chrom,pos):c.append("TANDEMREPEAT")
    if mac==1:c.append("SINGLETON")
    if maf<0.01:c.append("MAF_LT1")
    elif maf<0.05:c.append("MAF_1_5")
    else:c.append("MAF_GE5")
    return c

def upd(c,st):
    c["N"]+=1
    if st in NONEVAL:c["NON_EVALUABLE"]+=1
    else:c["EVALUABLE"]+=1
    if st in DV_SUPPORT:c["DV_RECALLED"]+=1;c["HIFI_SUPPORTED"]+=1
    elif st in BAM_SUPPORT:c["BAM_SUPPORTED"]+=1;c["HIFI_SUPPORTED"]+=1
    elif st in REFDISC:c["REF_DISCORDANT"]+=1
    elif st in AMBIG:c["AMBIGUOUS"]+=1
    if st in DV_GT_EVAL:c["DV_GT_EVALUABLE"]+=1
    if st=="DV_EXACT_GT":c["EXACT_GT"]+=1
    if st=="DV_ALT_GT_DISCORDANT":c["DV_ALT_GT_DISCORDANT"]+=1
    if st=="BAM_ALT_SUPPORTED_GT_COMPATIBLE":c["BAM_GT_COMPATIBLE"]+=1
    if st=="BAM_ALT_SUPPORTED_GT_MISMATCH":c["BAM_GT_MISMATCH"]+=1

def rate(a,b):return "." if b==0 else f"{a/b:.6f}"

ap=argparse.ArgumentParser()
for k in ("results","outdir","easy","difficult","homopolymer","lowmap","segdup","tandem"):
    ap.add_argument("--"+k,required=True)
a=ap.parse_args();os.makedirs(a.outdir,exist_ok=True)
m={"EASY":BedIndex(a.easy),"DIFFICULT":BedIndex(a.difficult),"HOMOPOLYMER":BedIndex(a.homopolymer),
   "LOWMAP":BedIndex(a.lowmap),"SEGDUP":BedIndex(a.segdup),"TANDEM":BedIndex(a.tandem)}

primary=defaultdict(Counter);carrier=defaultdict(Counter);sample=defaultdict(Counter)
fs=sorted(glob.glob(os.path.join(a.results,"*","chr*.validation.tsv.gz")))
if not fs:raise SystemExit("No result files")
for p in fs:
    with gzip.open(p,"rt") as f:
        for r in csv.DictReader(f,delimiter="\t"):
            st=r["FINAL_STATUS"];cc=cats(r,m);ss=r["SET"]
            if r["PRIMARY"]=="1":
                for q in cc:upd(primary[(ss,q)],st)
            if ss=="PRIVATE":
                for q in cc:upd(carrier[(ss,q)],st)
                upd(sample[r["SAMPLE"]],st)

cols=["SET","CATEGORY","N","EVALUABLE","DV_RECALLED","BAM_SUPPORTED","HIFI_SUPPORTED","REF_DISCORDANT",
      "AMBIGUOUS","NON_EVALUABLE","DV_GT_EVALUABLE","EXACT_GT","DV_ALT_GT_DISCORDANT",
      "BAM_GT_COMPATIBLE","BAM_GT_MISMATCH","DV_RECALL_RATE","HIFI_SUPPORT_RATE",
      "REF_DISCORDANCE_RATE","NON_EVALUABLE_RATE","EXACT_GT_CONCORDANCE"]

def table(p,d):
    with open(p,"w",newline="") as o:
        w=csv.writer(o,delimiter="\t");w.writerow(cols)
        for (ss,cat),c in sorted(d.items()):
            w.writerow([ss,cat,c["N"],c["EVALUABLE"],c["DV_RECALLED"],c["BAM_SUPPORTED"],c["HIFI_SUPPORTED"],
              c["REF_DISCORDANT"],c["AMBIGUOUS"],c["NON_EVALUABLE"],c["DV_GT_EVALUABLE"],c["EXACT_GT"],
              c["DV_ALT_GT_DISCORDANT"],c["BAM_GT_COMPATIBLE"],c["BAM_GT_MISMATCH"],
              rate(c["DV_RECALLED"],c["EVALUABLE"]),rate(c["HIFI_SUPPORTED"],c["EVALUABLE"]),
              rate(c["REF_DISCORDANT"],c["EVALUABLE"]),rate(c["NON_EVALUABLE"],c["N"]),
              rate(c["EXACT_GT"],c["DV_GT_EVALUABLE"])])
table(os.path.join(a.outdir,"01.primary_carrier_site_summary.tsv"),primary)
table(os.path.join(a.outdir,"02.private_all_alt_carrier_summary.tsv"),carrier)

with open(os.path.join(a.outdir,"03.private_sample_summary.tsv"),"w",newline="") as o:
    w=csv.writer(o,delimiter="\t")
    w.writerow(["SAMPLE","N_PRIVATE_ALT_GENOTYPES","EVALUABLE","DV_RECALLED","BAM_SUPPORTED","HIFI_SUPPORTED",
                "REF_DISCORDANT","AMBIGUOUS","NON_EVALUABLE","EXACT_GT","DV_GT_EVALUABLE",
                "HIFI_SUPPORT_RATE","REF_DISCORDANCE_RATE","EXACT_GT_CONCORDANCE"])
    for s,c in sorted(sample.items()):
        w.writerow([s,c["N"],c["EVALUABLE"],c["DV_RECALLED"],c["BAM_SUPPORTED"],c["HIFI_SUPPORTED"],
                    c["REF_DISCORDANT"],c["AMBIGUOUS"],c["NON_EVALUABLE"],c["EXACT_GT"],c["DV_GT_EVALUABLE"],
                    rate(c["HIFI_SUPPORTED"],c["EVALUABLE"]),rate(c["REF_DISCORDANT"],c["EVALUABLE"]),
                    rate(c["EXACT_GT"],c["DV_GT_EVALUABLE"])])
