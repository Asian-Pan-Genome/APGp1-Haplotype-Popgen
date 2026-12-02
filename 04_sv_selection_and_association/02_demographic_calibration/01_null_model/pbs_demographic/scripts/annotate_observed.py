#!/usr/bin/env python3
import argparse, sys, math
from collections import defaultdict
from pathlib import Path
import numpy as np, pandas as pd, pysam
sys.path.insert(0,str(Path(__file__).resolve().parent))
from pbs_core import pbscan_site, maf_bin

def readlist(f): return [x.split()[0] for x in open(f) if x.strip()]
def gt_count(rec,ss):
    ac=n=0
    for s in ss:
        gt=rec.samples[s].get("GT")
        if gt is None or len(gt)<2 or None in gt or any(x not in (0,1) for x in gt): continue
        ac+=gt[0]+gt[1]; n+=1
    return ac,n
def rec_rate(tb,c,p):
    try:
        vals=[float(x.split("\t")[3]) for x in tb.fetch(c,max(0,p-1),p)
              if int(x.split("\t")[1])<=p-1<int(x.split("\t")[2])]
        return float(np.median(vals)) if vals else np.nan
    except: return np.nan

p=argparse.ArgumentParser()
p.add_argument("--pbs",required=True); p.add_argument("--vcf",required=True)
p.add_argument("--pop1",required=True); p.add_argument("--pop2",required=True); p.add_argument("--pop3",required=True)
p.add_argument("--names",nargs=3,required=True); p.add_argument("--expected",nargs=3,type=int,required=True)
p.add_argument("--recomb",required=True); p.add_argument("--maf",type=float,required=True)
p.add_argument("--maf-edges",required=True); p.add_argument("--rec-bins",type=int,required=True)
p.add_argument("--out",required=True); p.add_argument("--rout",required=True)
a=p.parse_args()

ss=[readlist(a.pop1),readlist(a.pop2),readlist(a.pop3)]
if [len(x) for x in ss] != a.expected: raise SystemExit(f"sample counts {[len(x) for x in ss]} != {a.expected}")

obs=pd.read_csv(a.pbs,sep=r"\s+")
if "Position" not in obs or "PBS1" not in obs: raise SystemExit("Expected single-site PBScan file with Position/PBS1")
obs["row_id"]=np.arange(len(obs))
wanted={(str(r.Chromo),int(r.Position)) for _,r in obs.iterrows()}

vf=pysam.VariantFile(a.vcf)
miss=set(sum(ss,[]))-set(vf.header.samples)
if miss: raise SystemExit(f"missing VCF samples: {sorted(miss)[:20]}")
cand=defaultdict(list)
for r in vf.fetch():
    key=(str(r.chrom),int(r.pos))
    if key not in wanted or r.alts is None or len(r.alts)!=1: continue
    z=[gt_count(r,x) for x in ss]
    st=pbscan_site([x[0] for x in z],[x[1] for x in z],a.maf)
    if st is None: continue
    # SVTYPE is optional and may not be declared in the VCF header.
    svtype = "."
    
    if "SVTYPE" in vf.header.info:
        try:
            svtype = r.info["SVTYPE"]
        except (KeyError, ValueError):
            pass
    
    elif "TYPE" in vf.header.info:
        try:
            svtype = r.info["TYPE"]
        except (KeyError, ValueError):
            pass
    
    # Fallback for sequence-resolved biallelic SVs
    if svtype == ".":
        ref = r.ref
        alt = r.alts[0]
    
        if len(ref) > len(alt):
            svtype = "DEL"
        elif len(ref) < len(alt):
            svtype = "INS"
        else:
            svtype = "OTHER"
    end = r.stop if r.stop is not None else r.pos
     
    st.update(
        ID=r.id or ".",
        REF=r.ref,
        ALT=r.alts[0],
        END=end,
        SVTYPE=svtype,
        N1=z[0][1],
        N2=z[1][1],
        N3=z[2][1]
    )
    #st.update(ID=r.id or ".",REF=r.ref,ALT=r.alts[0],
    #          END=r.stop,SVTYPE=r.info.get("SVTYPE","."),
    #          N1=z[0][1],N2=z[1][1],N3=z[2][1])
    cand[key].append(st)

tb=pysam.TabixFile(a.recomb); edges=np.array([float(x) for x in a.maf_edges.split(",")])
rows=[]
for _,r in obs.iterrows():
    d=r.to_dict(); key=(str(r.Chromo),int(r.Position))
    cs=cand.get(key,[])
    if cs:
        z=min(cs,key=lambda x:abs(x["PBS1"]-float(r.PBS1)))
        d.update(z); d["PBS_obs"]=float(r.PBS1); d["PBS_recalc"]=z["PBS1"]
        d["PBS_abs_diff"]=abs(z["PBS1"]-float(r.PBS1)); d["maf_bin"]=maf_bin(z["global_MAF"],edges)
    else:
        d.update(PBS_obs=float(r.PBS1),PBS_recalc=np.nan,PBS_abs_diff=np.nan,global_MAF=np.nan,maf_bin=-1)
    d["rec_rate_per_bp"]=rec_rate(tb,key[0],key[1]); rows.append(d)
o=pd.DataFrame(rows)
o["r_bin"]=-1
valid=o.index[np.isfinite(o["rec_rate_per_bp"])].to_numpy()
order=valid[np.argsort(o.loc[valid,"rec_rate_per_bp"].to_numpy(),kind="mergesort")]
for rank,i in enumerate(order): o.at[i,"r_bin"]=min(a.rec_bins-1,int(rank*a.rec_bins/len(order)))
summ=o[o.r_bin>=0].groupby("r_bin").rec_rate_per_bp.agg(["count","min","median","max"]).reset_index()
Path(a.out).parent.mkdir(parents=True,exist_ok=True)
o.to_csv(a.out,sep="\t",index=False,na_rep="NA"); summ.to_csv(a.rout,sep="\t",index=False)
print(a.names, "median_abs_PBS_diff", o.PBS_abs_diff.median(), "matched", o.PBS_recalc.notna().sum(), "/",len(o))
