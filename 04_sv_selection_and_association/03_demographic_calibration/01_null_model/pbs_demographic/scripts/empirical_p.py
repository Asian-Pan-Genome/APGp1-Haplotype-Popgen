#!/usr/bin/env python3
import argparse, numpy as np, pandas as pd
p=argparse.ArgumentParser()
p.add_argument("--obs",required=True); p.add_argument("--null",required=True)
p.add_argument("--min-cell",type=int,required=True); p.add_argument("--out",required=True)
a=p.parse_args()
o=pd.read_csv(a.obs,sep="\t",na_values=["NA"])
n=pd.read_csv(a.null,sep="\t",usecols=["PBS1","maf_bin","r_bin"])
exact={(int(m),int(r)):np.sort(x.PBS1.values) for (m,r),x in n.groupby(["maf_bin","r_bin"])}
bym={int(m):np.sort(x.PBS1.values) for m,x in n.groupby("maf_bin")}
allv=np.sort(n.PBS1.values)
P=[]; NN=[]; B=[]; LEVEL=[]
for _,x in o.iterrows():
    if not np.isfinite(x.PBS_obs) or int(x.maf_bin)<0:
        P.append(np.nan); NN.append(0); B.append(0); LEVEL.append("unmatched"); continue
    key=(int(x.maf_bin),int(x.r_bin))
    z=exact.get(key,np.array([]))
    level="MAF+rbin"
    if len(z)<a.min_cell:
        z=bym.get(int(x.maf_bin),np.array([])); level="MAF_only"
    if len(z)<a.min_cell:
        z=allv; level="global_fallback"
    i=np.searchsorted(z,float(x.PBS_obs),side="left")
    b=len(z)-i
    P.append((b+1)/(len(z)+1)); NN.append(len(z)); B.append(b); LEVEL.append(level)
o["P_emp"]=P; o["null_n"]=NN; o["null_ge_obs"]=B; o["match_level"]=LEVEL
o.to_csv(a.out,sep="\t",index=False,na_rep="NA")
print(o.match_level.value_counts(dropna=False))
