#!/usr/bin/env python3
"""Select the model with the highest finite log-likelihood across fit runs.

Inputs are the numeric fit.tsv tables written by the model-fitting step.
The selected Demes model and parameter table are copied alongside a ranked
table of the completed fits.
"""
import argparse, pathlib, shutil, math
p=argparse.ArgumentParser()
p.add_argument("--fits", required=True); p.add_argument("--outdir", required=True)
a=p.parse_args()
# Retain the original finite-likelihood criterion before ranking fits.
rows=[]
for f in pathlib.Path(a.fits).glob("run_*/fit.tsv"):
    d={}
    for line in open(f):
        if line.startswith("parameter"): continue
        k,v=line.rstrip().split("\t",1)
        d[k]=float(v)
    ll=d["log_likelihood"]
    if math.isfinite(ll): rows.append((ll,f.parent))
rows.sort(reverse=True, key=lambda x:x[0])
od=pathlib.Path(a.outdir); od.mkdir(parents=True, exist_ok=True)
shutil.copy2(rows[0][1]/"best_fit.yaml", od/"best_fit.yaml")
shutil.copy2(rows[0][1]/"fit.tsv", od/"best_fit.tsv")
with open(od/"all_restarts.tsv","w") as o:
    o.write("rank\trun\tlog_likelihood\n")
    for i,(ll,r) in enumerate(rows,1): o.write(f"{i}\t{r.name}\t{ll:.12g}\n")
print("best", rows[0][1], rows[0][0])
