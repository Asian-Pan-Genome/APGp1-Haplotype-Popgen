#!/usr/bin/env python3
import argparse, gzip, sys
from pathlib import Path
import numpy as np, pandas as pd, msprime, demes, stdpopsim
sys.path.insert(0,str(Path(__file__).resolve().parent))
from pbs_core import pbscan_site, maf_bin

p=argparse.ArgumentParser()
p.add_argument("--mode",choices=["custom","stdpopsim"],required=True); p.add_argument("--model")
p.add_argument("--pops",nargs=3,required=True); p.add_argument("--nind",nargs=3,type=int,required=True)
p.add_argument("--rsummary",required=True); p.add_argument("--rbin",type=int,required=True)
p.add_argument("--target",type=int,required=True); p.add_argument("--block-bp",type=int,required=True)
p.add_argument("--dtwf",type=int,required=True); p.add_argument("--maf",type=float,required=True)
p.add_argument("--maf-edges",required=True); p.add_argument("--mu",type=float,default=1.25e-8)
p.add_argument("--seed",type=int,required=True); p.add_argument("--out",required=True)
a=p.parse_args()

edges=np.array([float(x) for x in a.maf_edges.split(",")])
rr=pd.read_csv(a.rsummary,sep="\t"); x=rr[rr.r_bin==a.rbin]
if len(x)!=1: raise SystemExit("bad recombination bin")
r=float(x.iloc[0]["median"])
nmap=dict(zip(a.pops,a.nind))

def sim(seed):
    if a.mode=="custom":
        g=demes.load(a.model)
        dem=msprime.Demography.from_demes(g)
        anc=msprime.sim_ancestry(
            samples=nmap, demography=dem, sequence_length=a.block_bp, recombination_rate=r,
            model=[msprime.DiscreteTimeWrightFisher(duration=a.dtwf),msprime.StandardCoalescent()],
            random_seed=seed
        )
        return msprime.sim_mutations(anc,rate=a.mu,model=msprime.BinaryMutationModel(),random_seed=seed+1)
    species=stdpopsim.get_species("HomSap")
    model=species.get_demographic_model("OutOfAfrica_3G09")
    contig=species.get_contig(length=a.block_bp, mutation_rate=model.mutation_rate, recombination_rate=r)
    eng=stdpopsim.get_engine("msprime")
    return eng.simulate(model,contig,nmap,seed=seed,
                        msprime_model="dtwf",msprime_change_model=[(a.dtwf,"hudson")])

def popid(ts,name):
    for i,pop in enumerate(ts.populations()):
        m=pop.metadata
        if isinstance(m,dict) and (m.get("id")==name or m.get("name")==name): return i
    raise RuntimeError(f"population {name} absent")

Path(a.out).parent.mkdir(parents=True,exist_ok=True)
ret=0; block=0
with gzip.open(a.out,"wt") as o:
    o.write("PBS1\tPBS2\tPBS3\tglobal_MAF\tmaf_bin\tr_bin\trec_rate_per_bp\tAF1\tAF2\tAF3\tblock\tposition\n")
    while ret<a.target:
        block+=1; seed=(a.seed+block*2)%(2**32-2) or 1
        ts=sim(seed)
        nodes=[]; bounds=[]; s=0
        for name,n in zip(a.pops,a.nind):
            q=np.array(ts.samples(population=popid(ts,name)),dtype=np.int32)
            if len(q)!=2*n: raise RuntimeError(f"{name}: {len(q)} nodes != {2*n}")
            nodes.extend(q); bounds.append((s,s+len(q))); s+=len(q)
        nodes=np.array(nodes,dtype=np.int32)
        for v in ts.variants(samples=nodes):
            g=v.genotypes
            if np.any(g<0) or np.max(g)>1: continue
            ac=[int(g[u:w].sum()) for u,w in bounds]
            st=pbscan_site(ac,a.nind,a.maf)
            if st is None: continue
            mb=maf_bin(st["global_MAF"],edges)
            if mb<0: continue
            o.write(f'{st["PBS1"]}\t{st["PBS2"]}\t{st["PBS3"]}\t{st["global_MAF"]}\t{mb}\t{a.rbin}\t{r}\t{st["AF1"]}\t{st["AF2"]}\t{st["AF3"]}\t{block}\t{int(v.site.position)+1}\n')
            ret+=1
            if ret>=a.target: break
        print(a.mode,a.rbin,block,ret,a.target,flush=True)
print("done",a.out,ret)
