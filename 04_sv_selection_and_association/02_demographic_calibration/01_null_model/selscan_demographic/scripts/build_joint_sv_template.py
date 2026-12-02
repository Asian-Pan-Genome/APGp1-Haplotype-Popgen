#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd

p=argparse.ArgumentParser(); p.add_argument('--xp',required=True); p.add_argument('--within',required=True); p.add_argument('--out',required=True)
a=p.parse_args()
x=pd.read_csv(a.xp,sep='\t'); w=pd.read_csv(a.within,sep='\t')
x=x[x.is_SV==1].copy(); w=w[w.is_SV==1].copy()
keep=['key','CHROM','POS','REF','ALT','focal_AF','focal_MAF','ref_AF','ref_MAF','window_start','window_end']
x=x[keep].rename(columns={c:'xp_'+c for c in ['focal_AF','focal_MAF','ref_AF','ref_MAF']})
w=w[['key','focal_AF','focal_MAF']].rename(columns={'focal_AF':'within_focal_AF','focal_MAF':'within_focal_MAF'})
j=x.merge(w,on='key',how='inner')
j['maf_abs_diff']=(j.xp_focal_MAF-j.within_focal_MAF).abs()
out=Path(a.out); out.parent.mkdir(parents=True,exist_ok=True)
j.to_csv(out,sep='\t',index=False,compression='gzip')
with open(str(out)+'.qc.txt','w') as o:
    o.write(f'xp_sv\t{len(x)}\nwithin_sv\t{len(w)}\ncommon_sv\t{len(j)}\n')
    o.write(f'max_focal_MAF_abs_diff\t{j.maf_abs_diff.max() if len(j) else "NA"}\n')
print('joint common SVs',len(j),'xp',len(x),'within',len(w))
