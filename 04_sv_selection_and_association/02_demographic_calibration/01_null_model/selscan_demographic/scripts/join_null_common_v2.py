#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd

p=argparse.ArgumentParser();p.add_argument('--rep',type=int,required=True);p.add_argument('--repdir',required=True);p.add_argument('--out',required=True);a=p.parse_args()
base=Path(a.repdir)/'normalized'; merged=None
for stat in ['xpehh','xpnsl','nsl','ihh12']:
    d=pd.read_csv(base/stat/f'{stat}.joint_sv_sites.tsv.gz',sep='\t')
    w=pd.read_csv(base/stat/f'{stat}.windows.tsv.gz',sep='\t')
    wk=['CHROM','window_start','window_end','rep']
    w=w[wk+['n_snp_scores','frac_high','mean_score','density_total','rec_rate_per_bp']].copy()
    w=w.rename(columns={
        'n_snp_scores':f'{stat}_window_n','frac_high':f'{stat}_window_frac_high','mean_score':f'{stat}_window_mean',
        'density_total':f'{stat}_window_density_total','rec_rate_per_bp':f'{stat}_window_rec'})
    d=d.merge(w,on=wk,how='left')
    basecols=['CHROM','POS','ID','slot_key','focal_MAF','ref_MAF','rec_rate_per_bp','density_total','PBS1','rep']
    keep=basecols+['norm_score',f'{stat}_window_n',f'{stat}_window_frac_high',f'{stat}_window_mean',f'{stat}_window_density_total',f'{stat}_window_rec']
    d=d[keep].rename(columns={'norm_score':f'{stat}_score'})
    if merged is None:
        merged=d
    else:
        add=['CHROM','POS','ID',f'{stat}_score',f'{stat}_window_n',f'{stat}_window_frac_high',f'{stat}_window_mean',f'{stat}_window_density_total',f'{stat}_window_rec']
        merged=merged.merge(d[add],on=['CHROM','POS','ID'],how='inner')
merged.to_csv(a.out,sep='\t',index=False,compression='gzip',na_rep='NA')
print('rep',a.rep,'common neutral anchors with all four scores',len(merged))
