#!/usr/bin/env python3
from __future__ import annotations
import argparse, numpy as np, pandas as pd
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from v2_common import parse_edges, bin_value, quantile_edges, qbin

p=argparse.ArgumentParser()
p.add_argument('--observed',required=True);p.add_argument('--null-joint',required=True);p.add_argument('--maf-edges',required=True);p.add_argument('--out-prefix',required=True)
a=p.parse_args()
obs=pd.read_csv(a.observed,sep='\t'); nul=pd.read_csv(a.null_joint,sep='\t')
stats=['xpehh','xpnsl','nsl','ihh12']; medges=parse_edges(a.maf_edges)

# Recover a common focal MAF for observed common SVs from xpehh (same focal genotype is expected across families).
if 'xpehh_focal_MAF' not in obs.columns:
    raise SystemExit('combined observed table must contain xpehh_focal_MAF')
obs['_maf']=pd.to_numeric(obs.xpehh_focal_MAF,errors='coerce')
nul['_maf']=pd.to_numeric(nul.focal_MAF,errors='coerce')
obs['_mbin']=[bin_value(x,medges) for x in obs._maf]
nul['_mbin']=[bin_value(x,medges) for x in nul._maf]

threshold_rows=[]
for stat in stats:
    # Site threshold conditional on focal MAF bin; fallback global.
    global_site=float(np.nanquantile(pd.to_numeric(nul[f'{stat}_score'],errors='coerce'),0.95))
    site_thr={}
    for b,g in nul.groupby('_mbin'):
        z=pd.to_numeric(g[f'{stat}_score'],errors='coerce');z=z[np.isfinite(z)]
        if len(z)>=100: site_thr[int(b)]=float(np.quantile(z,0.95))

    # Window thresholds conditional on number of SNP scores, reproducing the purpose of norm --bp-win qbins.
    ncol=f'{stat}_window_n'; fcol=f'{stat}_window_frac_high'; mcol=f'{stat}_window_mean'
    cedges=quantile_edges(pd.to_numeric(nul[ncol],errors='coerce'),10)
    nul[f'_{stat}_cbin']=[qbin(x,cedges) for x in pd.to_numeric(nul[ncol],errors='coerce')]
    obs[f'_{stat}_cbin']=[qbin(x,cedges) for x in pd.to_numeric(obs[f'{stat}_n_snp_scores'],errors='coerce')]
    global_frac=float(np.nanquantile(pd.to_numeric(nul[fcol],errors='coerce'),0.95))
    global_mean=float(np.nanquantile(pd.to_numeric(nul[mcol],errors='coerce'),0.95))
    frac_thr={}; mean_thr={}
    for b,g in nul.groupby(f'_{stat}_cbin'):
        zf=pd.to_numeric(g[fcol],errors='coerce');zf=zf[np.isfinite(zf)]
        zm=pd.to_numeric(g[mcol],errors='coerce');zm=zm[np.isfinite(zm)]
        if len(zf)>=100: frac_thr[int(b)]=float(np.quantile(zf,0.95))
        if len(zm)>=100: mean_thr[int(b)]=float(np.quantile(zm,0.95))

    n_site_t=np.array([site_thr.get(int(b),global_site) for b in nul._mbin])
    o_site_t=np.array([site_thr.get(int(b),global_site) for b in obs._mbin])
    n_frac_t=np.array([frac_thr.get(int(b),global_frac) for b in nul[f'_{stat}_cbin']])
    o_frac_t=np.array([frac_thr.get(int(b),global_frac) for b in obs[f'_{stat}_cbin']])
    n_mean_t=np.array([mean_thr.get(int(b),global_mean) for b in nul[f'_{stat}_cbin']])
    o_mean_t=np.array([mean_thr.get(int(b),global_mean) for b in obs[f'_{stat}_cbin']])

    nul[f'{stat}_pass_frac95']=(pd.to_numeric(nul[f'{stat}_score'],errors='coerce')>=n_site_t) & (pd.to_numeric(nul[fcol],errors='coerce')>=n_frac_t)
    nul[f'{stat}_pass_mean95']=(pd.to_numeric(nul[f'{stat}_score'],errors='coerce')>=n_site_t) & (pd.to_numeric(nul[mcol],errors='coerce')>=n_mean_t)
    obs[f'{stat}_pass_frac95']=(pd.to_numeric(obs[f'{stat}_norm_score'],errors='coerce')>=o_site_t) & (pd.to_numeric(obs[f'{stat}_frac_high'],errors='coerce')>=o_frac_t)
    obs[f'{stat}_pass_mean95']=(pd.to_numeric(obs[f'{stat}_norm_score'],errors='coerce')>=o_site_t) & (pd.to_numeric(obs[f'{stat}_mean_score'],errors='coerce')>=o_mean_t)
    threshold_rows.append((stat,global_site,global_frac,global_mean,len(site_thr),len(frac_thr),len(mean_thr)))

nul['K4_frac95']=sum(nul[f'{s}_pass_frac95'].fillna(False).astype(int) for s in stats)
nul['K4_mean95']=sum(nul[f'{s}_pass_mean95'].fillna(False).astype(int) for s in stats)
obs['K4_frac95']=sum(obs[f'{s}_pass_frac95'].fillna(False).astype(int) for s in stats)
obs['K4_mean95']=sum(obs[f'{s}_pass_mean95'].fillna(False).astype(int) for s in stats)

# Correlation-aware P(K>=observed K), MAF-bin matched where there are enough common null anchors.
def kp(row,kind):
    k=int(row[f'K4_{kind}95']); sub=nul[nul._mbin==row._mbin]
    level='MAF'
    if len(sub)<100: sub=nul; level='GLOBAL'
    return (1+int(np.sum(sub[f'K4_{kind}95']>=k)))/(len(sub)+1),len(sub),level
for kind in ['frac','mean']:
    vv=[kp(r,kind) for _,r in obs.iterrows()]
    obs[f'P_joint_K4_{kind}']=[x[0] for x in vv]
    obs[f'N_joint_null_{kind}']=[x[1] for x in vv]
    obs[f'joint_match_level_{kind}']=[x[2] for x in vv]

prefix=Path(a.out_prefix);prefix.parent.mkdir(parents=True,exist_ok=True)
obs.to_csv(str(prefix)+'.per_sv.tsv',sep='\t',index=False,na_rep='NA')
pd.DataFrame(threshold_rows,columns=['stat','global_site_95','global_window_frac_95','global_window_mean_95','site_maf_bins','window_frac_count_bins','window_mean_count_bins']).to_csv(str(prefix)+'.thresholds.tsv',sep='\t',index=False)
summary=[]
for kind in ['frac','mean']:
    for k in range(1,5):
        summary.append((kind,k,float(np.mean(nul[f'K4_{kind}95']>=k)),int(np.sum(obs[f'K4_{kind}95']>=k)),len(obs),len(nul)))
pd.DataFrame(summary,columns=['window_metric','at_least_K_of_4','neutral_probability','observed_common_SVs_at_least_K','observed_common_SV_total','neutral_common_anchor_total']).to_csv(str(prefix)+'.summary.tsv',sep='\t',index=False)
print(pd.DataFrame(summary,columns=['metric','K','Pnull','Nobs','NobsTotal','Nnull']).to_string(index=False))
