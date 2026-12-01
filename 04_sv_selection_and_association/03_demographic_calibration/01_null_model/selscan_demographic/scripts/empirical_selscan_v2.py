#!/usr/bin/env python3
from __future__ import annotations
import argparse, numpy as np, pandas as pd
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from v2_common import parse_edges, bin_value, quantile_edges, qbin

p=argparse.ArgumentParser()
p.add_argument('--stat',choices=['xpehh','xpnsl','nsl','ihh12'],required=True)
p.add_argument('--obs-sites',required=True); p.add_argument('--obs-windows',required=True)
p.add_argument('--null-sites',required=True); p.add_argument('--null-windows',required=True)
p.add_argument('--maf-edges',required=True); p.add_argument('--ref-maf-edges',required=True)
p.add_argument('--recomb-bins',type=int,required=True); p.add_argument('--density-bins',type=int,required=True)
p.add_argument('--min-null-cell',type=int,required=True)
p.add_argument('--out-sites',required=True); p.add_argument('--out-windows',required=True)
a=p.parse_args()
obs=pd.read_csv(a.obs_sites,sep='\t'); ow=pd.read_csv(a.obs_windows,sep='\t')
nul=pd.read_csv(a.null_sites,sep='\t'); nw=pd.read_csv(a.null_windows,sep='\t')
medges=parse_edges(a.maf_edges); redges=parse_edges(a.ref_maf_edges)
for d in (obs,nul):
    d['maf_bin']=[bin_value(float(x),medges) for x in pd.to_numeric(d.focal_MAF,errors='coerce')]
    if a.stat in ('xpehh','xpnsl'):
        d['ref_maf_bin']=[bin_value(float(x),redges) for x in pd.to_numeric(d.ref_MAF,errors='coerce')]
    else:
        d['ref_maf_bin']=-1

# Fixed quantile partitions from the OBSERVED test family define recombination/density matching.
r_edges=quantile_edges(pd.to_numeric(obs.rec_rate_per_bp,errors='coerce'),a.recomb_bins)
d_edges=quantile_edges(pd.to_numeric(obs.density_total,errors='coerce'),a.density_bins)
for d in (obs,nul):
    d['rbin']=[qbin(float(x),r_edges) for x in pd.to_numeric(d.rec_rate_per_bp,errors='coerce')]
    d['dbin']=[qbin(float(x),d_edges) for x in pd.to_numeric(d.density_total,errors='coerce')]

xp=a.stat in ('xpehh','xpnsl')
def site_subset(x):
    if xp:
        choices=[
            (['maf_bin','ref_maf_bin','rbin','dbin'],'MAF+refMAF+recomb+density'),
            (['maf_bin','ref_maf_bin','rbin'],'MAF+refMAF+recomb'),
            (['maf_bin','ref_maf_bin'],'MAF+refMAF'),
            (['maf_bin','rbin','dbin'],'MAF+recomb+density'),
            (['maf_bin','rbin'],'MAF+recomb'),(['maf_bin'],'MAF')]
    else:
        choices=[(['maf_bin','rbin','dbin'],'MAF+recomb+density'),(['maf_bin','rbin'],'MAF+recomb'),(['maf_bin','dbin'],'MAF+density'),(['maf_bin'],'MAF')]
    for cols,label in choices:
        s=nul
        for c in cols: s=s[s[c]==x[c]]
        s=s[np.isfinite(pd.to_numeric(s.norm_score,errors='coerce'))]
        if len(s)>=a.min_null_cell: return s,label
    s=nul[np.isfinite(pd.to_numeric(nul.norm_score,errors='coerce'))]
    return s,'GLOBAL'

pvals=[]; nnull=[]; lev=[]
for _,x in obs.iterrows():
    s,l=site_subset(x); z=pd.to_numeric(s.norm_score,errors='coerce').to_numpy(float); z=z[np.isfinite(z)]
    pv=(1+int(np.sum(z>=float(x.norm_score))))/(len(z)+1) if len(z) else np.nan
    pvals.append(pv);nnull.append(len(z));lev.append(l)
obs['P_site_emp']=pvals; obs['N_site_null']=nnull; obs['site_match_level']=lev

# Simple observed-rank tail is included only as a LEGACY descriptive top-5% flag.
def upper_rank_p(values):
    v=pd.to_numeric(values,errors='coerce').to_numpy(float); out=np.full(len(v),np.nan)
    good=np.isfinite(v); z=v[good]
    if len(z):
        for i in np.where(good)[0]: out[i]=(1+np.sum(z>=v[i]))/(len(z)+1)
    return out
obs['P_site_observed_rank']=upper_rank_p(obs.norm_score)
obs['legacy_site_top5']=(obs.P_site_observed_rank<=0.05)

# Window matching: keep marker-count effects explicit because norm --bp-win ranks windows conditional on SNP count.
c_edges=quantile_edges(pd.to_numeric(ow.n_snp_scores,errors='coerce'),10)
wd_edges=quantile_edges(pd.to_numeric(ow.density_total,errors='coerce'),a.density_bins)
wr_edges=quantile_edges(pd.to_numeric(ow.rec_rate_per_bp,errors='coerce'),a.recomb_bins)
for d in (ow,nw):
    d['cbin']=[qbin(float(x),c_edges) for x in pd.to_numeric(d.n_snp_scores,errors='coerce')]
    d['wdbin']=[qbin(float(x),wd_edges) for x in pd.to_numeric(d.density_total,errors='coerce')]
    d['wrbin']=[qbin(float(x),wr_edges) for x in pd.to_numeric(d.rec_rate_per_bp,errors='coerce')]

def window_subset(x):
    choices=[(['cbin','wdbin','wrbin'],'SNPcount+density+recomb'),(['cbin','wdbin'],'SNPcount+density'),(['cbin','wrbin'],'SNPcount+recomb'),(['cbin'],'SNPcount')]
    for cols,label in choices:
        s=nw
        for c in cols: s=s[s[c]==x[c]]
        if len(s)>=a.min_null_cell: return s,label
    return nw,'GLOBAL'

pf=[]; pm=[]; nn=[]; wl=[]
for _,x in ow.iterrows():
    s,l=window_subset(x)
    zf=pd.to_numeric(s.frac_high,errors='coerce').to_numpy(float); zf=zf[np.isfinite(zf)]
    zm=pd.to_numeric(s.mean_score,errors='coerce').to_numpy(float); zm=zm[np.isfinite(zm)]
    pf.append((1+np.sum(zf>=float(x.frac_high)))/(len(zf)+1) if len(zf) else np.nan)
    pm.append((1+np.sum(zm>=float(x.mean_score)))/(len(zm)+1) if len(zm) else np.nan)
    nn.append(len(s)); wl.append(l)
ow['P_window_frac_emp']=pf; ow['P_window_mean_emp']=pm; ow['N_window_null']=nn; ow['window_match_level']=wl
ow['P_window_frac_observed_rank']=upper_rank_p(ow.frac_high)
ow['P_window_mean_observed_rank']=upper_rank_p(ow.mean_score)
ow['legacy_window_frac_top5']=ow.P_window_frac_observed_rank<=0.05
ow['legacy_window_mean_top5']=ow.P_window_mean_observed_rank<=0.05
ow.to_csv(a.out_windows,sep='\t',index=False,na_rep='NA')

# Attach formal SNP-only 100-kb window results to each SV/core site.
wcols=['CHROM','window_start','window_end','n_snp_scores','frac_high','mean_score','max_score','density_total','density_snp_template',
       'P_window_frac_emp','P_window_mean_emp','N_window_null','window_match_level','P_window_frac_observed_rank','P_window_mean_observed_rank','legacy_window_frac_top5','legacy_window_mean_top5']
obs=obs.merge(ow[wcols],on=['CHROM','window_start','window_end'],how='left',suffixes=('','_window'))
obs['legacy_both_frac_top5']=obs.legacy_site_top5.fillna(False)&obs.legacy_window_frac_top5.fillna(False)
obs['legacy_both_mean_top5']=obs.legacy_site_top5.fillna(False)&obs.legacy_window_mean_top5.fillna(False)
obs.to_csv(a.out_sites,sep='\t',index=False,na_rep='NA')
print(a.stat,'SVs',len(obs),'windows',len(ow),'min site P',obs.P_site_emp.min(),'min frac-window P',ow.P_window_frac_emp.min(),'min mean-window P',ow.P_window_mean_emp.min())
