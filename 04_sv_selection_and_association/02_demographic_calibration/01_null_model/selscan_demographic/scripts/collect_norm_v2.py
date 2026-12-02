#!/usr/bin/env python3
from __future__ import annotations
import argparse, glob, re, math, sys, gzip
from pathlib import Path
import numpy as np
import pandas as pd

p=argparse.ArgumentParser()
p.add_argument('--stat',choices=['xpehh','xpnsl','nsl','ihh12'],required=True)
p.add_argument('--norm-glob',required=True)
p.add_argument('--meta-pattern',required=True,help='Path with literal {chr}; observed template TSV or simulated marker_meta TSV')
p.add_argument('--recomb',required=True)
p.add_argument('--recomb-unit',choices=['cM_Mb','per_bp'],required=True)
p.add_argument('--window-bp',type=int,default=100000)
p.add_argument('--min-window-snp',type=int,default=10)
p.add_argument('--crit',type=float,default=2.0)
p.add_argument('--rep',type=int,default=-1)
p.add_argument('--out-prefix',required=True)
a=p.parse_args()

files=glob.glob(a.norm_glob)
def chrnum(x):
    m=re.search(r'chr(\d+)',str(x)); return int(m.group(1)) if m else 999
files=sorted(files,key=chrnum)
if len(files)!=22: raise SystemExit(f'expected 22 normalized files; found {len(files)} from {a.norm_glob}')

# Recombination intervals for observed annotation. Simulated marker_meta already has exact local rate,
# but the same function is harmless as a fallback.
def conv(x): return x*1e-8 if a.recomb_unit=='cM_Mb' else x
rec={}
recomb_open = gzip.open if str(a.recomb).endswith(".gz") else open
with recomb_open(a.recomb, "rt") as f:
    for line in f:
        if not line.strip() or line.startswith('#'): continue
        q=line.split()
        if len(q)>=4 and q[0].startswith('chr'):
            rec.setdefault(q[0],[]).append((int(float(q[1])),int(float(q[2])),conv(float(q[3]))))
for c in rec: rec[c].sort()
def r_at(c,p):
    iv=rec.get(c,[])
    lo=0; hi=len(iv); x=p-1
    while lo<hi:
        m=(lo+hi)//2
        if iv[m][1] <= x: lo=m+1
        else: hi=m
    if lo<len(iv) and iv[lo][0] <= x < iv[lo][1]: return float(iv[lo][2])
    return np.nan

rows=[]
for fn in files:
    chrom=re.search(r'chr(\d+)',fn).group(0)
    mp=a.meta_pattern.replace('{chr}',chrom)
    meta=pd.read_csv(mp,sep='\t')
    # Co-located SNP and SV records can share the same physical POS.  Therefore POS alone
    # is not a unique key for observed selscan/norm output.  Prefer the VCF/selscan marker ID
    # when it is unique, with an occurrence-aware POS fallback for missing/non-unique IDs.
    meta=meta.reset_index(drop=True)
    meta['_meta_idx']=np.arange(len(meta),dtype=int)
    ids=meta['ID'].astype(str)
    valid_id=~ids.isin(['.','','NA','nan','None'])
    id_counts=ids[valid_id].value_counts()
    unique_ids=set(id_counts[id_counts==1].index.astype(str))
    meta_by_id={str(r.ID):int(r._meta_idx) for _,r in meta.iterrows() if str(r.ID) in unique_ids}
    pos_to_idx={}
    for _,r in meta.iterrows():
        pos_to_idx.setdefault(int(r.POS),[]).append(int(r._meta_idx))
    used_meta=set()
    # template density by fixed 100-kb window.
    meta['_w']=((meta.POS.astype(int)-1)//a.window_bp)
    dens_total=meta.groupby('_w').size().to_dict()
    dens_snp=meta[meta.is_SNP==1].groupby('_w').size().to_dict()
    with open(fn) as f:
        for line in f:
            if not line.strip() or line.startswith('#'): continue
            q=line.split()
            if len(q)<4: continue
            try:
                pos=int(float(q[1])); raw=float(q[-3]); norm=float(q[-2])
            except Exception:
                # handles textual header in XP/iHH12 norm output
                continue
            marker_id=str(q[0])
            idx=None
            # Best case: norm preserved a unique VCF marker ID.
            cand_idx=meta_by_id.get(marker_id)
            if cand_idx is not None and cand_idx not in used_meta and int(meta.loc[cand_idx,'POS'])==pos:
                idx=cand_idx
            else:
                # Robust fallback for '.'/duplicated IDs: consume the next unused template
                # record at this physical POS in template order.
                for j in pos_to_idx.get(pos,[]):
                    if j not in used_meta:
                        idx=j
                        break
            if idx is None:
                raise SystemExit(f'{a.stat} normalized marker ID={marker_id} at {chrom}:{pos} cannot be matched uniquely to meta/template {mp}')
            used_meta.add(idx)
            m=meta.loc[idx]
            w=(pos-1)//a.window_bp
            rr=float(m.rec_rate_per_bp) if 'rec_rate_per_bp' in meta.columns and np.isfinite(getattr(m,'rec_rate_per_bp',np.nan)) else r_at(chrom,pos)
            row={
                'CHROM':chrom,'POS':pos,'ID':str(q[0]),'slot_key':str(getattr(m,'slot_key',getattr(m,'key','NA'))),
                'marker_class':str(m.marker_class),'is_SNP':int(m.is_SNP),'is_SV':int(m.is_SV),
                'is_joint_anchor':int(getattr(m,'is_joint_anchor',0)),
                'focal_AF':float(m.focal_AF),'focal_MAF':float(m.focal_MAF),
                'ref_AF':float(getattr(m,'ref_AF',np.nan)) if str(getattr(m,'ref_AF','NA')) not in ('NA','nan') else np.nan,
                'ref_MAF':float(getattr(m,'ref_MAF',np.nan)) if str(getattr(m,'ref_MAF','NA')) not in ('NA','nan') else np.nan,
                'raw_score':raw,'norm_score':norm,'rec_rate_per_bp':rr,
                'density_total':int(dens_total.get(w,getattr(m,'density_total',0))),
                'density_snp_template':int(dens_snp.get(w,getattr(m,'density_snp',0))),
                'rep':a.rep,
                'PBS1':float(getattr(m,'PBS1',np.nan)) if str(getattr(m,'PBS1','NA')) not in ('NA','nan') else np.nan,
            }
            rows.append(row)

df=pd.DataFrame(rows)
if df.empty: raise SystemExit('no normalized rows parsed')
# Multiple rows at the same POS are allowed, but every parsed normalized row must map to
# a distinct template record.  Report how many template records were not represented;
# this can occur at edge/invalid sites depending on selscan, and is useful QC.
unmatched_meta=len(meta)-len(used_meta)
if unmatched_meta:
    print(f'WARNING {a.stat} {chrom}: {unmatched_meta} template markers were not represented in parsed normalized output',file=sys.stderr)
df['window_start']=((df.POS-1)//a.window_bp)*a.window_bp+1
df['window_end']=df.window_start+a.window_bp-1
op=Path(a.out_prefix); op.parent.mkdir(parents=True,exist_ok=True)
df.to_csv(str(op)+'.all_sites.tsv.gz',sep='\t',index=False,compression='gzip',na_rep='NA')

# Formal window calculation: STRICT SNP ONLY. This deliberately excludes SV/OTHER scores even though
# they were present in the selscan haplotype VCF. Primary metric mirrors norm --bp-win: fraction > +2.
sn=df[df.is_SNP==1].copy()
w=(sn.groupby(['CHROM','window_start','window_end','rep'],dropna=False)
   .agg(n_snp_scores=('norm_score','size'),
        frac_high=('norm_score',lambda x: float(np.mean(np.asarray(x,dtype=float)>=a.crit))),
        mean_score=('norm_score','mean'),max_score=('norm_score','max'),min_score=('norm_score','min'),
        density_total=('density_total','median'),density_snp_template=('density_snp_template','median'),
        rec_rate_per_bp=('rec_rate_per_bp','median')).reset_index())
w=w[w.n_snp_scores>=a.min_window_snp].copy()
w.to_csv(str(op)+'.windows.tsv.gz',sep='\t',index=False,compression='gzip',na_rep='NA')

sv=df[df.is_SV==1].copy()
sv.to_csv(str(op)+'.sv_sites.tsv.gz',sep='\t',index=False,compression='gzip',na_rep='NA')
j=sv[sv.is_joint_anchor==1].copy()
j.to_csv(str(op)+'.joint_sv_sites.tsv.gz',sep='\t',index=False,compression='gzip',na_rep='NA')
print(a.stat,'normalized sites',len(df),'SNP-only windows',len(w),'SV/core sites',len(sv),'joint anchors',len(j))
