#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd

p=argparse.ArgumentParser();p.add_argument('--result-dir',required=True);p.add_argument('--out-all',required=True);p.add_argument('--out-common',required=True);a=p.parse_args()
allm=None; common=None
stats=['xpehh','xpnsl','nsl','ihh12']
keys=['CHROM','POS','VAR_KEY']
for stat in stats:
    d=pd.read_csv(Path(a.result_dir)/f'{stat}.empirical.p.tsv',sep='\t')
    d['VAR_KEY']=d['slot_key'].astype(str)
    cols=keys+['focal_MAF','ref_MAF','norm_score','P_site_emp','frac_high','mean_score','n_snp_scores',
               'P_window_frac_emp','P_window_mean_emp','legacy_both_frac_top5','legacy_both_mean_top5']
    cols=[c for c in cols if c in d.columns]
    d=d[cols].copy()
    rename={c:f'{stat}_{c}' for c in cols if c not in keys}
    d=d.rename(columns=rename)
    allm=d if allm is None else allm.merge(d,on=keys,how='outer')
    common=d if common is None else common.merge(d,on=keys,how='inner')
for m in (allm,common):
    for stat in stats:
        for suffix in ['legacy_both_frac_top5','legacy_both_mean_top5']:
            c=f'{stat}_{suffix}'
            if c in m.columns: m[c]=m[c].fillna(False).astype(bool)
    m['K4_legacy_frac_top5']=sum(m[f'{s}_legacy_both_frac_top5'].astype(int) for s in stats)
allm.to_csv(a.out_all,sep='\t',index=False,na_rep='NA')
common.to_csv(a.out_common,sep='\t',index=False,na_rep='NA')
print('combined all SVs',len(allm),'strict four-statistic common SVs',len(common))
