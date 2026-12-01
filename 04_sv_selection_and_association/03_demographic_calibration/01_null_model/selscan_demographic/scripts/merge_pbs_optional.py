#!/usr/bin/env python3
import argparse,pandas as pd
p=argparse.ArgumentParser();p.add_argument('--selscan',required=True);p.add_argument('--pbs',required=True);p.add_argument('--out',required=True);a=p.parse_args()
s=pd.read_csv(a.selscan,sep='\t'); b=pd.read_csv(a.pbs,sep='\t')
# PBS v2 annotated/result tables use Chromo/Position; tolerate CHROM/POS as well.
cc='CHROM' if 'CHROM' in b.columns else ('Chromo' if 'Chromo' in b.columns else None)
pc='POS' if 'POS' in b.columns else ('Position' if 'Position' in b.columns else None)
if cc is None or pc is None: raise SystemExit('PBS table lacks CHROM/POS or Chromo/Position')
b=b.rename(columns={cc:'CHROM',pc:'POS'})
keep=['CHROM','POS']+[c for c in ['PBS_obs','PBS1','P_emp','qvalue','Q_storey','Q_BH','match_level'] if c in b.columns]
b=b[keep].drop_duplicates(['CHROM','POS'])
m=s.merge(b,on=['CHROM','POS'],how='left')
m.to_csv(a.out,sep='\t',index=False,na_rep='NA')
print('selscan common SV',len(s),'PBS matched',m[keep[2]].notna().sum() if len(keep)>2 else 0)
