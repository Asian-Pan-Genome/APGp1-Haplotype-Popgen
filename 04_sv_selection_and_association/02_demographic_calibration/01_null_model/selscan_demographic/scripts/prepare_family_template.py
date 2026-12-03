#!/usr/bin/env python3
from __future__ import annotations
import argparse, subprocess, sys, gzip
from pathlib import Path
import pandas as pd
import numpy as np

p=argparse.ArgumentParser(description='Prepare observed marker template for one family (XP or within-pop).')
p.add_argument('--family',choices=['xp','within'],required=True)
p.add_argument('--focal-vcf',required=True)
p.add_argument('--ref-vcf')
p.add_argument('--chrom',required=True)
p.add_argument('--bcftools',default='bcftools')
p.add_argument('--maf',type=float,required=True)
p.add_argument('--sv-min-bp',type=int,default=50)
p.add_argument('--window-bp',type=int,default=100000)
p.add_argument('--out',required=True)
a=p.parse_args()
if a.family=='xp' and not a.ref_vcf:
    raise SystemExit('--ref-vcf required for XP family')


def query(vcf):
    # Recompute AF/MAF from the samples actually present in this population VCF.
    # This avoids relying on stale INFO tags after subsetting.
    cmd=(f"{a.bcftools} +fill-tags '{vcf}' -Ou -- -t AF,MAF | "
         f"{a.bcftools} query -f '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\t%INFO/AF\\t%INFO/MAF\\t%INFO/SVTYPE\\n'")
    cp=subprocess.run(cmd,shell=True,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    if cp.returncode!=0:
        sys.stderr.write(cp.stderr)
        raise SystemExit(f'bcftools failed for {vcf}')
    rows=[]
    for line in cp.stdout.splitlines():
        q=line.rstrip().split('\t')
        if len(q)<8: continue
        chrom,pos,vid,ref,alt,af,maf,svtype=q[:8]
        if chrom!=a.chrom: continue
        if ',' in alt:
            raise SystemExit(f'multiallelic site in selscan input: {chrom}:{pos} {ref}>{alt}')
        try:
            afv=float(af.split(',')[0]); mafv=float(maf.split(',')[0])
        except Exception:
            raise SystemExit(f'cannot parse AF/MAF at {chrom}:{pos} in {vcf}; AF={af} MAF={maf}')
        rows.append((chrom,int(pos),vid,ref,alt,afv,mafv,svtype))
    d=pd.DataFrame(rows,columns=['CHROM','POS','ID','REF','ALT','AF','MAF','SVTYPE'])
    if d.empty: raise SystemExit(f'no variants found in {vcf} for {a.chrom}')
    # Multiple biallelic records may legitimately share one physical POS in a SNP+SV VCF
    # (for example, one SNP and one sequence-resolved SV anchored at the same base).
    # selscan/norm can retain these as distinct markers when their IDs/alleles differ.
    # Keep such co-located records in the observed template; the neutral simulation will
    # assign each template slot to a distinct neutral surrogate site in the same local window.
    # Only an EXACT duplicated marker record is considered an input error.
    dup_exact=d.duplicated(subset=['CHROM','POS','REF','ALT'],keep=False)
    if dup_exact.any():
        ex=d.loc[dup_exact].head(10)
        raise SystemExit('exact duplicate CHROM/POS/REF/ALT records are not supported; deduplicate the VCF first:\n'+ex.to_string(index=False))
    return d


def classify(ref,alt,svtype):
    bases=set('ACGTN')
    if len(ref)==1 and len(alt)==1 and ref.upper() in bases and alt.upper() in bases and not (alt.startswith('<') or '[' in alt or ']' in alt):
        return 'SNP'
    if svtype not in (None,'','.','NA'):
        return 'SV'
    if alt.startswith('<') or '[' in alt or ']' in alt:
        return 'SV'
    # sequence-resolved insertion/deletion/complex allele
    span=max(len(ref),len(alt),abs(len(ref)-len(alt)))
    if span>=a.sv_min_bp:
        return 'SV'
    return 'OTHER'

f=query(a.focal_vcf)
f=f.rename(columns={'AF':'focal_AF','MAF':'focal_MAF'})
f['marker_class']=[classify(str(r.REF),str(r.ALT),str(r.SVTYPE)) for _,r in f.iterrows()]
f['is_SNP']=(f.marker_class=='SNP').astype(int)
f['is_SV']=(f.marker_class=='SV').astype(int)
f['key']=[f'{r.CHROM}:{int(r.POS)}:{r.REF}:{r.ALT}' for _,r in f.iterrows()]

if a.family=='xp':
    r=query(a.ref_vcf).rename(columns={'AF':'ref_AF','MAF':'ref_MAF'})
    keycols=['CHROM','POS','REF','ALT']
    if len(f)!=len(r) or not f[keycols].reset_index(drop=True).equals(r[keycols].reset_index(drop=True)):
        # show first mismatch
        n=min(len(f),len(r)); bad=None
        for i in range(n):
            if tuple(f.loc[i,keycols])!=tuple(r.loc[i,keycols]): bad=i; break
        raise SystemExit(f'XP focal/ref marker mismatch: focal={len(f)} ref={len(r)} first_bad={bad}')
    f['ref_AF']=r.ref_AF.values; f['ref_MAF']=r.ref_MAF.values
else:
    f['ref_AF']=np.nan; f['ref_MAF']=np.nan

# IMPORTANT: selscan v2.0.0 handles --maf differently for XP and within-population scans.
#
#   XP-EHH / XP-nSL:
#     The low-frequency prefilter in selscan-main.cpp is disabled/commented out
#     ("Filtering kills power for XP stats"), and calc_xpihh() has no core-MAF
#     check. Therefore low focal-MAF loci can remain in the XP haplotype marker
#     set and can appear in the XP output. To reproduce the observed v2.0 scan,
#     KEEP THE FULL XP INPUT MARKER SET here.
#
#   nSL / iHH12:
#     With no --keep-low-freq, SKIP is on by default and low-frequency variants
#     are removed from the effective haplotype marker set. For the within-family
#     neutral template we therefore keep only focal MAF >= --maf.
#
# Do not silently force a focal MAF>=0.05 rule onto XP: doing so makes the XP
# normalized output impossible to map back to the template (the V2.2 bug).
input_markers=len(f)
if a.family=='xp':
    removed_low_maf=0
    maf_policy='XP_KEEP_ALL_INPUT_v2.0'
else:
    low_mask=f.focal_MAF < a.maf-1e-8
    removed_low_maf=int(low_mask.sum())
    f=f.loc[~low_mask].copy().reset_index(drop=True)
    maf_policy=f'WITHIN_EFFECTIVE_MAF_GE_{a.maf:g}'
    if f.empty:
        raise SystemExit(f'no effective within-family markers remain after focal MAF >= {a.maf} filtering in {a.focal_vcf}')

f['window_start']=((f.POS-1)//a.window_bp)*a.window_bp+1
f['window_end']=f.window_start+a.window_bp-1
cols=['CHROM','POS','ID','REF','ALT','key','marker_class','is_SNP','is_SV','focal_AF','focal_MAF','ref_AF','ref_MAF','window_start','window_end']
out=Path(a.out); out.parent.mkdir(parents=True,exist_ok=True)
f[cols].to_csv(out,sep='\t',index=False,compression='gzip')
qc=out.with_suffix('').with_suffix('.qc.txt') if str(out).endswith('.tsv.gz') else Path(str(out)+'.qc.txt')
with open(qc,'w') as o:
    o.write(f'family\t{a.family}\nchrom\t{a.chrom}\n')
    o.write(f'input_markers\t{input_markers}\n')
    o.write(f'maf_policy\t{maf_policy}\n')
    o.write(f'removed_focal_MAF_lt_{a.maf:g}\t{removed_low_maf}\n')
    o.write(f'template_markers\t{len(f)}\n')
    o.write(f'SNP\t{int((f.marker_class=="SNP").sum())}\nSV\t{int((f.marker_class=="SV").sum())}\nOTHER\t{int((f.marker_class=="OTHER").sum())}\n')
    o.write(f'focal_MAF_min\t{f.focal_MAF.min()}\nfocal_MAF_median\t{f.focal_MAF.median()}\n')
    if a.family=='xp':
        o.write(f'ref_MAF_min\t{f.ref_MAF.min()}\nref_MAF_median\t{f.ref_MAF.median()}\n')
print(a.family,a.chrom,'input',input_markers,'maf_policy',maf_policy,'removed_low_MAF',removed_low_maf,'template',len(f),'SNP',int((f.marker_class=='SNP').sum()),'SV',int((f.marker_class=='SV').sum()),'OTHER',int((f.marker_class=='OTHER').sum()))
