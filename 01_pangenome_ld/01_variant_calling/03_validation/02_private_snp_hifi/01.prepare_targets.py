#!/usr/bin/env python3
import argparse,gzip,hashlib,os,sys

def dose(gt):
    a=gt.replace("|","/").split("/")
    if len(a)!=2 or "." in a: return None
    try: a=[int(x) for x in a]
    except: return None
    if any(x not in (0,1) for x in a): return None
    return sum(a)

ap=argparse.ArgumentParser()
ap.add_argument("--samples",required=True)
ap.add_argument("--out-root",required=True)
ap.add_argument("--chrom",required=True)
ap.add_argument("--set-name",choices=["PRIVATE","SHARED"],required=True)
ap.add_argument("--mode",choices=["all","primary"],required=True)
a=ap.parse_args()

samples=[x.strip() for x in open(a.samples) if x.strip()]
ns=len(samples); handles={}
header="SET\tSITE\tCHROM\tPOS\tREF\tALT\tPGT\tPDOSE\tAC\tAN\tMAC\tMAF\tPRIMARY\n"

def handle(s):
    if s not in handles:
        d=os.path.join(a.out_root,a.set_name.lower(),s); os.makedirs(d,exist_ok=True)
        h=gzip.open(os.path.join(d,f"{a.chrom}.targets.tsv.gz"),"wt")
        h.write(header); handles[s]=h
    return handles[s]

nsite=nrow=0
for ln,line in enumerate(sys.stdin,1):
    f=line.rstrip("\n").split("\t")
    if len(f)!=4+ns:
        raise SystemExit(f"line {ln}: expected {4+ns} fields, got {len(f)}")
    chrom,pos,ref,alt=f[:4]
    if chrom!=a.chrom or ref.upper() not in "ACGT" or alt.upper() not in "ACGT" or len(ref)!=1 or len(alt)!=1:
        continue
    carriers=[]; ac=an=0
    for s,gt in zip(samples,f[4:]):
        d=dose(gt)
        if d is None: continue
        an+=2; ac+=d
        if d>0: carriers.append((s,gt,d))
    if not carriers or an==0: continue
    mac=min(ac,an-ac); maf=mac/an
    site=f"{chrom}:{pos}:{ref}:{alt}"
    primary=carriers[int(hashlib.md5(site.encode()).hexdigest(),16)%len(carriers)]
    selected=carriers if a.mode=="all" else [primary]
    for s,gt,d in selected:
        handle(s).write(f"{a.set_name}\t{site}\t{chrom}\t{pos}\t{ref}\t{alt}\t{gt}\t{d}\t{ac}\t{an}\t{mac}\t{maf:.10g}\t{1 if s==primary[0] else 0}\n")
        nrow+=1
    nsite+=1
for h in handles.values(): h.close()
print(f"{a.set_name}\t{a.chrom}\tsites={nsite}\trows={nrow}",file=sys.stderr)
