#!/usr/bin/env python3
import argparse, subprocess, hashlib, sys

p=argparse.ArgumentParser()
p.add_argument('--a',required=True); p.add_argument('--b',required=True); p.add_argument('--bcftools',default='bcftools'); p.add_argument('--label',default='VCF pair')
a=p.parse_args()

def digest(path):
    cmd=[a.bcftools,'query','-f','%CHROM\t%POS\t%REF\t%ALT\n',path]
    cp=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    h=hashlib.sha256(); n=0
    for chunk in iter(lambda: cp.stdout.read(1024*1024),b''):
        h.update(chunk); n += chunk.count(b'\n')
    err=cp.stderr.read().decode(errors='replace'); rc=cp.wait()
    if rc!=0:
        sys.stderr.write(err); raise SystemExit(f'bcftools query failed: {path}')
    return h.hexdigest(),n
ha,na=digest(a.a); hb,nb=digest(a.b)
if ha!=hb or na!=nb:
    raise SystemExit(f'ERROR {a.label}: marker sets differ\nA={a.a}\nB={a.b}\nA_n={na} B_n={nb}\nA_sha={ha}\nB_sha={hb}')
print(f'OK {a.label}: {na} identical CHROM/POS/REF/ALT records')
