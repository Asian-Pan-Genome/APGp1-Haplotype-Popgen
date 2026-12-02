#!/usr/bin/env python3
import argparse, glob, gzip, shutil
from pathlib import Path
p=argparse.ArgumentParser(); p.add_argument('--inputs',required=True); p.add_argument('--out',required=True); a=p.parse_args()
fs=sorted(glob.glob(a.inputs))
if not fs: raise SystemExit('no inputs: '+a.inputs)
Path(a.out).parent.mkdir(parents=True,exist_ok=True)
with gzip.open(a.out,'wt') as o:
    first=True
    for f in fs:
        with gzip.open(f,'rt') if f.endswith('.gz') else open(f) as x:
            for i,line in enumerate(x):
                if i==0 and not first: continue
                o.write(line)
        first=False
print('merged',len(fs),'files ->',a.out)
