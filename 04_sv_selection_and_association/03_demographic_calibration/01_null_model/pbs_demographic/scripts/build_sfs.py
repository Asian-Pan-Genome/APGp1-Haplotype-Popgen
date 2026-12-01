#!/usr/bin/env python3
import argparse, moments

p=argparse.ArgumentParser()
p.add_argument("--vcf-dir", required=True)
p.add_argument("--popfile", required=True)
p.add_argument("--pops", nargs=3, required=True)
p.add_argument("--projection", type=int, required=True)
p.add_argument("--chroms", nargs="+", required=True)
p.add_argument("--out", required=True)
a=p.parse_args()

sizes={x:a.projection for x in a.pops}
total=None
for c in a.chroms:
    f=f"{a.vcf_dir}/{c}.vcf.gz"
    print("SFS", c, flush=True)
    fs=moments.Spectrum.from_vcf(
        f, pop_file=a.popfile, pops=a.pops,
        sample_sizes=sizes, folded=True
    )
    fs.pop_ids=list(a.pops)
    total=fs if total is None else total+fs
total.pop_ids=list(a.pops)
total.to_file(a.out)
print("pop_ids", total.pop_ids)
print("sample_sizes", total.sample_sizes)
print("segregating_sites", total.S())
