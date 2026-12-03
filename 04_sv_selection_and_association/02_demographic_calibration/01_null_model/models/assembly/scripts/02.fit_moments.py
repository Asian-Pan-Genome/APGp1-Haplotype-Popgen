#!/usr/bin/env python3
"""Fit population-history parameters to an observed SFS using moments.

The input Demes YAML supplies the population structure and initial values.
The options YAML supplies parameter bounds and constraints. Optimization uses
the mutation rate scaled by callable sequence length (uL).
"""
import argparse, pathlib, numpy as np, moments

p=argparse.ArgumentParser()
p.add_argument("--sfs", required=True)
p.add_argument("--model", required=True)
p.add_argument("--options", required=True)
p.add_argument("--uL", type=float, required=True)
p.add_argument("--perturb", type=float, default=2)
p.add_argument("--maxiter", type=int, default=2000)
p.add_argument("--seed", type=int, required=True)
p.add_argument("--outdir", required=True)
a=p.parse_args()

# Keep each optimization run reproducible.
np.random.seed(a.seed)
od=pathlib.Path(a.outdir); od.mkdir(parents=True, exist_ok=True)
fs=moments.Spectrum.from_file(a.sfs)
yaml_out=od/"best_fit.yaml"
# Optimize in log-parameter space using the original L-BFGS-B settings.
with open(od/"optimizer.log","w") as stream:
    names, vals, obj = moments.Demes.Inference.optimize(
        a.model, a.options, fs,
        uL=a.uL, maxiter=a.maxiter, perturb=a.perturb,
        log=True, method="lbfgsb", verbose=10,
        output_stream=stream, output=str(yaml_out), overwrite=True
    )
# Record fitted values, the objective, log-likelihood and seed.
with open(od/"fit.tsv","w") as o:
    o.write("parameter\tvalue\n")
    for n,v in zip(names, vals): o.write(f"{n}\t{v:.12g}\n")
    o.write(f"objective\t{obj:.12g}\n")
    o.write(f"log_likelihood\t{-obj:.12g}\n")
    o.write(f"seed\t{a.seed}\n")
