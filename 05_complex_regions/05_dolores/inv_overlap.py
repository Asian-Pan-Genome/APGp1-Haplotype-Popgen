#!/usr/bin/env python3
"""
Are DoLoReS signals enriched in inversions?

Biology: in an inversion heterozygote, crossovers inside the inverted segment
produce unbalanced gametes, so recombination between the two arrangements is
suppressed (gene conversion and double crossovers still exchange some material,
mostly away from the breakpoints). The inverted arrangement then behaves as a
clade that persists across the inversion -- the long-span signal DoLoReS scores.
Short inversions cannot produce a detectable excess when typical clade spans are
tens of kb, so signal should strengthen with inversion length.

Two tests, per dataset, per inversion set, per threshold:

1. Clade level, conditioned on where DoLoReS could test.
   Each tested clade is classified as significant or not, and as overlapping an
   inversion or not; Fisher's exact test (one-sided, enrichment) on the 2x2 table.
   Because the comparison set is the tested clades themselves, SNP density,
   mappability, masked map gaps and the mutation filter are controlled for
   automatically. Clades are nested and overlap, so they are not independent: read
   the odds ratio as the effect size and treat the p-value as anti-conservative.

2. Region level -- the primary test.
   Significant clades are merged into regions (overlapping clades -> one region),
   which are approximately independent units. Statistic: number of regions
   overlapping at least one inversion. Null: each region is moved, length
   preserved, to the start of a randomly chosen tested clade on the same
   chromosome, so positions are drawn where DoLoReS actually tested and in
   proportion to testing density. Empirical p = (1 + #{null >= obs}) / (1 + N).

Overlap test is O((n + m) log m) per chromosome: with inversions sorted by start
and a running maximum of their ends, interval [s, e) overlaps some inversion iff
the largest end among inversions starting before e exceeds s -- one binary search
per query, vectorised, so 10^4 permutations cost seconds.
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

AUTOSOMES = [f"chr{c}" for c in range(1, 23)]


def norm_chrom(c):
    c = str(c).strip()
    return c if c.startswith("chr") else "chr" + c


def load_dolores(stage, s):
    parts = []
    for c in range(1, 23):
        f = f"{stage}/{s}/{s}_chr{c}_output/{s}_chr{c}_output.csv"
        if os.path.exists(f) and os.path.getsize(f) > 0:
            d = pd.read_csv(f, usecols=["start", "end", "cladesize",
                                        "nlog10p_test1", "nlog10p_test2"])
            d["chrom"] = f"chr{c}"
            parts.append(d)
    if not parts:
        return None
    d = pd.concat(parts, ignore_index=True)
    for t in ("nlog10p_test1", "nlog10p_test2"):
        d[t] = pd.to_numeric(d[t], errors="coerce")
    return d.dropna(subset=["nlog10p_test1", "nlog10p_test2"])


def load_inv(path, cchrom, cstart, cend, clen, caf):
    raw = pd.read_csv(path, sep="\t", dtype=str)
    col = lambda i: raw.iloc[:, i - 1]
    inv = pd.DataFrame({"chrom": col(cchrom).map(norm_chrom)})
    inv["start"] = pd.to_numeric(col(cstart), errors="coerce")
    lens = pd.to_numeric(col(clen), errors="coerce") if clen > 0 else None
    inv["end"] = (pd.to_numeric(col(cend), errors="coerce") if cend > 0
                  else inv["start"] + lens)
    if inv["start"].isna().all() or inv["end"].isna().all():
        sys.exit(f"ERROR: {path}: start/end columns are not numeric -- check --cols. "
                 f"Header is: {list(raw.columns[:7])}")
    inv = inv.dropna(subset=["start", "end"])
    lo = np.minimum(inv.start, inv.end)
    hi = np.maximum(inv.start, inv.end)
    inv["start"], inv["end"] = lo, hi
    inv["length"] = inv.end - inv.start
    inv["af"] = (pd.to_numeric(col(caf), errors="coerce").loc[inv.index]
                 if caf > 0 else np.nan)
    used = [raw.columns[i - 1] for i in (cchrom, cstart, cend, clen, caf) if i > 0]
    return inv[inv.chrom.isin(AUTOSOMES)].reset_index(drop=True), used


def build_index(inv):
    idx = {}
    for c, g in inv.groupby("chrom"):
        g = g.sort_values("start")
        idx[c] = (g.start.to_numpy(), np.maximum.accumulate(g.end.to_numpy()))
    return idx


def any_overlap(qs, qe, ix):
    s, pmax = ix
    k = np.searchsorted(s, qe, side="left")      # inversions starting before qe
    out = np.zeros(qs.shape, dtype=bool)
    m = k > 0
    out[m] = pmax[k[m] - 1] > qs[m]
    return out


def clade_overlap(d, idx):
    ov = np.zeros(len(d), dtype=bool)
    for c, g in d.groupby("chrom"):
        if c in idx:
            ov[g.index.to_numpy()] = any_overlap(g.start.to_numpy(),
                                                  g.end.to_numpy(), idx[c])
    return ov


def merge_regions(sig):
    out = []
    for c, g in sig.groupby("chrom", sort=False):
        cur = None
        for r in g.sort_values("start").itertuples(index=False):
            if cur is None or r.start > cur["end"]:
                if cur is not None:
                    out.append(cur)
                cur = dict(chrom=c, start=r.start, end=r.end, n_clades=1,
                           max_t2=r.nlog10p_test2, peak_size=r.cladesize)
            else:
                cur["end"] = max(cur["end"], r.end)
                cur["n_clades"] += 1
                if r.nlog10p_test2 > cur["max_t2"]:
                    cur["max_t2"], cur["peak_size"] = r.nlog10p_test2, r.cladesize
        if cur is not None:
            out.append(cur)
    return pd.DataFrame(out)


def perm_test(R, d, idx, nperm, rng):
    obs = 0
    null = np.zeros(nperm, dtype=np.int64)
    for c, g in R.groupby("chrom"):
        if c not in idx:
            continue
        s, e = g.start.to_numpy(), g.end.to_numpy()
        obs += int(any_overlap(s, e, idx[c]).sum())
        anchors = d.loc[d.chrom == c, "start"].to_numpy()
        A = rng.choice(anchors, size=(nperm, len(s)))
        E = A + (e - s)[None, :]
        null += any_overlap(A.ravel(), E.ravel(), idx[c]).reshape(nperm, len(s)).sum(1)
    return obs, null, (1 + int((null >= obs).sum())) / (1 + nperm)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", nargs="+", required=True)
    ap.add_argument("--inv", nargs="+", required=True)
    ap.add_argument("--sets", nargs="+", default=["LR"])
    ap.add_argument("--thr", nargs="+", type=float, default=[12.0, 8.0],
                    help="-log10 p thresholds; clade significant if BOTH tests exceed it")
    ap.add_argument("--cols", default="1,2,3,5,6",
                    help="1-based chrom,start,end,length,AF columns in the INV file; "
                         "end=0 derives end from start+length")
    ap.add_argument("--nhap", type=int, default=194)
    ap.add_argument("--perm", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default="inv_overlap")
    args = ap.parse_args()

    cchrom, cstart, cend, clen, caf = map(int, args.cols.split(","))
    rng = np.random.default_rng(args.seed)
    os.makedirs(args.out, exist_ok=True)

    invs = {}
    for p in args.inv:
        inv, used = load_inv(p, cchrom, cstart, cend, clen, caf)
        tag = os.path.basename(p).replace(".tsv", "")
        invs[tag] = inv
        print(f"{tag}: {len(inv)} autosomal inversions, "
              f"length {inv.length.median():,.0f} bp median, "
              f"{inv.length.sum()/1e6:.1f} Mb total | columns used {used}")
        print(inv.head(3)[["chrom", "start", "end", "length", "af"]].to_string(index=False))
        print()

    for stage in args.stage:
        for s in args.sets:
            d = load_dolores(stage, s)
            print("=" * 92)
            if d is None:
                print(f"{stage} | {s}: no results")
                continue
            nchr = d.chrom.nunique()
            print(f"{stage} | {s} | {nchr}/22 chromosomes | {len(d):,} tested clades")
            if nchr < 22:
                print("  (partial: the null uses only the chromosomes present, so the "
                      "test stays valid, but power is reduced)")
            print(f"{'inversions':30s} {'thr':>4s} {'sig':>6s} {'%sig_ov':>8s} "
                  f"{'%all_ov':>8s} {'OR':>6s} {'p_clade':>9s} | {'regions':>7s} "
                  f"{'ov':>3s} {'null':>6s} {'p_region':>9s}")

            for tag, inv in invs.items():
                idx = build_index(inv)
                ov = clade_overlap(d.reset_index(drop=True), idx)
                dd = d.reset_index(drop=True)
                for thr in args.thr:
                    sig = ((dd.nlog10p_test1 > thr) & (dd.nlog10p_test2 > thr)).to_numpy()
                    a, b = int((sig & ov).sum()), int((sig & ~ov).sum())
                    c_, e_ = int((~sig & ov).sum()), int((~sig & ~ov).sum())
                    OR, p1 = fisher_exact([[a, b], [c_, e_]], alternative="greater") \
                        if (a + b) > 0 else (np.nan, np.nan)
                    R = merge_regions(dd[sig]) if sig.any() else pd.DataFrame()
                    if len(R):
                        obs, null, p2 = perm_test(R, dd, idx, args.perm, rng)
                        nm = null.mean()
                    else:
                        obs, nm, p2 = 0, np.nan, np.nan
                    print(f"{tag:30s} {thr:4g} {a+b:6d} "
                          f"{100*a/max(a+b,1):7.1f}% {100*ov.mean():7.1f}% "
                          f"{OR:6.2f} {p1:9.2e} | {len(R):7d} {obs:3d} {nm:6.2f} {p2:9.2e}")

                    if len(R) and thr == args.thr[0]:
                        rows = []
                        for r in R.itertuples(index=False):
                            hit = inv[(inv.chrom == r.chrom) & (inv.start < r.end)
                                      & (inv.end > r.start)]
                            f = r.peak_size / args.nhap
                            for h in (hit.itertuples(index=False) if len(hit) else [None]):
                                rows.append(dict(
                                    chrom=r.chrom, reg_start=r.start, reg_end=r.end,
                                    n_clades=r.n_clades, max_t2=round(r.max_t2, 2),
                                    peak_cladesize=r.peak_size, peak_freq=round(f, 3),
                                    inv_start=h.start if h else "",
                                    inv_end=h.end if h else "",
                                    inv_len=h.length if h else "",
                                    inv_af=round(h.af, 3) if h and not pd.isna(h.af) else "",
                                    freq_match=(round(min(abs(f - h.af), abs(f - (1 - h.af))), 3)
                                                if h and not pd.isna(h.af) else "")))
                        fn = (f"{args.out}/{os.path.basename(stage.rstrip('/'))}_{s}_"
                              f"{tag}_thr{thr:g}.csv")
                        pd.DataFrame(rows).to_csv(fn, index=False)
            print()

    print("columns: sig = clades passing both tests | %sig_ov / %all_ov = share of "
          "significant / of all tested clades overlapping an inversion | OR, p_clade = "
          "Fisher one-sided | regions = merged significant regions, ov = how many touch "
          "an inversion, null = mean under permutation, p_region = empirical")
    print(f"per-region detail at thr {args.thr[0]:g}: {args.out}/  "
          "(freq_match = |clade frequency - inversion AF or 1-AF|; near 0 means the "
          "clade looks like the inverted arrangement itself)")


if __name__ == "__main__":
    main()
