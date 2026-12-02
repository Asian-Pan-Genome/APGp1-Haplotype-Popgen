#!/usr/bin/env python3
from __future__ import annotations
import math
import gzip
from pathlib import Path
import numpy as np


def parse_edges(s: str) -> np.ndarray:
    x=np.array([float(z) for z in s.split(',')],dtype=float)
    if len(x)<2 or np.any(np.diff(x)<=0):
        raise ValueError(f'bad edges: {s}')
    return x


def bin_value(x: float, edges: np.ndarray) -> int:
    if not np.isfinite(x) or x < edges[0]-1e-12 or x > edges[-1]+1e-12:
        return -1
    if x >= edges[-1]-1e-12:
        return len(edges)-2
    return int(np.searchsorted(edges,x,side='right')-1)


def quantile_edges(v, k: int):
    z=np.asarray(v,dtype=float)
    z=z[np.isfinite(z)]
    if len(z)==0 or k<=1:
        return np.array([-np.inf,np.inf])
    e=np.unique(np.quantile(z,np.linspace(0,1,k+1)))
    if len(e)<2:
        return np.array([-np.inf,np.inf])
    e[0]=-np.inf; e[-1]=np.inf
    return e


def qbin(x: float, edges) -> int:
    if not np.isfinite(x): return -1
    return int(np.searchsorted(edges,x,side='right')-1)


def load_fai_length(fai: str, chrom: str) -> int:
    with open(fai) as f:
        for line in f:
            q=line.split()
            if q and q[0]==chrom:
                return int(q[1])
    raise RuntimeError(f'{chrom} not found in {fai}')

def load_bedgraph_rate_map(path: str, chrom: str, length: int, unit: str):
    """
    Return (msprime.RateMap, positions, rates) with complete chromosome coverage.

    Rules:
      1. Internal gaps are NOT allowed and will raise an error.
      2. A terminal gap at chromosome start is padded with the first observed rate.
      3. A terminal gap at chromosome end is padded with the last observed rate.
      4. Overlapping intervals are trimmed to avoid duplicated coverage.
    """
    import msprime

    def conv(x):
        # 1 cM/Mb = 1e-8 per bp per generation.
        return x * 1e-8 if unit == 'cM_Mb' else x

    iv = []

    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
    
            q = line.split()
    
            if len(q) < 4 or q[0] != chrom:
                continue
    
            # --------------------------------------------------
            # Input recombination map is 1-based inclusive.
            #
            # Example:
            #   197025 197037
            #   197038 204247
            #
            # Convert to 0-based half-open:
            #   197024 197037
            #   197037 204247
            # --------------------------------------------------
    
            raw_s = int(float(q[1]))
            raw_e = int(float(q[2]))
    
            s = raw_s - 1
            e = raw_e
    
            s = max(0, s)
            e = min(length, e)
    
            r = conv(float(q[3]))
    
            if not np.isfinite(r) or r < 0:
                raise RuntimeError(
                    f'invalid recombination rate on {chrom}: '
                    f'{raw_s}-{raw_e}, rate={r}'
                )
    
            if e > s:
                iv.append((s, e, r))

    iv.sort()

    if not iv:
        raise RuntimeError(
            f'no recombination records for {chrom} in {path}'
        )

    pos = [0.0]
    rates = []

    # ---------------------------------------------------------
    # 1. Pad chromosome-start terminal gap using first rate
    # ---------------------------------------------------------
    first_s, first_e, first_r = iv[0]

    if first_s > 0:
        print(
            f'[recomb-map] {chrom}: padding START gap '
            f'0-{first_s} with first rate={first_r:.6g}'
        )

        rates.append(float(first_r))
        pos.append(float(first_s))

    cur = first_s
    last_rate = first_r

    # ---------------------------------------------------------
    # 2. Add observed intervals.
    #    Internal gaps remain fatal.
    # ---------------------------------------------------------
    for s, e, r in iv:

        # Interval overlaps previous interval:
        # trim already-covered part.
        if s < cur:
            if e <= cur:
                continue
            s = cur

        # This is a TRUE INTERNAL GAP.
        if s > cur:
            gap_size = s - cur
        
            # Explicitly allow the known chr13 map gap.
            # Fill it using the mean of the two flanking rates.
            if (
                chrom == "chr13"
                and cur == 1027965
                and s == 9261481
            ):
                gap_rate = (float(last_rate) + float(r)) / 2.0
        
                print(
                    f"[recomb-map] {chrom}: filling known INTERNAL gap "
                    f"{cur}-{s} (size={gap_size} bp) "
                    f"with mean flanking rate={gap_rate:.6g}"
                )
        
                rates.append(gap_rate)
                pos.append(float(s))
        
                cur = s
        
            else:
                raise RuntimeError(
                    f"unexpected internal recombination map gap on {chrom}: "
                    f"{cur}-{s} (size={gap_size} bp)"
                )
        rates.append(float(r))
        pos.append(float(e))

        cur = e
        last_rate = r

    # ---------------------------------------------------------
    # 3. Pad chromosome-end terminal gap using last rate
    # ---------------------------------------------------------
    if cur < length:
        print(
            f'[recomb-map] {chrom}: padding END gap '
            f'{cur}-{length} with last rate={last_rate:.6g}'
        )

        rates.append(float(last_rate))
        pos.append(float(length))

        cur = length

    # Safety checks
    if pos[0] != 0.0:
        raise RuntimeError(
            f'RateMap for {chrom} does not start at 0'
        )

    if pos[-1] != float(length):
        raise RuntimeError(
            f'RateMap for {chrom} ends at {pos[-1]}, '
            f'expected {length}'
        )

    if len(rates) != len(pos) - 1:
        raise RuntimeError(
            f'RateMap malformed for {chrom}: '
            f'{len(pos)} positions but {len(rates)} rates'
        )

    if np.any(np.diff(np.asarray(pos)) <= 0):
        raise RuntimeError(
            f'non-increasing RateMap positions on {chrom}'
        )

    return (
        msprime.RateMap(
            position=np.asarray(pos, dtype=float),
            rate=np.asarray(rates, dtype=float)
        ),
        np.asarray(pos, dtype=float),
        np.asarray(rates, dtype=float)
    )
#    return msprime.RateMap(position=pos,rate=rates), np.array(pos), np.array(rates)


def local_rate(pos1: int, positions, rates) -> float:
    x=max(0,float(pos1-1))
    i=int(np.searchsorted(positions,x,side='right')-1)
    i=max(0,min(i,len(rates)-1))
    return float(rates[i])


def genetic_cm(pos1: int, positions, rates) -> float:
    x=max(0.0,min(float(pos1-1),float(positions[-1])))
    # cumulative integral of per-bp rates, converted Morgans -> cM
    widths=np.diff(positions)
    cum=np.concatenate([[0.0],np.cumsum(widths*rates)])
    i=int(np.searchsorted(positions,x,side='right')-1)
    i=max(0,min(i,len(rates)-1))
    m=cum[i] + (x-positions[i])*rates[i]
    return float(m*100.0)


def canonical_key(chrom,pos,ref,alt):
    return f'{chrom}:{int(pos)}:{ref}:{alt}'
