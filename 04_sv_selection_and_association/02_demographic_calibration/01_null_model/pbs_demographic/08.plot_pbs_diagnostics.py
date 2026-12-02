#!/usr/bin/env python3
import argparse
from pathlib import Path
import math
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def finite_series(x):
    x = np.asarray(x, dtype=float)
    return x[np.isfinite(x)]


def load_inputs(obs_file, null_file):
    obs = pd.read_csv(obs_file, sep='\t', na_values=['NA'])
    need_obs = {'PBS_obs', 'P_emp', 'maf_bin', 'r_bin', 'match_level'}
    miss = need_obs - set(obs.columns)
    if miss:
        raise ValueError(f'Observed file missing columns: {sorted(miss)}')

    # Only sites that actually entered empirical-P calibration.
    obs = obs[
        np.isfinite(obs['PBS_obs']) &
        np.isfinite(obs['P_emp']) &
        (obs['match_level'] != 'unmatched')
    ].copy()

    null = pd.read_csv(
        null_file,
        sep='\t',
        usecols=['PBS1', 'maf_bin', 'r_bin']
    )
    null = null[np.isfinite(null['PBS1'])].copy()
    null['maf_bin'] = null['maf_bin'].astype(int)
    null['r_bin'] = null['r_bin'].astype(int)

    obs['maf_bin'] = obs['maf_bin'].astype(int)
    obs['r_bin'] = obs['r_bin'].astype(int)
    return obs, null


def build_matched_null(obs, null, per_obs=100, seed=260823):
    """
    Build a neutral PBS sample whose MAF/r-bin composition mirrors the observed set.
    The matching rule follows the match_level used by empirical_p.py.
    """
    rng = np.random.default_rng(seed)

    exact = {
        (int(m), int(r)): g['PBS1'].to_numpy(dtype=float)
        for (m, r), g in null.groupby(['maf_bin', 'r_bin'], sort=False)
    }
    by_maf = {
        int(m): g['PBS1'].to_numpy(dtype=float)
        for m, g in null.groupby('maf_bin', sort=False)
    }
    all_null = null['PBS1'].to_numpy(dtype=float)

    pieces = []
    piece_bins = []
    for row in obs.itertuples(index=False):
        level = row.match_level
        m = int(row.maf_bin)
        r = int(row.r_bin)

        if level == 'MAF+rbin':
            arr = exact.get((m, r), None)
        elif level == 'MAF_only':
            arr = by_maf.get(m, None)
        else:
            arr = all_null

        if arr is None or len(arr) == 0:
            continue

        idx = rng.integers(0, len(arr), size=per_obs)
        pieces.append(arr[idx])
        piece_bins.append(np.full(per_obs, m, dtype=int))

    if not pieces:
        raise RuntimeError('Could not construct matched neutral sample.')
    return pd.DataFrame({
        'PBS1': np.concatenate(pieces),
        'maf_bin': np.concatenate(piece_bins),
    })


def savefig(fig, base):
    fig.savefig(str(base) + '.png', dpi=300, bbox_inches='tight')
    fig.savefig(str(base) + '.pdf', bbox_inches='tight')
    plt.close(fig)


def plot_distribution(obs_pbs, null_pbs, outbase, title):
    x1 = finite_series(obs_pbs)
    x2 = finite_series(null_pbs)
    combined = np.concatenate([x1, x2])

    lo = np.quantile(combined, 0.001)
    hi = np.quantile(combined, 0.9995)
    if np.max(x1) > hi:
        hi = np.max(x1)
    bins = np.linspace(lo, hi, 100)

    fig, ax = plt.subplots(figsize=(7.2, 5.4))
    ax.hist(x2, bins=bins, density=True, histtype='step', linewidth=1.6, label=f'Simulated matched null (n={len(x2):,})')
    ax.hist(x1, bins=bins, density=True, histtype='step', linewidth=1.8, label=f'Observed (n={len(x1):,})')
    ax.set_xlabel('PBS')
    ax.set_ylabel('Density')
    ax.set_title(title)
    ax.legend(frameon=False)
    ax.grid(False)
    savefig(fig, outbase)


def plot_qq(obs_pbs, null_pbs, outbase, title):
    x = finite_series(null_pbs)
    y = finite_series(obs_pbs)

    # Dense upper tail because that is where selection outliers live.
    q = np.unique(np.concatenate([
        np.linspace(0.001, 0.95, 500),
        np.linspace(0.951, 0.99, 200),
        np.linspace(0.9905, 0.9995, 180),
    ]))
    qx = np.quantile(x, q)
    qy = np.quantile(y, q)

    mn = min(np.min(qx), np.min(qy))
    mx = max(np.max(qx), np.max(qy))

    fig, ax = plt.subplots(figsize=(6.2, 6.2))
    ax.scatter(qx, qy, s=11, alpha=0.75)
    ax.plot([mn, mx], [mn, mx], linestyle='--', linewidth=1)
    ax.set_xlabel('Expected PBS quantiles (matched neutral)')
    ax.set_ylabel('Observed PBS quantiles')
    ax.set_title(title)
    ax.grid(False)
    savefig(fig, outbase)


def plot_p_hist(pvals, outbase, title):
    p = finite_series(pvals)
    bins = np.linspace(0, 1, 41)
    expected = len(p) / (len(bins) - 1)

    fig, ax = plt.subplots(figsize=(7.2, 5.4))
    ax.hist(p, bins=bins, linewidth=0.5)
    ax.axhline(expected, linestyle='--', linewidth=1.2, label='Uniform-null expectation')
    ax.set_xlabel('Empirical P')
    ax.set_ylabel('Number of SVs')
    ax.set_xlim(0, 1)
    ax.set_title(title)
    ax.legend(frameon=False)
    ax.grid(False)
    savefig(fig, outbase)


def plot_maf_bins(obs, matched_null, edges, outdir, tag):
    summary = []
    for i in range(len(edges) - 1):
        lo, hi = edges[i], edges[i + 1]
        o = obs.loc[obs['maf_bin'] == i, 'PBS_obs'].to_numpy(dtype=float)
        n = matched_null.loc[matched_null['maf_bin'] == i, 'PBS1'].to_numpy(dtype=float)
        o = finite_series(o)
        n = finite_series(n)
        if len(o) == 0 or len(n) == 0:
            continue

        # Downsample null only for plotting speed; quantiles/statistics still from full null.
        rng = np.random.default_rng(260823 + i)
        if len(n) > 1_000_000:
            nplot = n[rng.choice(len(n), size=1_000_000, replace=False)]
        else:
            nplot = n

        combined = np.concatenate([o, nplot])
        xlo = np.quantile(combined, 0.001)
        xhi = np.quantile(combined, 0.9995)
        if np.max(o) > xhi:
            xhi = np.max(o)
        bins = np.linspace(xlo, xhi, 90)

        fig, ax = plt.subplots(figsize=(7.2, 5.4))
        ax.hist(nplot, bins=bins, density=True, histtype='step', linewidth=1.6,
                label=f'Neutral (n={len(n):,})')
        ax.hist(o, bins=bins, density=True, histtype='step', linewidth=1.8,
                label=f'Observed (n={len(o):,})')
        ax.set_xlabel('PBS')
        ax.set_ylabel('Density')
        ax.set_title(f'{tag}: MAF {lo:.2f}–{hi:.2f}')
        ax.legend(frameon=False)
        ax.grid(False)
        savefig(fig, outdir / f'04.{tag}.PBS_distribution.MAF_{lo:.2f}_{hi:.2f}')

        summary.append({
            'maf_bin': i,
            'maf_low': lo,
            'maf_high': hi,
            'observed_n': len(o),
            'null_n': len(n),
            'observed_mean_PBS': np.mean(o),
            'observed_median_PBS': np.median(o),
            'observed_p95_PBS': np.quantile(o, 0.95),
            'observed_p99_PBS': np.quantile(o, 0.99),
            'null_mean_PBS': np.mean(n),
            'null_median_PBS': np.median(n),
            'null_p95_PBS': np.quantile(n, 0.95),
            'null_p99_PBS': np.quantile(n, 0.99),
        })

    pd.DataFrame(summary).to_csv(outdir / f'04.{tag}.MAF_bin_summary.tsv', sep='\t', index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--observed', required=True, help='*.PBS.empirical.with_q.tsv')
    ap.add_argument('--null', required=True, help='merged simulated neutral TSV.gz')
    ap.add_argument('--tag', required=True, help='assembly or pangenie')
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--maf-edges', default='0.05,0.10,0.20,0.30,0.50')
    ap.add_argument('--null-per-observed', type=int, default=100)
    ap.add_argument('--seed', type=int, default=260823)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    edges = [float(x) for x in args.maf_edges.split(',')]

    obs, null = load_inputs(args.observed, args.null)
    matched_null = build_matched_null(
        obs, null,
        per_obs=args.null_per_observed,
        seed=args.seed,
    )

    print(f'[{args.tag}] observed calibrated sites = {len(obs):,}')
    print(f'[{args.tag}] full neutral sites = {len(null):,}')
    print(f'[{args.tag}] matched-neutral plotting sample = {len(matched_null):,}')
    print(obs['match_level'].value_counts(dropna=False).to_string())

    # 1. observed vs simulated PBS distribution
    plot_distribution(
        obs['PBS_obs'], matched_null['PBS1'],
        outdir / f'01.{args.tag}.observed_vs_simulated_PBS_distribution',
        f'{args.tag}: observed vs demographic-null PBS'
    )

    # 2. PBS QQ plot
    plot_qq(
        obs['PBS_obs'], matched_null['PBS1'],
        outdir / f'02.{args.tag}.PBS_QQ',
        f'{args.tag}: PBS Q–Q plot'
    )

    # 3. empirical-P histogram
    plot_p_hist(
        obs['P_emp'],
        outdir / f'03.{args.tag}.empirical_P_histogram',
        f'{args.tag}: empirical P-value distribution'
    )

    # 4. observed/null PBS stratified by the four MAF bins
    plot_maf_bins(obs, matched_null, edges, outdir, args.tag)

    # General summary
    with open(outdir / f'{args.tag}.diagnostic_summary.txt', 'w') as out:
        out.write(f'observed_calibrated_sites\t{len(obs)}\n')
        out.write(f'full_neutral_sites\t{len(null)}\n')
        out.write(f'matched_neutral_plotting_sample\t{len(matched_null)}\n')
        out.write(f'min_empirical_P\t{obs.P_emp.min()}\n')
        out.write(f'median_empirical_P\t{obs.P_emp.median()}\n')
        out.write(f'P_lt_0.05\t{(obs.P_emp < 0.05).sum()}\n')
        out.write(f'P_lt_0.01\t{(obs.P_emp < 0.01).sum()}\n')
        if 'Q_storey' in obs.columns:
            out.write(f'min_Q_storey\t{obs.Q_storey.min()}\n')
            out.write(f'Q_storey_lt_0.05\t{(obs.Q_storey < 0.05).sum()}\n')

    print(f'Finished. Figures saved to: {outdir}')


if __name__ == '__main__':
    main()
