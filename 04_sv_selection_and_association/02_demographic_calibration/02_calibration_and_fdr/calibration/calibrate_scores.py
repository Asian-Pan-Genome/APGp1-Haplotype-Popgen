#!/usr/bin/env python3
"""Re-rank complete observed data with demographic-compatible score definitions.

Independent add-on: no imports from, or changes to, the old pipeline scripts.
Observed percentile ranks and demographic empirical P values are distinct.
"""
from __future__ import annotations

import argparse
import contextlib
import glob
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd
import yaml

VERSION = '1.0.0'
STATS = ('pbs', 'xpehh', 'xpnsl', 'nsl', 'ihh12')
LABELS = dict(zip(STATS, ('PBS', 'XP-EHH', 'XP-nSL', 'nSL', 'iHH12')))
KEYS = ['CHROM', 'POS']
PIPELINE_ROOT = Path(__file__).resolve().parents[1]


def log(message):
    print(time.strftime('[%H:%M:%S] ') + str(message), flush=True)


def read(path, **kwargs):
    return pd.read_csv(path, sep='\t', low_memory=False, float_precision='round_trip', **kwargs)


def write_table(data, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + f'.tmp.{os.getpid()}')
    try:
        data.to_csv(temp, sep='\t', index=False, na_rep='NA',
                    compression='gzip' if path.name.endswith('.gz') else None)
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


def jsonable(value):
    if isinstance(value, dict):
        return {str(k): jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [jsonable(v) for v in value]
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, (np.bool_,)):
        return bool(value)
    return value


def write_json(data, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + f'.tmp.{os.getpid()}')
    temp.write_text(json.dumps(jsonable(data), ensure_ascii=False, indent=2, allow_nan=False) + '\n')
    temp.replace(path)


def sha256(path):
    result = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            result.update(block)
    return result.hexdigest()


def canon_chr(values):
    s = values.astype(str).str.replace(r'^chr', '', regex=True)
    return 'chr' + s.str.replace(r'^0+(?=\d)', '', regex=True)


def coords(data):
    d = data.copy()
    for name, choices in {'CHROM': ['Chromo', '#CHROM', 'chrom'],
                          'POS': ['Position', 'position', 'pos']}.items():
        if name not in d:
            alias = next((s for s in choices if s in d), None)
            if alias:
                d = d.rename(columns={alias: name})
    if not set(KEYS).issubset(d):
        raise ValueError('Expected CHROM/POS (or Chromo/Position) columns')
    d['CHROM'] = canon_chr(d.CHROM)
    pos = pd.to_numeric(d.POS, errors='raise')
    if ((pos < 1) | (pos % 1 != 0) | ~np.isfinite(pos)).any():
        raise ValueError('Observed positions must be positive integers, 1-based')
    d['POS'] = pos.astype(np.int64)
    return d


def autosomes(data):
    return data[data.CHROM.isin(['chr' + str(i) for i in range(1, 23)])].copy()


def ordered(data):
    if data.empty:
        return data.copy()
    d = data.copy()
    d['_chr_order'] = d.CHROM.str.removeprefix('chr').astype(int)
    cols = ['_chr_order', 'POS'] if 'POS' in d else ['_chr_order', 'start', 'end']
    return d.sort_values(cols, kind='stable').drop(columns='_chr_order').reset_index(drop=True)


def unique_queries(data, label, diagnostic=None):
    repeated = data.duplicated(KEYS, keep=False)
    if repeated.any():
        if diagnostic:
            write_table(data.loc[repeated], diagnostic)
        raise ValueError(f'{label}: multiple SV records at the same CHROM/POS; '
                         'an allele-resolved join is required. No records were collapsed.')
    return data


def finite(values):
    return np.asarray(pd.to_numeric(values, errors='coerce'), dtype=float)


def source_id(data):
    col = next((c for c in ['SV_ID', 'ID', 'slot_key'] if c in data), None)
    return data[col].astype(str) if col else data.CHROM + ':' + data.POS.astype(str)


def path_from(value, root=PIPELINE_ROOT):
    p = Path(value).expanduser()
    return p.resolve() if p.is_absolute() else (root / p).resolve()


def load_settings(path):
    settings_path = path_from(path)
    settings = yaml.safe_load(settings_path.read_text())
    base_path = path_from(settings.get('base_config', 'config.yaml'))
    base = yaml.safe_load(base_path.read_text())
    if settings.get('track', 'assembly') != 'assembly':
        raise ValueError('This release is for the assembly/CHA observed analysis')
    if settings.get('top5_tie_policy') != 'inclusive_tail_rank':
        raise ValueError('Only the documented inclusive-tail rank tie policy is supported')
    for key in ['top_fraction', 'demographic_alpha']:
        if not 0 < float(settings[key]) < 1:
            raise ValueError(f'{key} must lie between zero and one')
    result = path_from(settings['result_dir'])
    old_output = path_from(base['output'])
    if result == old_output or result in old_output.parents:
        raise ValueError('result_dir must be a new dedicated directory, not the old output root')
    effective = dict(settings)
    effective.update(_base=base, _result=result, _settings_path=settings_path,
                     _base_path=base_path, _root=PIPELINE_ROOT)
    for key in ['selscan_work', 'calibration', 'calibration_parameters', 'pbs_observed']:
        effective[key] = path_from(settings.get(key) or base[key])
    effective['_calibration_config'] = yaml.safe_load(effective['calibration_parameters'].read_text())
    if not effective.get('pbs_window_glob'):
        effective['pbs_window_glob'] = effective['_calibration_config']['pbs']['assembly_window_glob']
    effective['pbs_window_glob'] = str(path_from(effective['pbs_window_glob']))
    for key in ['all_sites', 'observed_pairs', 'null_pairs']:
        effective[key] = effective.get(key) or {}
    return effective


def paths_for(c, stat):
    cal = c['calibration'] / 'demographic' / 'assembly' / stat
    paths = {
        'observed_pairs': path_from(c['observed_pairs'].get(stat) or cal / 'observed.sv_pairs.tsv.gz'),
        'null_pairs': path_from(c['null_pairs'].get(stat) or cal / ('null.paired.tsv.gz' if stat == 'pbs' else 'null.sv_pairs.tsv.gz')),
    }
    if stat == 'pbs':
        paths['observed'] = c['pbs_observed']
        paths['windows'] = [Path(p) for p in sorted(glob.glob(c['pbs_window_glob']))]
    else:
        paths['observed'] = path_from(c['all_sites'].get(stat) or c['selscan_work'] / 'assembly' / 'observed' / stat / (stat + '.all_sites.tsv.gz'))
    return paths


def fingerprint(c, stat=None):
    names = list(STATS) if stat is None else [stat]
    inventory = []
    files = [c['_settings_path'], c['_base_path'], c['calibration_parameters'], Path(__file__).resolve()]
    for s in names:
        for value in paths_for(c, s).values():
            files.extend(value if isinstance(value, list) else [value])
    for p in sorted(set(map(Path, files))):
        if not p.is_file():
            raise FileNotFoundError(p)
        st = p.stat()
        inventory.append(dict(path=str(p), size_bytes=st.st_size, mtime_ns=st.st_mtime_ns))
    encoded = json.dumps(inventory, sort_keys=True).encode()
    return hashlib.sha256(encoded).hexdigest(), inventory


def require_columns(path, groups):
    cols = list(read(path, nrows=0).columns)
    for choices in groups:
        if not any(col in cols for col in choices):
            raise ValueError(f'{path}: missing a required column from {choices}; found {cols}')
    return cols


def preflight(c):
    rows = []
    for stat in STATS:
        p = paths_for(c, stat)
        if stat == 'pbs' and not p['windows']:
            raise FileNotFoundError('No PBS w100s50 files: ' + c['pbs_window_glob'])
        groups = [['CHROM', 'Chromo'], ['POS', 'Position']]
        groups += [['PBS_obs'], ['global_MAF']] if stat == 'pbs' else [['norm_score'], ['focal_MAF'], ['is_SV']]
        if stat.startswith('xp'):
            groups += [['ref_MAF']]
        cols = require_columns(p['observed'], groups)
        for kind in ['observed_pairs', 'null_pairs']:
            need = [['T_site'], ['T_region_frac']]
            need += [['maf_bin'], ['r_bin']] if stat == 'pbs' else [['focal_MAF'], ['region_n']]
            if stat.startswith('xp'):
                need += [['ref_MAF']]
            require_columns(p[kind], need)
        rows.append(dict(statistic=LABELS[stat], observed=str(p['observed']), columns=','.join(cols),
                         observed_pairs=str(p['observed_pairs']), null_pairs=str(p['null_pairs']),
                         n_PBS_window_files=len(p.get('windows', []))))
    digest, inventory = fingerprint(c)
    write_table(pd.DataFrame(rows), c['_result'] / 'QC' / 'input_paths.tsv')
    write_json(dict(version=VERSION, fingerprint=digest, inventory=inventory,
                    settings={k: v for k, v in c.items() if not k.startswith('_')},
                    notes='No score rows are restricted to the old master, 511, or 412 lists.'),
               c['_result'] / 'QC' / 'preflight.json')
    log('Preflight passed. Observed scores and frozen null reference pools are available.')


def inclusive_rank(values, reference, decimals=None, add_one=False):
    v, r = finite(values), finite(reference)
    r = r[np.isfinite(r)]
    if decimals is not None:
        v, r = np.round(v, decimals), np.round(r, decimals)
    r.sort()
    count = np.full(len(v), np.nan)
    ok = np.isfinite(v)
    count[ok] = len(r) - np.searchsorted(r, v[ok], side='left')
    p = (count + int(add_one)) / (len(r) + int(add_one)) if len(r) else np.full(len(v), np.nan)
    return p, count, len(r)


def rank_summary(values, fraction, decimals=None):
    x = finite(values)
    x = x[np.isfinite(x)]
    if decimals is not None:
        x = np.round(x, decimals)
    p, _, n = inclusive_rank(x, x)
    selected = x[p <= fraction]
    return dict(N=n, selected_background=int(len(selected)),
                selected_background_fraction=len(selected) / n if n else None,
                min_selected_score=float(selected.min()) if len(selected) else None,
                max_excluded_score=float(x[p > fraction].max()) if (p > fraction).any() else None,
                rule='inclusive upper-tail rank <= fraction; boundary ties are not split')


def check_chromosomes(chroms, c, label):
    expected = int(c['required_chromosomes'])
    if len(set(chroms)) != expected:
        raise ValueError(f'{label}: found {len(set(chroms))} autosomes, expected {expected}. '
                         'An incomplete genome must not silently define the ranking background.')


def build_haplotype(c, stat):
    path = paths_for(c, stat)['observed']
    cols = list(read(path, nrows=0).columns)
    needed = [s for s in ['CHROM', 'POS', 'Chromo', 'Position', 'ID', 'SV_ID', 'slot_key',
                          'is_SV', 'norm_score', 'focal_MAF', 'ref_MAF', 'SVTYPE', 'SVLEN'] if s in cols]
    queries, aggregates, chroms = [], [], set()
    total = 0
    bp, crit = int(c['window_bp']), float(c['region_crit'])
    for chunk in read(path, usecols=needed, chunksize=int(c['chunksize'])):
        d = autosomes(coords(chunk))
        if d.empty:
            continue
        total += len(d)
        chroms.update(d.CHROM.unique())
        z = finite(d.norm_score)
        z[~np.isfinite(z)] = np.nan
        score = np.abs(z) if stat == 'nsl' else z
        d['T_site'] = score
        d['_window'] = (d.POS - 1) // bp
        d['_n'] = np.isfinite(score).astype(int)
        d['_h'] = (np.isfinite(score) & (score >= crit)).astype(int)
        aggregates.append(d.groupby(['CHROM', '_window'], sort=False)[['_n', '_h']].sum())
        is_sv = pd.to_numeric(d.is_SV, errors='coerce') == 1
        maf = finite(d.focal_MAF)
        q = d[is_sv & np.isfinite(maf) & (maf >= float(c['maf_min'])) & (maf <= .5 + 1e-12)].copy()
        queries.append(q)
    if not aggregates:
        raise ValueError(f'{stat}: no autosomal score rows')
    check_chromosomes(chroms, c, stat)
    windows = pd.concat(aggregates).groupby(level=[0, 1]).sum().reset_index()
    windows = windows.rename(columns={'_n': 'n_markers', '_h': 'n_high'})
    windows['start'] = windows._window * bp + 1
    windows['end'] = (windows._window + 1) * bp
    windows['score'] = windows.n_high / windows.n_markers.replace(0, np.nan)
    windows.loc[windows.n_markers < int(c['min_neighbors']), 'score'] = np.nan
    q = pd.concat(queries, ignore_index=True)
    unique_queries(q, stat, c['_result'] / 'QC' / (stat + '.duplicate_SVs.tsv'))
    q['source_SV_ID'] = source_id(q)
    q = q.merge(windows[['CHROM', '_window', 'n_markers', 'n_high', 'score', 'start', 'end']],
                on=['CHROM', '_window'], how='left', validate='many_to_one')
    q['region_n'] = q.n_markers - np.isfinite(q.T_site).astype(int)
    q['T_region_frac'] = (q.n_high - q._h) / q.region_n.replace(0, np.nan)
    q.loc[q.region_n < int(c['min_neighbors']), 'T_region_frac'] = np.nan
    decimals = int(c['region_round_decimals'])
    bg = windows.score.to_numpy(float)
    p, count, n = inclusive_rank(q.T_region_frac, bg, decimals)
    # Each real genomic window gets ONE vote. Replace the target window's
    # full-marker score by its target-SV-excluded score. Do not weight a
    # window repeatedly because it contains more SVs or more markers.
    loo = np.round(q.T_region_frac.to_numpy(float), decimals)
    own = np.round(q.score.to_numpy(float), decimals)
    good = np.isfinite(loo)
    removed = (own >= loo).astype(int)
    count[good] = count[good] - removed[good] + 1
    p[good] = count[good] / n
    q['observed_window_rank_P'] = p
    q['observed_window_tail_count'] = count
    q['observed_window_rank_N'] = n
    q['window_start'], q['window_end'] = q.start, q.end
    q['window_overlaps'] = 1
    q['window_rank_basis'] = 'one_vote_per_genomic_window; target_window_score_replaced_by_leave_one_out_score'
    q = q.drop(columns=['_n', '_h', '_window', 'score', 'start', 'end'], errors='ignore')
    windows = windows.drop(columns='_window')
    return q, ordered(windows), dict(input_marker_rows=total, eligible_SV_rows=len(q),
                                     site_MAF_definition='focal_MAF', valid_genomic_windows=int(np.isfinite(bg).sum()))


def read_pbs_windows(files):
    tables = []
    for path in files:
        d = pd.read_csv(path, sep=r'\s+', engine='python')
        if 'Chromo' not in d.columns and 'CHROM' not in d.columns:
            d = pd.read_csv(path, sep=r'\s+', header=None, engine='python')
            if d.shape[1] < 8:
                raise ValueError(f'{path}: expected native PBS columns')
            d = d.iloc[:, :8]
            d.columns = ['Chromo', 'Start', 'Middle', 'End', 'Length', 'PBS1', 'PBS2', 'PBS3']
        d = d.rename(columns={'Chromo': 'CHROM', 'Start': 'start', 'End': 'end', 'PBS1': 'score'})
        for column in ['CHROM', 'start', 'end', 'score']:
            if column not in d:
                raise ValueError(f'{path}: missing {column}')
        d['CHROM'] = canon_chr(d.CHROM)
        d = autosomes(d)
        for col in ['start', 'end']:
            v = pd.to_numeric(d[col], errors='raise')
            if (~np.isfinite(v) | (v % 1 != 0) | (v < 1)).any():
                raise ValueError(f'{path}: invalid 1-based PBS {col}')
            d[col] = v.astype(np.int64)
        if (d.end < d.start).any():
            raise ValueError(f'{path}: window end precedes start')
        d['score'] = finite(d.score)
        d.loc[~np.isfinite(d.score), 'score'] = np.nan
        tables.append(d[['CHROM', 'start', 'end', 'score']])
    if not tables:
        raise ValueError('No PBS window files')
    windows = pd.concat(tables, ignore_index=True)
    if windows.duplicated(['CHROM', 'start', 'end']).any():
        raise ValueError('Duplicate PBS window intervals; do not provide both merged and per-chromosome files')
    return ordered(windows)


def attach_pbs_windows(query, windows):
    q = query.copy()
    for col in ['T_region_frac', 'window_start', 'window_end']:
        q[col] = np.nan
    q['window_overlaps'] = 0
    for chrom, group in q.groupby('CHROM', sort=False):
        w = windows[(windows.CHROM == chrom) & np.isfinite(windows.score)].sort_values(['start', 'end']).reset_index(drop=True)
        starts, ends = w.start.to_numpy(), w.end.to_numpy()
        if len(ends) > 1 and (np.diff(ends) < 0).any():
            raise ValueError('PBS ends are not monotone after sorting starts')
        for idx, position in zip(group.index, group.POS):
            hi = int(np.searchsorted(starts, position, side='right'))
            # Native PBS SNP windows have increasing ends, so an interval
            # search is enough; no quadratic SV x genome-window expansion.
            lo = int(np.searchsorted(ends, position, side='left'))
            if lo >= hi:
                continue
            overlap = w.iloc[lo:hi]
            best = overlap.sort_values(['score', 'start', 'end'], ascending=[False, True, True], kind='stable').iloc[0]
            q.loc[idx, ['T_region_frac', 'window_start', 'window_end', 'window_overlaps']] = [best.score, best.start, best.end, len(overlap)]
    return q


def build_pbs(c):
    p = paths_for(c, 'pbs')
    d = autosomes(coords(read(p['observed'])))
    # Match the original demographic PBS test universe: its MAF field is
    # the combined-population global_MAF, not the haplotype focal_MAF field.
    m = finite(d.global_MAF)
    d = d[np.isfinite(m) & (m >= float(c['maf_min'])) & (m <= .5 + 1e-12)].copy()
    d['T_site'], d['focal_MAF'] = finite(d.PBS_obs), finite(d.global_MAF)
    d['source_SV_ID'] = source_id(d)
    unique_queries(d, 'PBS', c['_result'] / 'QC' / 'pbs.duplicate_SVs.tsv')
    pairs = autosomes(coords(read(p['observed_pairs'])))
    for col in ['maf_bin', 'r_bin']:
        if col not in d:
            unique_queries(pairs, 'PBS calibration pairs')
            d = d.merge(pairs[KEYS + [col]], on=KEYS, how='left', validate='one_to_one')
        if d[col].isna().any():
            raise ValueError(f'PBS: {col} missing for some raw observed SVs; supply their original matching labels')
    windows = read_pbs_windows(p['windows'])
    check_chromosomes(windows.CHROM.unique(), c, 'PBS windows')
    check_chromosomes(d.CHROM.unique(), c, 'PBS observed SVs')
    q = attach_pbs_windows(d, windows)
    p_rank, count, n = inclusive_rank(q.T_region_frac, windows.score)
    q['observed_window_rank_P'] = p_rank
    q['observed_window_tail_count'], q['observed_window_rank_N'] = count, n
    q['window_rank_basis'] = 'all_finite_native_w100s50_SNP_windows; best_overlapping_window; closed_endpoints'
    return q, windows, dict(input_SV_rows=len(d), eligible_SV_rows=len(q),
                            site_MAF_definition='global_MAF (same as original demographic PBS)',
                            valid_genomic_windows=n)


def fixed_bins(values, edges):
    x, e = finite(values), np.asarray(edges, float)
    b = np.searchsorted(e, x, side='right') - 1
    b[np.isclose(x, e[-1], atol=1e-12, rtol=0)] = len(e) - 2
    b[(~np.isfinite(x)) | (x < e[0]) | (x > e[-1] + 1e-12)] = -1
    return b


def quantile_edges(values, n):
    x = finite(values)
    x = x[np.isfinite(x)]
    if not len(x):
        return np.array([-np.inf, np.inf])
    e = np.unique(np.quantile(x, np.linspace(0, 1, n + 1)))
    if len(e) < 2:
        return np.array([-np.inf, np.inf])
    e[0], e[-1] = -np.inf, np.inf
    return e


def calibrate_marginals(query, reference, frozen_observed, stat, cp, decimals=12):
    q, r, ob = query.copy(), reference.copy(), frozen_observed.copy()
    if stat == 'pbs':
        choices_site = choices_region = [('maf_bin', 'r_bin'), ('maf_bin',), ()]
        min_n = int(cp['pbs'].get('min_null_cell', 200000))
        for d in [q, r]:
            for col in ['maf_bin', 'r_bin']:
                d[col] = pd.to_numeric(d[col], errors='raise').astype(int)
    else:
        sc = cp['selscan']
        minimum_maf = float(cp.get('test_sv_maf_min', .05))
        r = r[finite(r.focal_MAF) >= minimum_maf].copy()
        ob = ob[finite(ob.focal_MAF) >= minimum_maf].copy()
        xp = stat.startswith('xp')
        for d in [q, r]:
            d['_maf'] = fixed_bins(d.focal_MAF, sc.get('maf_edges', [0,.01,.05,.1,.2,.3,.4,.5]))
            if xp:
                d['_ref'] = fixed_bins(d.ref_MAF, sc.get('ref_maf_edges', [0,.01,.05,.1,.2,.3,.5]))
        e = quantile_edges(ob.region_n, int(sc.get('region_n_bins_v2', 3)))
        for d in [q, r]:
            d['_region'] = fixed_bins(d.region_n, e)
        choices_site = [('_maf', '_ref'), ('_maf',), ()] if xp else [('_maf',), ()]
        choices_region = [('_region',), ()]
        min_n = int(sc.get('min_null_cell_v2', 300))
    for kind, choices, score in [('site', choices_site, 'T_site'), ('window', choices_region, 'T_region_frac')]:
        # Preserve the old v2 pool/fallback selection exactly: site pools
        # count input rows when choosing a matching level, then discard any
        # nonfinite scores inside the empirical-CDF calculation. Regional
        # pools require finite paired site AND regional scores first.
        base = r.copy()
        if kind == 'window':
            base = base[np.isfinite(finite(base.T_site)) & np.isfinite(finite(base.T_region_frac))].copy()
        result = np.full(len(q), np.nan)
        sizes = np.zeros(len(q), int)
        levels = np.full(len(q), 'UNAVAILABLE', object)
        remaining = np.flatnonzero(np.isfinite(finite(q[score])))
        for fields in choices:
            if not len(remaining):
                break
            groups = [((), np.arange(len(remaining)))] if not fields else q.iloc[remaining].groupby(list(fields), dropna=False, sort=False).indices.items()
            done = []
            for key, rel in groups:
                idx = remaining[np.asarray(rel, int)]
                key = key if isinstance(key, tuple) else (key,)
                if fields and any(value == -1 or pd.isna(value) for value in key):
                    continue
                pool = base
                for col, value in zip(fields, key):
                    pool = pool[pool[col] == value]
                if fields and len(pool) < min_n:
                    continue
                if pool.empty:
                    continue
                rnd = decimals if kind == 'window' and stat != 'pbs' else None
                result[idx], _, n = inclusive_rank(q.iloc[idx][score], pool[score], rnd, add_one=True)
                sizes[idx] = n
                levels[idx] = '+'.join(fields) or 'GLOBAL'
                done.extend(idx)
            remaining = np.setdiff1d(remaining, np.asarray(done, int))
        q['demographic_' + kind + '_P'] = result
        q['demographic_' + kind + '_Nnull'] = sizes
        q['demographic_' + kind + '_match'] = levels
    return q.drop(columns=['_maf', '_ref', '_region'], errors='ignore')


def source_consistency(q, old_pairs, stat, out):
    ob = unique_queries(autosomes(coords(old_pairs)), stat + ' frozen pairs')
    j = q[KEYS + ['T_site', 'T_region_frac']].merge(ob[KEYS + ['T_site', 'T_region_frac']],
                    on=KEYS, how='inner', suffixes=('_new', '_frozen'), validate='one_to_one')
    mismatch = np.zeros(len(j), bool)
    for score in ['T_site', 'T_region_frac']:
        mismatch |= ~np.isclose(finite(j[score + '_new']), finite(j[score + '_frozen']),
                                rtol=1e-9, atol=1e-10, equal_nan=True)
    write_table(j.loc[mismatch], out / (stat + '.score_comparison_mismatches.tsv'))
    # A changed score definition cannot inherit the old null calibration.
    if mismatch.any():
        raise ValueError(f'{stat}: {int(mismatch.sum())} rebuilt scores differ from demographic observed pairs. '
                         'See QC; no mismatched null calibration was applied.')
    return dict(frozen_pair_rows=len(ob), raw_query_rows=len(q), overlap_rows=len(j),
                score_mismatches=0, queries_outside_frozen_pairs=len(q) - len(j))


def compare_previous_P(q, c, stat):
    """Optional QC comparison, without using the old master as a test universe."""
    old_path = c['_base'].get('master')
    if not old_path or not path_from(old_path).is_file():
        return dict(status='old master unavailable; not needed for discovery')
    p1, p2 = stat + '_demog_site_P', stat + '_demog_region_P'
    old = unique_queries(coords(read(path_from(old_path), usecols=KEYS + [p1, p2])), 'old master')
    j = q[KEYS + ['demographic_site_P', 'demographic_window_P']].merge(old, on=KEYS, how='inner', validate='one_to_one')
    wrong = np.zeros(len(j), bool)
    counts = {}
    for current, previous, label in [('demographic_site_P', p1, 'site'), ('demographic_window_P', p2, 'window')]:
        mismatch = ~np.isclose(finite(j[current]), finite(j[previous]), rtol=1e-10, atol=1e-12, equal_nan=True)
        counts[label + '_P_differences'] = int(mismatch.sum())
        wrong |= mismatch
    write_table(j.loc[wrong], c['_result'] / 'QC' / (stat + '.previous_P_differences.tsv'))
    if wrong.any():
        log(f'{stat}: QC reports {int(wrong.sum())} demographic P differences from the old master; '
            'new P values use the documented frozen reference and inclusive ties.')
    return dict(overlap_rows=len(j), **counts)


def compact_scores(q):
    keep = KEYS + ['source_SV_ID', 'SVTYPE', 'SVLEN', 'focal_MAF', 'ref_MAF', 'global_MAF',
        'T_site', 'T_region_frac', 'region_n', 'window_start', 'window_end', 'window_overlaps',
        'observed_site_rank_P', 'observed_site_tail_count', 'observed_site_rank_N',
        'observed_window_rank_P', 'observed_window_tail_count', 'observed_window_rank_N',
        'demographic_site_P', 'demographic_window_P', 'demographic_site_Nnull',
        'demographic_window_Nnull', 'demographic_site_match', 'demographic_window_match',
        'site_top5', 'window_top5', 'pass_observed_top5', 'demographic_both_P05',
        'pass_top5_demographic', 'evaluation_status', 'window_rank_basis']
    return ordered(q[[col for col in keep if col in q]])


@contextlib.contextmanager
def job_lock(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        path.mkdir()
    except FileExistsError:
        raise RuntimeError(f'A job lock already exists: {path}. Check the running job before removing a stale lock.')
    try:
        yield
    finally:
        path.rmdir()


def run_stat(c, stat):
    start = time.time()
    root = c['_result']
    done = root / 'QC' / (stat + '.done.json')
    with job_lock(root / '.locks' / stat):
        done.unlink(missing_ok=True)
        digest, inventory = fingerprint(c, stat)
        log(f'{LABELS[stat]}: reading complete observed score background')
        q, windows, qc = build_pbs(c) if stat == 'pbs' else build_haplotype(c, stat)
        paths = paths_for(c, stat)
        frozen = read(paths['observed_pairs'])
        qc['score_consistency'] = source_consistency(q, frozen, stat, root / 'QC')
        q['observed_site_rank_P'], q['observed_site_tail_count'], q['observed_site_rank_N'] = inclusive_rank(q.T_site, q.T_site)
        log(f'{LABELS[stat]}: calibrating marginal site/window P values against frozen demographic nulls')
        needed = ['T_site', 'T_region_frac'] + (['maf_bin', 'r_bin'] if stat == 'pbs' else ['focal_MAF', 'region_n'] + (['ref_MAF'] if stat.startswith('xp') else []))
        reference = read(paths['null_pairs'], usecols=needed)
        q = calibrate_marginals(q, reference, frozen, stat, c['_calibration_config'], int(c['region_round_decimals']))
        qc['previous_P_comparison'] = compare_previous_P(q, c, stat)
        fraction, alpha = float(c['top_fraction']), float(c['demographic_alpha'])
        q['site_top5'] = q.observed_site_rank_P <= fraction
        q['window_top5'] = q.observed_window_rank_P <= fraction
        q['pass_observed_top5'] = q.site_top5 & q.window_top5
        q['demographic_both_P05'] = (q.demographic_site_P < alpha) & (q.demographic_window_P < alpha)
        q['pass_top5_demographic'] = q.pass_observed_top5 & q.demographic_both_P05
        raw_site, raw_region = np.isfinite(finite(q.T_site)), np.isfinite(finite(q.T_region_frac))
        p_ok = np.isfinite(finite(q.demographic_site_P)) & np.isfinite(finite(q.demographic_window_P))
        q['evaluation_status'] = np.select([~raw_site, ~raw_region, ~p_ok],
                  ['NO_SITE_SCORE', 'INSUFFICIENT_OR_MISSING_WINDOW', 'DEMOGRAPHIC_P_UNAVAILABLE'], default='TESTABLE')
        window_decimals = None if stat == 'pbs' else int(c['region_round_decimals'])
        windows['observed_window_rank_P'], _, _ = inclusive_rank(windows.score, windows.score, window_decimals)
        windows['background_top5'] = windows.observed_window_rank_P <= fraction
        table = compact_scores(q)
        score_path = root / 'per_stat' / (stat + '.all_SVs.tsv.gz')
        window_path = root / 'windows' / (stat + '.all_genomic_windows.tsv.gz')
        write_table(table, score_path)
        write_table(windows, window_path)
        threshold = dict(version=VERSION, statistic=stat, fraction=fraction, demographic_alpha=alpha,
            site=rank_summary(q.T_site, fraction),
            window_background=rank_summary(windows.score, fraction, window_decimals),
            window_query_rule=str(q.window_rank_basis.iloc[0]) if len(q) else '',
            tails='absolute normalized nSL' if stat == 'nsl' else 'positive/upper tail',
            demographic_formula='(1 + count(null_score >= observed_score)) / (N_null + 1)',
            observed_site_formula='count(eligible_observed_SV_score >= query_score) / N_eligible_finite_SVs',
            observed_window_formula='one vote per valid genomic window; for haplotype scores replace only the target window by its target-SV-excluded score',
            frozen_calibration_parameters=c['_calibration_config'])
        write_json(threshold, root / 'thresholds' / (stat + '.json'))
        qc.update(version=VERSION, statistic=stat, observed_top5_candidates=int(q.pass_observed_top5.sum()),
                  top5_demographic_candidates=int(q.pass_top5_demographic.sum()),
                  statuses=q.evaluation_status.value_counts().to_dict(),
                  elapsed_seconds=time.time() - start)
        write_json(qc, root / 'QC' / (stat + '.json'))
        after, _ = fingerprint(c, stat)
        if after != digest:
            raise RuntimeError('Input files changed while the job was running; completion marker was not written')
        write_json(dict(version=VERSION, stat=stat, fingerprint=digest, inventory=inventory,
                         scores_sha256=sha256(score_path), windows_sha256=sha256(window_path)), done)
        log(f'{LABELS[stat]}: DONE top5={qc["observed_top5_candidates"]}; '
            f'top5+demographic={qc["top5_demographic_candidates"]}; {qc["elapsed_seconds"]:.1f}s')


def old_membership(wide, c):
    """Historical lists are annotation only, never a discovery gate."""
    original = c['_base'].get('original')
    if original and path_from(original).is_file():
        old = pd.read_csv(path_from(original), sep=r'\s+', comment='#', header=None, usecols=[0, 1], engine='python')
        old.columns = KEYS
        old = old[pd.to_numeric(old.POS, errors='coerce').notna()]
        keys = set(map(tuple, coords(old)[KEYS].to_numpy()))
        wide['in_historical_511_list'] = [tuple(row) in keys for row in wide[KEYS].to_numpy()]
    return wide


def merge_results(c):
    root = c['_result']
    with job_lock(root / '.locks' / 'merge'):
        (root / 'QC' / 'merge.done.json').unlink(missing_ok=True)
        wide = None
        reports, summaries, thresholds = [], [], []
        for stat in STATS:
            done_path = root / 'QC' / (stat + '.done.json')
            if not done_path.is_file():
                raise FileNotFoundError(f'{done_path}: statistic job has not completed successfully')
            done = json.loads(done_path.read_text())
            digest, _ = fingerprint(c, stat)
            path = root / 'per_stat' / (stat + '.all_SVs.tsv.gz')
            if done['fingerprint'] != digest or done['scores_sha256'] != sha256(path):
                raise ValueError(f'{stat}: stale or changed results; rerun this statistic')
            q = unique_queries(coords(read(path)), stat)
            for stage, flag in [('01_observed_top5', 'pass_observed_top5'), ('02_observed_top5_demographic_P05', 'pass_top5_demographic')]:
                selected = q[boolean(q[flag])]
                write_table(selected, root / 'candidates' / stage / (stat + '.tsv'))
                summaries.append(dict(stage=stage, rule=LABELS[stat], N_candidates=len(selected)))
            renamed = q.rename(columns={col: stat + '_' + col for col in q if col not in KEYS})
            wide = renamed if wide is None else wide.merge(renamed, on=KEYS, how='outer', validate='one_to_one')
            thresholds.append(json.loads((root / 'thresholds' / (stat + '.json')).read_text()))
            reports.append(json.loads((root / 'QC' / (stat + '.json')).read_text()))
        for stat in STATS:
            for col in ['site_top5', 'window_top5', 'pass_observed_top5', 'demographic_both_P05', 'pass_top5_demographic']:
                wide[stat + '_' + col] = boolean(wide[stat + '_' + col])
            status = stat + '_evaluation_status'
            wide[status] = wide[status].fillna('NOT_IN_STATISTIC_INPUT')
        for stage, flag, prefix in [('01_observed_top5', 'pass_observed_top5', 'observed_top5'),
                                    ('02_observed_top5_demographic_P05', 'pass_top5_demographic', 'top5_demographic')]:
            matrix = wide[[s + '_' + flag for s in STATS]].to_numpy(bool)
            wide[prefix + '_n_statistics'] = matrix.sum(axis=1)
            wide[prefix + '_statistics'] = [';'.join(LABELS[s] for s, passed in zip(STATS, row) if passed) or 'NA' for row in matrix]
        wide = ordered(old_membership(wide, c))
        for stage, prefix in [('01_observed_top5', 'observed_top5'), ('02_observed_top5_demographic_P05', 'top5_demographic')]:
            for k, suffix, label in [(1, '', 'ANY-of-five'), (2, '.ge2', '>=2-of-five')]:
                selected = wide[wide[prefix + '_n_statistics'] >= k].copy()
                write_table(selected, root / (stage + suffix + '.tsv'))
                write_table(selected[KEYS], root / 'coordinates' / (stage + suffix + '.chr_pos.tsv'))
                summaries.append(dict(stage=stage, rule=label, N_candidates=len(selected)))
        if not (wide.top5_demographic_n_statistics <= wide.observed_top5_n_statistics).all():
            raise AssertionError('Stage 2 must be a same-statistic subset of stage 1')
        write_table(wide, root / 'all_observed_SVs.wide.tsv.gz')
        write_table(pd.DataFrame(summaries), root / 'candidate_counts.tsv')
        threshold_rows = []
        for info in thresholds:
            threshold_rows.append(dict(statistic=LABELS[info['statistic']],
                site_background_N=info['site']['N'],
                site_min_selected_score=info['site']['min_selected_score'],
                site_background_top5_N=info['site']['selected_background'],
                window_background_N=info['window_background']['N'],
                window_background_min_selected_score=info['window_background']['min_selected_score'],
                window_background_top5_N=info['window_background']['selected_background'],
                query_window_rule=info['window_query_rule'],
                top_fraction=info['fraction'], demographic_alpha=info['demographic_alpha']))
        write_table(pd.DataFrame(threshold_rows), root / 'thresholds.summary.tsv')
        write_json(dict(version=VERSION, thresholds=thresholds,
                         rule='same statistic: observed_site_top5 AND observed_window_top5; stage2 additionally site_demographic_P < .05 AND window_demographic_P < .05',
                         candidate_universe='union of all eligible raw observed statistic inputs; not restricted to old master or historical candidates',
                         top5_ties='inclusive upper-tail rank <= .05; never randomly split ties',
                         FDR='not estimated by this observed-only discovery add-on'), root / 'selection_rules.frozen.json')
        write_json(dict(version=VERSION, per_stat=reports, union_input_SVs=len(wide)), root / 'QC' / 'merge.done.json')
        log('\n' + pd.DataFrame(summaries).to_string(index=False))
        log('DONE results=' + str(root))


def boolean(series):
    """Do not turn the string 'False' into True through astype(bool)."""
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False).astype(bool)
    mapped = series.map({True: True, False: False, 'True': True, 'False': False,
                         'TRUE': True, 'FALSE': False, 1: True, 0: False})
    if (series.notna() & mapped.isna()).any():
        raise ValueError('Invalid boolean value in a result table')
    return mapped.eq(True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', default=str(PIPELINE_ROOT / 'calibration' / 'observed.example.yaml'))
    parser.add_argument('--task', choices=['preflight', 'stat', 'merge', 'all'], required=True)
    parser.add_argument('--stat', choices=STATS)
    args = parser.parse_args()
    c = load_settings(args.config)
    log(f'score_calibration_v{VERSION} task={args.task} root={c["_result"]}')
    if args.task in ('preflight', 'all'):
        preflight(c)
    if args.task == 'stat':
        if args.stat is None:
            parser.error('--stat is required for --task stat')
        run_stat(c, args.stat)
    if args.task == 'all':
        for stat in STATS:
            run_stat(c, stat)
    if args.task in ('merge', 'all'):
        merge_results(c)


if __name__ == '__main__':
    try:
        main()
    except (ValueError, RuntimeError, OSError, KeyError) as exc:
        log('ERROR: ' + str(exc))
        raise SystemExit(1)
