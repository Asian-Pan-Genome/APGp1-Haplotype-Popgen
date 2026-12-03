#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from locityper_core import CATEGORY_ORDER, DEFAULT_DELTA_QV_THRESHOLD, DEFAULT_NO_CALL_THRESHOLD, DEFAULT_QV_CAP, CohortDefinition, category_counts, classify_cohort, read_sample_population, write_tsv
QV_BIN_EDGES = [-np.inf, 20, 25, 30, 35, 40, 45, np.inf]
QV_BIN_LABELS = ['<20', '20-25', '25-30', '30-35', '35-40', '40-45', '>45']

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description='Reproduce the revised 260-sample Locityper classification.', formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('--workdir', default='work')
    parser.add_argument('--sample-pop', required=True)
    parser.add_argument('--matched-eas-samples', required=True)
    parser.add_argument('--outdir', default='results')
    parser.add_argument('--qv-cap', type=float, default=DEFAULT_QV_CAP)
    parser.add_argument('--no-call-threshold', type=float, default=DEFAULT_NO_CALL_THRESHOLD)
    parser.add_argument('--delta-qv-threshold', type=float, default=DEFAULT_DELTA_QV_THRESHOLD)
    parser.add_argument('--expected-counts', default='3,54,211', help='Expected refractory, saturated, responsive counts; set empty to disable.')
    return parser.parse_args()

def read_prepared(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep='\t', na_values=['NA'], keep_default_na=True)
    for column in [col for col in df.columns if col.startswith('is_no_call')]:
        if df[column].dtype != bool:
            df[column] = df[column].astype(str).map({'True': True, 'False': False})
    return df

def add_qv_bins(panel: pd.DataFrame) -> pd.DataFrame:
    out = panel.copy()
    qv = out['selected_qv'].replace(np.inf, 46.0)
    out['qv_bin'] = pd.cut(qv, bins=QV_BIN_EDGES, labels=QV_BIN_LABELS, right=False)
    out['qv_bin'] = out['qv_bin'].cat.add_categories(['No call']).fillna('No call')
    return out

def build_qv_summaries(panel_plus: pd.DataFrame, panel_minus: pd.DataFrame, sample_population: pd.DataFrame, matched_eas: set[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    combined = pd.concat([add_qv_bins(panel_plus), add_qv_bins(panel_minus)], ignore_index=True)
    combined = combined.merge(sample_population, on='sample', how='left', validate='many_to_one')
    combined['population_group'] = np.where(combined['population'] == 'EAS', 'EAS', 'Non-EAS')
    subsets = [('All', combined), ('EAS_matched', combined[combined['sample'].isin(matched_eas)]), ('Non-EAS', combined[combined['population'] != 'EAS'])]
    rows = []
    locus_rows = []
    bins = QV_BIN_LABELS + ['No call']
    for population_group, subset in subsets:
        for panel_name, panel_group in subset.groupby('panel', observed=True):
            total = len(panel_group)
            for qv_bin in bins:
                count = int((panel_group['qv_bin'].astype(str) == qv_bin).sum())
                rows.append({'population_group': population_group, 'panel': panel_name, 'qv_bin': qv_bin, 'count': count, 'fraction': count / total if total else np.nan, 'total_haplotypes': total})
            for locus, locus_group in panel_group.groupby('locus', observed=True):
                locus_total = len(locus_group)
                for qv_bin in bins:
                    count = int((locus_group['qv_bin'].astype(str) == qv_bin).sum())
                    locus_rows.append({'locus': locus, 'population_group': population_group, 'panel': panel_name, 'qv_bin': qv_bin, 'count': count, 'fraction': count / locus_total if locus_total else np.nan, 'total_haplotypes': locus_total})
    return (pd.DataFrame(rows), pd.DataFrame(locus_rows))

def main() -> None:
    args = parse_args()
    workdir = Path(args.workdir)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    panel_plus = read_prepared(workdir / 'panel_plus.prepared.tsv.gz')
    panel_minus = read_prepared(workdir / 'panel_minus.prepared.tsv.gz')
    paired = read_prepared(workdir / 'paired_haplotypes.tsv.gz')
    sample_population = read_sample_population(args.sample_pop)
    all_samples = tuple(sorted(set(panel_plus['sample']).union(panel_minus['sample'])))
    matched_eas = tuple(pd.read_csv(args.matched_eas_samples, header=None)[0].astype(str).tolist())
    missing = sorted(set(matched_eas) - set(all_samples))
    if missing:
        raise ValueError(f'Matched EAS samples absent from evaluation tables: {missing}')
    full_cohort = CohortDefinition(name='full_260_legacy', samples=all_samples, eas_samples=matched_eas, non_eas_samples=tuple((sample for sample in all_samples if sample_population.set_index('sample').loc[sample, 'population'] != 'EAS')))
    classification = classify_cohort(panel_plus, panel_minus, paired, full_cohort, qv_cap=args.qv_cap, no_call_threshold=args.no_call_threshold, delta_qv_threshold=args.delta_qv_threshold)
    counts = category_counts(classification)
    if args.expected_counts:
        expected_values = [int(value) for value in args.expected_counts.split(',')]
        expected = dict(zip(CATEGORY_ORDER, expected_values, strict=True))
        observed = counts.set_index('category')['n_loci'].to_dict()
        if observed != expected:
            raise RuntimeError(f'Full-cohort classification was not reproduced: observed={observed}, expected={expected}')
    write_tsv(classification, outdir / 'full260_default_classification.tsv')
    write_tsv(counts, outdir / 'full260_category_counts.tsv')
    qv_summary, locus_qv_summary = build_qv_summaries(panel_plus, panel_minus, sample_population, set(matched_eas))
    write_tsv(qv_summary, outdir / 'global_qv_bin_summary.tsv')
    write_tsv(locus_qv_summary, outdir / 'locus_qv_bin_summary.tsv')
    print(counts.to_string(index=False))
    print(f'Wrote full-cohort classification to {outdir}')
if __name__ == '__main__':
    main()
