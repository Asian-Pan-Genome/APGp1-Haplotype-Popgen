#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd
from locityper_core import DIRECT_CALL_PREFIXES, merge_panel_haplotypes, read_and_prepare_eval, read_sample_population, write_tsv

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description='Prepare legacy-compatible APGp1+ and APGp1- Locityper metrics.', formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('--panel-plus-eval', required=True)
    parser.add_argument('--panel-minus-eval', required=True)
    parser.add_argument('--sample-pop', required=True)
    parser.add_argument('--outdir', default='work')
    parser.add_argument('--direct-call-prefixes', default=','.join(DIRECT_CALL_PREFIXES), help='Sample prefixes using qv/div rather than avail_qv/avail_div in APGp1-.')
    return parser.parse_args()

def panel_audit(panel: pd.DataFrame, panel_label: str) -> pd.DataFrame:
    return pd.DataFrame([{'panel': panel_label, 'n_rows': len(panel), 'n_samples': panel['sample'].nunique(), 'n_loci': panel['locus'].nunique(), 'n_sample_locus_pairs': panel[['sample', 'locus']].drop_duplicates().shape[0], 'n_selected_qv_missing': int(panel['is_no_call'].sum()), 'selected_qv_missing_fraction': float(panel['is_no_call'].mean()), 'n_direct_call_rows': int((panel['metric_source'] == 'direct_call').sum()), 'n_availability_rows': int((panel['metric_source'] == 'availability').sum())}])

def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    prefixes = tuple((value.strip() for value in args.direct_call_prefixes.split(',') if value.strip()))
    sample_population = read_sample_population(args.sample_pop)
    panel_plus = read_and_prepare_eval(args.panel_plus_eval, panel_name='APGp1+', use_direct_call_prefixes=())
    panel_minus = read_and_prepare_eval(args.panel_minus_eval, panel_name='APGp1-', use_direct_call_prefixes=prefixes)
    paired = merge_panel_haplotypes(panel_plus, panel_minus, sample_population)
    panel_plus.to_csv(outdir / 'panel_plus.prepared.tsv.gz', sep='\t', index=False, compression='gzip', na_rep='NA')
    panel_minus.to_csv(outdir / 'panel_minus.prepared.tsv.gz', sep='\t', index=False, compression='gzip', na_rep='NA')
    paired.to_csv(outdir / 'paired_haplotypes.tsv.gz', sep='\t', index=False, compression='gzip', na_rep='NA')
    audit = pd.concat([panel_audit(panel_plus, 'APGp1+'), panel_audit(panel_minus, 'APGp1-')], ignore_index=True)
    paired_audit = pd.DataFrame([{'panel': 'paired_inner_join', 'n_rows': len(paired), 'n_samples': paired['sample'].nunique(), 'n_loci': paired['locus'].nunique(), 'n_sample_locus_pairs': paired[['sample', 'locus']].drop_duplicates().shape[0], 'n_selected_qv_missing': int(paired['is_no_call_plus'].sum() + paired['is_no_call_minus'].sum()), 'selected_qv_missing_fraction': float(pd.concat([paired['is_no_call_plus'], paired['is_no_call_minus']]).mean()), 'n_direct_call_rows': int((paired['metric_source_plus'] == 'direct_call').sum() + (paired['metric_source_minus'] == 'direct_call').sum()), 'n_availability_rows': int((paired['metric_source_plus'] == 'availability').sum() + (paired['metric_source_minus'] == 'availability').sum())}])
    write_tsv(pd.concat([audit, paired_audit], ignore_index=True), outdir / 'preparation_audit.tsv')
    pairing_by_locus = paired.groupby('locus', observed=True).agg(n_paired_haplotypes=('sample', 'size'), n_paired_samples=('sample', 'nunique'), n_missing_plus=('is_no_call_plus', 'sum'), n_missing_minus=('is_no_call_minus', 'sum')).reset_index()
    write_tsv(pairing_by_locus, outdir / 'pairing_audit_by_locus.tsv')
    print(f'Prepared APGp1+ rows: {len(panel_plus):,}')
    print(f'Prepared APGp1- rows: {len(panel_minus):,}')
    print(f'Paired haplotype rows: {len(paired):,}')
    print(f'Output directory: {outdir}')
if __name__ == '__main__':
    main()
