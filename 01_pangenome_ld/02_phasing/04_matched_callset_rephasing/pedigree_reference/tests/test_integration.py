#!/usr/bin/env python3
"""Meaningful end-to-end fixture; requires real bcftools, WhatsHap and pysam."""
import argparse
import csv
import json
import os
import subprocess
import sys
from pathlib import Path

import pysam

WORKFLOW = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(WORKFLOW))
from gz3_report import holm_adjust, pair_stats

def rows(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter='\t'))

def write_bcf(path, chrom, sample, records, role, chrom_index):
    header = pysam.VariantHeader()
    header.contigs.add(chrom, length=100000)
    header.formats.add('GT', 1, 'String', 'Genotype')
    header.formats.add('PS', 1, 'Integer', 'Phase set')
    header.info.add('SVTYPE', 1, 'String', 'SV type')
    header.info.add('SVLEN', 1, 'Integer', 'SV length')
    if sample:
        header.add_sample(sample)
    path.parent.mkdir(parents=True, exist_ok=True)
    with pysam.VariantFile(str(path), 'wb', header=header) as out:
        for pos, ref, alt, kind in records:
            if role == 'raw_eligible' and pos == 4200:
                alt = 'G'  # a different exact allele is not a common marker
            r = out.new_record(contig=chrom, start=pos-1, stop=pos-1+len(ref),
                               id=kind, alleles=(ref, alt))
            if kind in ('INS', 'DEL', 'INV'):
                r.info['SVTYPE'], r.info['SVLEN'] = kind, 50
            if sample:
                gt = (0, 1)
                if role == 'assembly_native' and sample == 'S1' and pos == 1800 and chrom_index == 22:
                    gt = (1, 0)
                if role == 'assembly_statistical':
                    if sample == 'S1' and pos in ((1200, 2400) if chrom_index == 22 else (1200,)):
                        gt = (1, 0)
                    if sample == 'S2' and (pos in (1000, 1200, 1400, 1600) or pos == 2400):
                        gt = (1, 0)  # entire reversed block is equivalent
                    if sample == 'S4' and pos >= 1600 or (sample == 'S4' and pos == 1200):
                        gt = (1, 0)  # a three-switch run, not isolated flips
                if role == 'raw_eligible' and pos == 3000:
                    gt = (0, None)
                r.samples[sample]['GT'] = gt
                r.samples[sample].phased = role != 'raw_eligible'
                # S1/S3/S4 have missing PS: chromosome-wide phase is confirmed.
                if sample == 'S2':
                    ps = 9
                    if role == 'assembly_native':
                        ps = 1 if pos < 1800 else 2
                    if role == 'assembly_statistical':
                        ps = 1 if pos < 2200 else 3
                    r.samples[sample]['PS'] = ps
            out.write(r)
    subprocess.run([os.environ.get('BCFTOOLS', 'bcftools'), 'index', '-f', str(path)], check=True)

def fixture(root):
    assembly, pedigree = root / 'assembly_results', root / 'pedigree_results'
    samples = ['S1', 'S2', 'S3', 'S4']
    (root / 'samples.list').write_text('\n'.join(samples) + '\n')
    for chrom_index in (21, 22):
        chrom = f'chr{chrom_index}'
        markers = [(100, 'A', 'C', 'scaffold_in_panel'), (120, 'A', 'G', 'scaffold_not_in_panel'),
                   (1000, 'A', 'C', 'SNP'), (1200, 'A', 'A'+'C'*50, 'INS'),
                   (1400, 'A', 'AC', 'INDEL'), (1600, 'A'+'C'*50, 'A', 'DEL'),
                   (1800, 'A', 'G', 'SNP'), (2000, 'A', 'T', 'SNP'),
                   (2200, 'A', 'C', 'SNP'), (2400, 'A'+'C'*50, 'A'+'G'*50, 'INV'),
                   (2600, 'A', 'G', 'SNP'), (2800, 'A', 'AT', 'INDEL'),
                   (3000, 'A', 'C', 'raw_partial'), (3600, 'A', 'C', 'raw_duplicate'),
                   (3800, 'A', 'G', 'trio_duplicate'), (4200, 'A', 'T', 'allele_mismatch')]
        if chrom_index == 21:
            markers = [r for r in markers if r[0] < 2200 or r[0] >= 3000]
        prep = assembly / 'prepared' / chrom
        prep.mkdir(parents=True)
        panel = [r for r in markers if r[0] in (100, 2200, 2400, 2600, 2800)]
        scaffold = [r for r in markers if r[0] in (100, 120)]
        write_bcf(prep / 'panel.sites.bcf', chrom, None, panel, 'panel', chrom_index)
        write_bcf(prep / 'scaffold.sites.bcf', chrom, None, scaffold, 'scaffold', chrom_index)
        (prep / 'source_manifest.json').write_text('{}\n')
        (prep / 'excluded_positions.tsv').write_text('')
        for sample in samples:
            a = assembly / 'assembly' / chrom / sample
            p = pedigree / 'strict' / chrom / sample
            (a / 'ALL_NON_SCAFFOLD').mkdir(parents=True)
            (p / 'input').mkdir(parents=True)
            (a / 'SER_FER.complete').touch()
            (p / 'SER_FER.complete').touch()
            for folder, mode in ((a, 'assembly'), (p, 'strict')):
                (folder / 'run_info.tsv').write_text(f'reference_mode\t{mode}\nchromosome\t{chrom}\nsample\t{sample}\n')
            truth_markers = [r for r in markers if sample != 'S3' or r[0] in (100, 120, 1000)]
            for role, path, data in [
                    ('assembly_native', a / 'ALL_NON_SCAFFOLD/reference.bcf', markers),
                    ('assembly_statistical', a / 'ALL_NON_SCAFFOLD/statistical.bcf', markers),
                    ('reference', p / 'input/reference.bcf', truth_markers),
                    ('raw_eligible', p / 'input/raw.eligible.bcf', truth_markers)]:
                write_bcf(path, chrom, sample, data, role, chrom_index)
            (p / 'input/raw.duplicate_positions.tsv').write_text(f'{chrom}\t3600\n')
            (p / 'input/trio.duplicate_positions.tsv').write_text(f'{chrom}\t3800\n')
    return assembly, pedigree, root / 'samples.list'

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workdir', type=Path, required=True)
    args = parser.parse_args()
    root = args.workdir.resolve()
    root.mkdir(parents=True, exist_ok=True)
    if (root / 'fixture_created').exists():
        raise ValueError('Use a fresh test workdir')
    assembly, pedigree, samples = fixture(root)
    (root / 'fixture_created').touch()
    env = os.environ.copy()
    env.update(ASSEMBLY_RESULTS=str(assembly), PEDIGREE_RESULTS=str(pedigree),
               GZ3_TEST_FIXTURE='1', BOOTSTRAPS='200')
    output = root / 'results'

    def run(command, expected=0, label=''):
        result = subprocess.run([str(x) for x in command], env=env, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        log = root / ((label or f'command_{run.number}') + '.log')
        log.write_text(result.stdout)
        run.number += 1
        if result.returncode != expected:
            raise AssertionError(f'Unexpected exit {result.returncode}, expected {expected}: {command}\n{result.stdout[-10000:]}')
        return result
    run.number = 0
    run(['bash', WORKFLOW / '00.check_inputs.sh', 'chr22', samples], label='preflight')
    for chrom in ('chr21', 'chr22'):
        run(['bash', WORKFLOW / '01.run_chr.sh', chrom, output, samples], label='run_' + chrom)
    s1 = output / 'strict/chr22/S1'
    counts = rows(s1 / 'ALL_NON_SCAFFOLD/counts.tsv')
    native, statistical = counts
    assert native['method'] == 'assembly_native' and statistical['method'] == 'assembly_statistical'
    assert (int(native['N_variants']), int(native['P_pairs']), int(native['S_switches']), int(native['F_flips'])) == (10, 9, 2, 1), counts
    assert (int(statistical['N_variants']), int(statistical['P_pairs']), int(statistical['S_switches']), int(statistical['F_flips'])) == (10, 9, 4, 2), counts
    for scope, n in [('OUT_OF_PANEL', 6), ('IN_PANEL_NON_SCAFFOLD', 4)]:
        assert {r['N_input_markers'] for r in rows(s1 / scope / 'counts.tsv')} == {str(n)}
    selected = {r.pos for r in pysam.VariantFile(str(s1 / 'ALL_NON_SCAFFOLD/reference.bcf'))}
    assert selected == set(range(1000, 2801, 200)), selected
    sel_audit = {r['metric']: r['value'] for r in rows(s1 / 'marker_selection.tsv')}
    assert sel_audit['actual_scaffold_alleles_removed'] == '2'  # including S\P
    classes = rows(s1 / 'ALL_NON_SCAFFOLD/classes.tsv')
    sv = next(r for r in classes if r['method'] == 'assembly_statistical' and r['level'] == 'broad' and r['variant_class'] == 'SV')
    assert (int(sv['F_isolated']), int(sv['N_variants'])) == (2, 3), sv
    s2 = rows(output / 'strict/chr22/S2/ALL_NON_SCAFFOLD/counts.tsv')
    assert {r['n_blocks_with_pairs'] for r in s2} == {'3'}, s2
    assert all(int(r['S_switches']) < 4 for r in s2), s2
    s3 = rows(output / 'strict/chr22/S3/ALL_NON_SCAFFOLD/counts.tsv')
    assert all(r['N_input_markers'] == '1' and r['N_variants'] == '0' and r['P_pairs'] == '0' for r in s3)
    s4 = rows(output / 'strict/chr22/S4/ALL_NON_SCAFFOLD/classes.tsv')
    s4_overall = next(r for r in s4 if r['method'] == 'assembly_statistical' and r['level'] == 'overall')
    assert int(s4_overall['F_isolated']) == 0 and int(s4_overall['F_lower']) == 1, s4_overall
    run(['bash', WORKFLOW / '02.merge_stats_plot.sh', output, samples, 'chr21', 'chr22'], label='report')
    report = (output / 'latest_chr21_chr22_report').resolve()
    summary = rows(report / 'ser_fer.individual.tsv')
    r = next(r for r in summary if r['sample'] == 'S1' and r['scope'] == 'ALL_NON_SCAFFOLD' and r['method'] == 'assembly_statistical')
    assert int(r['N_variants']) == 16 and int(r['P_pairs']) == 14
    assert abs(float(r['SER']) - 6/14) < 1e-12 and abs(float(r['FER_per_variant']) - 3/16) < 1e-12, r
    assert all(r['chromosome_coverage'] == 'COMPLETE' for r in summary)
    assert all(r['SER'] == 'NA' for r in summary if r['sample'] == 'S3')
    tests = rows(report / 'paired_tests.tsv')
    assert len(tests) == 24 and all(int(r['n_pairs']) <= 3 for r in tests)
    assert len(list((report / 'plots').glob('*.pdf'))) == 3
    assert len(list((report / 'plots').glob('*.svg'))) == 3
    assert '<text ' in (report / 'plots/gz3_SER_FER.svg').read_text()
    run(['bash', WORKFLOW / '02.merge_stats_plot.sh', output, samples], expected=2, label='incomplete_report')
    incomplete = [p for p in (output / 'reports').iterdir() if p.name.startswith('autosomes.')][0]
    assert json.loads((incomplete / 'report.json').read_text())['status'] == 'INCOMPLETE'
    assert not (incomplete / 'paired_tests.tsv').exists() and not (incomplete / 'plots').exists()
    # All-zero paired differences produce P=1 rather than an exception or NaN.
    zero_dir = root / 'zero_difference_stats'
    zero_dir.mkdir()
    zero_individual = []
    for sample in ['Z1', 'Z2', 'Z3']:
        for scope in ['ALL_NON_SCAFFOLD', 'OUT_OF_PANEL', 'IN_PANEL_NON_SCAFFOLD']:
            for method in ['assembly_native', 'assembly_statistical']:
                zero_individual.append(dict(sample=sample, scope=scope, method=method, chromosome_coverage='COMPLETE',
                                            S_switches=0, F_flips=0, nonflip_switches=0, H_hamming=0, P_pairs=9, N_variants=10))
    zero_tests, _, _ = pair_stats(zero_individual, [], zero_dir, 100, 42)
    assert all(r['p_raw'] == 1 and r['p_holm'] == 1 for r in zero_tests if r['test_family'] == 'core')
    h = [{'test_family': 'x', 'p_raw': p, 'p_holm': 'NA'} for p in [.01, .04, .03]]
    holm_adjust(h)
    assert [r['p_holm'] for r in h] == [.03, .06, .06]
    print('PASS: two chromosomes; four samples; native WhatsHap counts; identical denominators;')
    print('scaffold including S\\P excluded; original raw missing GT and duplicate positions excluded;')
    print('common phase-block refinement; reversed block labels; isolated and ambiguous flip runs;')
    print('one/zero-marker NA; weighted autosomal aggregation; paired tests/Holm/all-zero handling;')
    print('editable plots and complete-only reporting.')
    print('Report for visual inspection: ' + str(report))

if __name__ == '__main__':
    main()
