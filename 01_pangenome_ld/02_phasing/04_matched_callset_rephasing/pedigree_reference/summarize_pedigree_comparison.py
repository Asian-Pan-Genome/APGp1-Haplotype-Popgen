#!/usr/bin/env python3
"""Aggregate pedigree-relative counts, test paired individuals and plot phasing rates."""
import argparse
import csv
import hashlib
import json
import math
import os
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from compare_pedigree_phase import (VERSION, SCOPES, METHODS, TOTAL_FIELDS, COUNT_FIELDS,
                          BASE_CLASSES, read_tsv, write_tsv, write_json, samples_from)

CORE_RATES = {'SER': ('S_switches', 'P_pairs'), 'FER_per_variant': ('F_flips', 'N_variants'),
              'nonflip_SER': ('nonflip_switches', 'P_pairs'),
              'Hamming_rate': ('H_hamming', 'N_variants')}
MAIN_CLASSES = (('broad', 'SNP'), ('broad', 'INDEL'), ('broad', 'SV'),
                ('sv_class', 'INS'), ('sv_class', 'DEL'), ('sv_class', 'OTHER'))
META_FIELDS = ['sample', 'scope', 'method', 'chromosome_coverage', 'n_chromosomes',
               'n_expected_chromosomes', 'chromosomes', 'missing_chromosomes']

def fraction(a, b):
    return a / b if b else 'NA'

def finite(value):
    try:
        return math.isfinite(float(value))
    except (ValueError, TypeError):
        return False

def load_unit(root, chrom, sample):
    unit = root / 'strict' / chrom / sample
    if not (unit / 'PEDIGREE_COMPARISON.complete').is_file():
        raise ValueError('Missing PEDIGREE_COMPARISON.complete')
    all_totals, all_classes, hashes = {}, {}, {}
    for scope in SCOPES:
        d = unit / scope
        qc = json.loads((d / 'qc.json').read_text())
        if any(qc.get(k) != v for k, v in [('version', VERSION), ('status', 'PASS'),
                                         ('sample', sample), ('chrom', chrom), ('scope', scope)]):
            raise ValueError('Scope QC metadata/status mismatch')
        totals = {}
        for row in read_tsv(d / 'counts.tsv'):
            method = row['method']
            if method not in METHODS or method in totals or any(row[k] != v for k, v in
                    [('sample', sample), ('chrom', chrom), ('scope', scope)]):
                raise ValueError('Duplicate/unexpected totals row')
            totals[method] = {k: int(row[k]) for k in TOTAL_FIELDS}
            if any(v < 0 for v in totals[method].values()):
                raise ValueError('Negative totals')
            expected_qc = next(r for r in qc['totals'] if r['method'] == method)
            if any(totals[method][k] != int(expected_qc[k]) for k in TOTAL_FIELDS):
                raise ValueError('Counts TSV/QC mismatch')
        if set(totals) != set(METHODS):
            raise ValueError('Both phase methods are required')
        denom_fields = ('N_input_markers', 'N_variants', 'P_pairs', 'n_blocks_with_pairs', 'n_singleton_blocks')
        if any(totals[METHODS[0]][k] != totals[METHODS[1]][k] for k in denom_fields):
            raise ValueError('Different evaluation denominators between methods')
        classes = {m: {} for m in METHODS}
        for row in read_tsv(d / 'classes.tsv'):
            m = row['method']
            c = (row['level'], row['variant_class'])
            if m not in classes or c in classes[m] or any(row[k] != v for k, v in
                    [('sample', sample), ('chrom', chrom), ('scope', scope)]):
                raise ValueError('Duplicate/unexpected class row')
            values = tuple(int(row[k]) for k in COUNT_FIELDS)
            n, interior, iso, unique, lo, hi = values
            if not 0 <= iso <= unique <= lo <= hi <= interior <= n:
                raise ValueError('Invalid class counts')
            classes[m][c] = values
        a, b = (classes[m] for m in METHODS)
        if set(a) != set(b) or not BASE_CLASSES <= set(a) or any(a[c][:2] != b[c][:2] for c in a):
            raise ValueError('Class denominators differ between phase methods')
        for method in METHODS:
            overall = classes[method][('overall', 'ALL')]
            t = totals[method]
            if overall[0] != t['N_variants'] or overall[4:] != (t['F_flips'], t['F_flips']):
                raise ValueError('Class counts do not reproduce WhatsHap totals')
        all_totals[scope], all_classes[scope] = totals, classes
        hashes[scope] = qc['marker_class_block_sha256']
    return all_totals, all_classes, hashes

def merge_counts(root, samples, chroms, destination):
    count_sums = defaultdict(Counter)
    class_sums = defaultdict(lambda: [0] * len(COUNT_FIELDS))
    seen = defaultdict(list)
    classes_per_scope = {scope: set(BASE_CLASSES) for scope in SCOPES}
    audit = []
    for sample in samples:
        for chrom in chroms:
            try:
                totals, classes, hashes = load_unit(root, chrom, sample)
                for scope in SCOPES:
                    seen[(sample, scope)].append(chrom)
                    for method in METHODS:
                        count_sums[(sample, scope, method)].update(totals[scope][method])
                        for category, values in classes[scope][method].items():
                            classes_per_scope[scope].add(category)
                            target = class_sums[(sample, scope, method, *category)]
                            for i, value in enumerate(values):
                                target[i] += value
                    audit.append({'sample': sample, 'chrom': chrom, 'scope': scope, 'status': 'PASS',
                                  'detail': '', 'marker_class_block_sha256': hashes[scope]})
            except (ValueError, OSError, KeyError, StopIteration, csv.Error) as exc:
                for scope in SCOPES:
                    audit.append({'sample': sample, 'chrom': chrom, 'scope': scope,
                                  'status': 'UNRESOLVED', 'detail': str(exc), 'marker_class_block_sha256': ''})
    individual, flip_rows = [], []
    for sample in samples:
        for scope in SCOPES:
            found = seen[(sample, scope)]
            missing = [c for c in chroms if c not in found]
            common_meta = {'sample': sample, 'scope': scope,
                           'chromosome_coverage': 'COMPLETE' if not missing else 'PARTIAL' if found else 'NO_DATA',
                           'n_chromosomes': len(found), 'n_expected_chromosomes': len(chroms),
                           'chromosomes': ','.join(found) or '.', 'missing_chromosomes': ','.join(missing) or '.'}
            for method in METHODS:
                meta = {**common_meta, 'method': method}
                c = count_sums[(sample, scope, method)]
                row = {**meta, **{k: c[k] for k in TOTAL_FIELDS}}
                row.update({rate: fraction(c[n], c[d]) for rate, (n, d) in CORE_RATES.items()})
                individual.append(row)
                for level, category in sorted(classes_per_scope[scope]):
                    values = class_sums[(sample, scope, method, level, category)]
                    item = {**meta, 'level': level, 'variant_class': category,
                            **dict(zip(COUNT_FIELDS, values)),
                            'isolated_FER': fraction(values[2], values[0]),
                            'unique_FER': fraction(values[3], values[0]),
                            'FER_lower': fraction(values[4], values[0]), 'FER_upper': fraction(values[5], values[0])}
                    flip_rows.append(item)
    write_tsv(destination / 'ser_fer.individual.tsv', [*META_FIELDS, *TOTAL_FIELDS, *CORE_RATES], individual)
    write_tsv(destination / 'isolated_flip.individual.tsv',
              [*META_FIELDS, 'level', 'variant_class', *COUNT_FIELDS,
               'isolated_FER', 'unique_FER', 'FER_lower', 'FER_upper'], flip_rows)
    write_tsv(destination / 'coverage_audit.tsv',
              ['sample', 'chrom', 'scope', 'status', 'detail', 'marker_class_block_sha256'], audit)
    return individual, flip_rows, audit

def holm_adjust(rows):
    for family in sorted({r['test_family'] for r in rows}):
        selected = [r for r in rows if r['test_family'] == family and finite(r['p_raw'])]
        ordered = sorted(selected, key=lambda r: r['p_raw'])
        adjusted = 0.0
        for i, row in enumerate(ordered):
            adjusted = max(adjusted, (len(ordered) - i) * row['p_raw'])
            row['p_holm'] = min(1.0, adjusted)
            row['n_tests_in_family'] = len(ordered)

def pair_stats(individual, classes, destination, bootstraps, seed):
    import numpy as np
    from scipy.stats import wilcoxon
    rng = np.random.default_rng(seed)
    tests, paired_rows, descriptive = [], [], []
    for scope in SCOPES:
        specifications = [('core', 'overall', 'ALL', metric, numerator, denominator,
                           [r for r in individual if r['scope'] == scope])
                          for metric, (numerator, denominator) in CORE_RATES.items()]
        specifications += [('isolated_flip', level, category, 'isolated_FER', 'F_isolated', 'N_variants',
                            [r for r in classes if r['scope'] == scope and r['level'] == level and r['variant_class'] == category])
                           for level, category in MAIN_CLASSES]
        for family, level, category, metric, numerator, denominator, rows in specifications:
            by_sample = defaultdict(dict)
            for row in rows:
                if row['chromosome_coverage'] == 'COMPLETE':
                    by_sample[row['sample']][row['method']] = row
            pairs = []
            for sample, methods in sorted(by_sample.items()):
                if set(methods) != set(METHODS):
                    continue
                native, statistical = (methods[m] for m in METHODS)
                if native[denominator] != statistical[denominator]:
                    raise ValueError('Unequal paired denominators during statistical analysis')
                den = native[denominator]
                if not den:
                    continue
                a = native[numerator] / den
                b = statistical[numerator] / den
                delta = (statistical[numerator] - native[numerator]) / den
                pairs.append((sample, a, b, delta, native[numerator], statistical[numerator], den))
                paired_rows.append({'sample': sample, 'scope': scope, 'level': level,
                                    'variant_class': category, 'metric': metric,
                                    'native_numerator': native[numerator], 'statistical_numerator': statistical[numerator],
                                    'denominator': den, 'assembly_native': a, 'assembly_statistical': b,
                                    'delta_statistical_minus_native': delta})
            for i, method in enumerate(METHODS):
                values = np.array([x[i + 1] for x in pairs], dtype=float)
                data = {'scope': scope, 'level': level, 'variant_class': category, 'metric': metric,
                        'method': method, 'n_individuals': len(values),
                        'mean': float(np.mean(values)) if len(values) else 'NA',
                        'sd': float(np.std(values, ddof=1)) if len(values) > 1 else 'NA',
                        'median': float(np.median(values)) if len(values) else 'NA',
                        'q25': float(np.quantile(values, .25)) if len(values) else 'NA',
                        'q75': float(np.quantile(values, .75)) if len(values) else 'NA',
                        'pooled_numerator': sum(x[i + 4] for x in pairs),
                        'pooled_denominator': sum(x[6] for x in pairs)}
                data['pooled_rate'] = fraction(data['pooled_numerator'], data['pooled_denominator'])
                descriptive.append(data)
            # Nonflip SER and Hamming are descriptive; the planned core family has six tests.
            if family == 'core' and metric not in {'SER', 'FER_per_variant'}:
                continue
            delta = np.array([x[3] for x in pairs], dtype=float)
            n = len(delta)
            result = {'test_family': family, 'scope': scope, 'level': level, 'variant_class': category,
                      'metric': metric, 'n_pairs': n, 'n_nonzero_differences': int(np.count_nonzero(delta)),
                      'W': 'NA', 'p_raw': 'NA', 'p_holm': 'NA', 'n_tests_in_family': 0,
                      'mean_delta': float(np.mean(delta)) if n else 'NA',
                      'median_delta': float(np.median(delta)) if n else 'NA',
                      'mean_delta_ci95_low': 'NA', 'mean_delta_ci95_high': 'NA',
                      'delta_unit': 'fraction_statistical_minus_native',
                      'test': 'two-sided paired Wilcoxon; zero_method=wilcox; normal approximation with tie correction',
                      'status': 'NO_EVALUABLE_PAIRS' if not n else 'TOO_FEW_PAIRS' if n < 2 else 'TESTED'}
            if n:
                draws = np.mean(delta[rng.integers(0, n, size=(bootstraps, n))], axis=1)
                result['mean_delta_ci95_low'], result['mean_delta_ci95_high'] = map(float, np.quantile(draws, [.025, .975]))
            if n >= 2:
                if np.any(delta):
                    import warnings
                    with warnings.catch_warnings():
                        warnings.simplefilter('ignore', UserWarning)
                        test = wilcoxon(delta, alternative='two-sided', zero_method='wilcox',
                                        correction=False, method='approx')
                    result['W'], result['p_raw'] = float(test.statistic), float(test.pvalue)
                else:
                    result['W'], result['p_raw'] = 0.0, 1.0
                    result['status'] = 'ALL_DIFFERENCES_ZERO'
            tests.append(result)
    holm_adjust(tests)
    write_tsv(destination / 'paired_plot_data.tsv',
              ['sample', 'scope', 'level', 'variant_class', 'metric', 'native_numerator',
               'statistical_numerator', 'denominator', 'assembly_native', 'assembly_statistical',
               'delta_statistical_minus_native'], paired_rows)
    write_tsv(destination / 'descriptive_statistics.tsv',
              ['scope', 'level', 'variant_class', 'metric', 'method', 'n_individuals', 'mean', 'sd',
               'median', 'q25', 'q75', 'pooled_numerator', 'pooled_denominator', 'pooled_rate'], descriptive)
    write_tsv(destination / 'paired_tests.tsv',
              ['test_family', 'scope', 'level', 'variant_class', 'metric', 'n_pairs', 'n_nonzero_differences',
               'W', 'p_raw', 'p_holm', 'n_tests_in_family', 'mean_delta', 'median_delta',
               'mean_delta_ci95_low', 'mean_delta_ci95_high', 'delta_unit', 'test', 'status'], tests)
    return tests, paired_rows, descriptive

def plot_results(paired, tests, destination, chromosome_label):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib import font_manager
    try:
        fallback = font_manager.findfont(font_manager.FontProperties(family='Arial'), fallback_to_default=False)
    except ValueError:
        fallback = font_manager.findfont(font_manager.FontProperties(family='Liberation Sans'), fallback_to_default=True)
    actual_family = font_manager.FontProperties(fname=fallback).get_name()
    plt.rcParams.update({'font.family': actual_family,
                         'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                         'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none'})
    colors = ['#57BCC8', '#8F8F8F']
    labels = ['Assembly-native', 'Assembly-statistical']
    scope_labels = {'ALL_NON_SCAFFOLD': 'All non-scaffold sites', 'OUT_OF_PANEL': 'Out-of-panel sites',
                    'IN_PANEL_NON_SCAFFOLD': 'In-panel non-scaffold sites'}
    rng = np.random.default_rng(436)

    def probability(value):
        if not finite(value):
            return 'P adj. = NA'
        return f'P adj. = {float(value):.2g}'

    def panel(ax, rows, test, positions=(0, 1), class_label=None):
        for row in rows:
            ax.plot(positions, [100 * row[m] for m in METHODS], color='#D4D4D4',
                    lw=.45, alpha=.35, zorder=1)
        for i, m in enumerate(METHODS):
            values = np.array([100 * r[m] for r in rows])
            if len(values):
                ax.scatter(positions[i] + rng.uniform(-.055, .055, len(values)), values,
                           s=8, color=colors[i], alpha=.45, linewidths=0, zorder=2)
                mean = float(np.mean(values))
                sd = float(np.std(values, ddof=1)) if len(values) > 1 else 0
                ax.errorbar(positions[i], mean, yerr=sd, fmt='o', color='black',
                            markersize=4, capsize=3, lw=1, zorder=3)
        x = sum(positions) / 2
        if class_label is None:
            ax.text(.5, 1.02, f'n = {len(rows)} pairs; ' + probability(test.get('p_holm', 'NA')),
                    ha='center', va='bottom', transform=ax.transAxes, fontsize=8)
        else:
            ax.text(x, -.15, class_label + f'\n(n = {len(rows)})', ha='center', va='top',
                    transform=ax.get_xaxis_transform(), fontsize=9)
        return probability(test.get('p_holm', 'NA'))

    def find_test(scope, metric, level='overall', category='ALL'):
        return next((r for r in tests if r['scope'] == scope and r['metric'] == metric
                     and r['level'] == level and r['variant_class'] == category), {})

    def save(fig, name):
        for suffix in ('pdf', 'svg', 'png'):
            fig.savefig(destination / (name + '.' + suffix), dpi=220, bbox_inches='tight')
        plt.close(fig)

    fig, axes = plt.subplots(2, 3, figsize=(12.8, 7.3), squeeze=False)
    for j, scope in enumerate(SCOPES):
        for i, (metric, ylabel) in enumerate([('SER', 'Switch discordance (%)'),
                                             ('FER_per_variant', 'Flip discordance (%)')]):
            ax = axes[i, j]
            rows = [r for r in paired if r['scope'] == scope and r['metric'] == metric]
            panel(ax, rows, find_test(scope, metric))
            ax.set_xticks([0, 1], ['Assembly-\nnative', 'Assembly-\nstatistical'])
            ax.set_xlim(-.35, 1.35)
            ax.set_ylim(bottom=0)
            if i == 0:
                ax.set_title(scope_labels[scope], pad=32)
            if j == 0:
                ax.set_ylabel(ylabel)
    fig.suptitle('Concordance with pedigree-informed phase' + chromosome_label, y=1.02)
    fig.text(.5, -.01, 'Points: individuals; black symbols: mean ± s.d.; paired lines connect the same individual.\n'
             'Adjusted P: paired Wilcoxon, Holm correction within evaluable SER/FER comparisons.', ha='center', fontsize=9)
    fig.tight_layout(w_pad=2, h_pad=3)
    save(fig, 'pedigree_comparison_SER_FER')
    for level, categories, name in [('broad', ['SNP', 'INDEL', 'SV'], 'pedigree_comparison_isolated_flip_broad'),
                                     ('sv_class', ['INS', 'DEL', 'OTHER'], 'pedigree_comparison_isolated_flip_SV_classes')]:
        fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.8), squeeze=False)
        for j, scope in enumerate(SCOPES):
            ax = axes[0, j]
            annotations = []
            for k, category in enumerate(categories):
                rows = [r for r in paired if r['scope'] == scope and r['metric'] == 'isolated_FER'
                        and r['level'] == level and r['variant_class'] == category]
                test = find_test(scope, 'isolated_FER', level, category)
                label = {'INDEL': 'Indel', 'OTHER': 'SV-Other', 'INS': 'SV-INS', 'DEL': 'SV-DEL'}.get(category, category)
                annotations.append(label + ': ' + panel(ax, rows, test,
                                   (k * 3, k * 3 + 1), class_label=label))
            ax.set_xticks([])
            ax.set_xlim(-.65, 7.65)
            ax.set_ylim(bottom=0)
            ax.set_title(scope_labels[scope])
            ax.text(.02, .98, '\n'.join(annotations), transform=ax.transAxes,
                    ha='left', va='top', fontsize=7)
            if j == 0:
                ax.set_ylabel('Isolated-flip discordance (%)')
        from matplotlib.lines import Line2D
        fig.legend([Line2D([], [], color=c, marker='o', linestyle='') for c in colors], labels,
                   loc='upper center', bbox_to_anchor=(.5, 1.08), ncol=2, frameon=False)
        fig.text(.5, -.04, 'Black symbols: mean ± s.d. Adjusted P: Holm correction within evaluable class-specific comparisons.\n'
                 'Flips are identified on pooled SNP–indel–SV marker chains within each common phase block.',
                 ha='center', fontsize=9)
        fig.tight_layout(w_pad=2)
        save(fig, name)
    write_json(destination / 'plot_settings.json', {'font_requested': 'Arial', 'font_resolved': fallback,
               'pdf_fonttype': 42, 'svg_fonttype': 'none', 'error_bars': 'mean ± sample standard deviation',
               'rates_displayed_as': 'percent', 'underlying_table_units': 'fraction'})

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', required=True, type=Path)
    p.add_argument('--samples', required=True)
    p.add_argument('--chromosomes', nargs='+', default=[f'chr{i}' for i in range(1, 23)])
    p.add_argument('--bootstraps', type=int, default=5000)
    p.add_argument('--seed', type=int, default=20261029)
    p.add_argument('--no-plots', action='store_true')
    args = p.parse_args()
    if args.bootstraps < 100:
        p.error('Use at least 100 bootstrap replicates')
    samples = samples_from(args.samples)
    chroms = args.chromosomes
    valid = {f'chr{i}' for i in range(1, 23)}
    if not chroms or len(chroms) != len(set(chroms)) or not set(chroms) <= valid:
        p.error('Use unique autosomal chromosome names')
    root = args.root.resolve()
    # Keep each report run isolated; partial runs cannot leave stale full-run plots.
    report_parent = root / 'reports'
    report_parent.mkdir(parents=True, exist_ok=True)
    tag = 'autosomes' if len(chroms) == 22 else '_'.join(chroms)
    target = Path(tempfile.mkdtemp(prefix=tag + '.', dir=report_parent))
    individual, classes, audit = merge_counts(root, samples, chroms, target)
    complete = all(r['status'] == 'PASS' for r in audit)
    report = {'version': VERSION, 'expected_individuals': len(samples), 'expected_chromosomes': chroms,
              'n_expected_units': len(samples) * len(chroms), 'status': 'COMPLETE' if complete else 'INCOMPLETE',
              'scope_status_counts': dict(Counter(r['status'] for r in audit)),
              'region_mask': None, 'actual_scaffold_excluded': True,
              'reference': 'strict pedigree-informed phase, using original raw-genotype eligibility',
              'interpretation': 'Pedigree concordance; assembly-native phase shared parental information with the reference.',
              'rate_aggregation': 'Sum counts across chromosomes within each individual, then divide; no cross-chromosome pairs',
              'bootstrap_unit': 'individual; paired mean difference; percentile 95% CI',
              'bootstraps': args.bootstraps, 'seed': args.seed,
              'effect_direction': 'positive delta means higher discordance for assembly-statistical phase',
              'multiple_testing': 'Holm separately for 6 SER/FER tests and 18 isolated-flip tests; untestable rows excluded'}
    if not complete:
        write_json(target / 'report.json', report)
        print('INCOMPLETE: audit and partial count tables saved to ' + str(target), file=sys.stderr)
        print('No statistical tests or plots were produced. Complete the missing/failed chromosome units and rerun.', file=sys.stderr)
        return 2
    tests, paired, descriptive = pair_stats(individual, classes, target, args.bootstraps, args.seed)
    if not args.no_plots:
        plots = target / 'plots'
        plots.mkdir()
        plot_results(paired, tests, plots, '' if len(chroms) == 22 else ' (' + ', '.join(chroms) + ')')
    write_json(target / 'report.json', report)
    notes = [
        'Pedigree-relative comparison of existing assembly-native and assembly-statistical phases',
        f'Individuals: {len(samples)}; chromosomes: {", ".join(chroms)}.',
        'Both estimates were compared with the same pedigree-informed phase on matched, phased heterozygous alleles.',
        'All actual assembly-derived scaffold alleles were excluded; no additional regional mask was applied.',
        'Each panel stratum was evaluated independently on its pooled SNP-indel-SV marker chain.',
        'Native assemblies and the pedigree reference share parental information: these are concordance comparisons, not independent estimates of assembly accuracy.',
        'Positive paired differences indicate more discordance for assembly-statistical phase.',
        'Rates in TSV files are fractions; multiply by 100 for percentages or percentage-point differences.',
        '', 'Numerical summary (individual medians; do not substitute pooled marker-level rates):']
    for scope in SCOPES:
        for metric in ('SER', 'FER_per_variant'):
            rows = [r for r in descriptive if r['scope'] == scope and r['metric'] == metric]
            test = next(r for r in tests if r['scope'] == scope and r['metric'] == metric)
            values = '; '.join(r['method'] + '=' + (f"{100*r['median']:.5g}%" if finite(r['median']) else 'NA') for r in rows)
            notes.append(f"{scope}, {metric}: {values}; n={test['n_pairs']}; P_raw={test['p_raw']}; P_Holm={test['p_holm']}.")
    (target / 'interpretation_and_numbers.txt').write_text('\n'.join(notes) + '\n')
    # Point only to successfully finished reports; never silently publish partial results.
    link = root / ('latest_' + tag + '_report')
    if link.is_symlink():
        link.unlink()
    link.symlink_to(target.relative_to(root), target_is_directory=True)
    print('COMPLETE report: ' + str(target))
    print('Stable link: ' + str(link))
    return 0

if __name__ == '__main__':
    try:
        sys.exit(main())
    except (ValueError, OSError, KeyError, csv.Error) as exc:
        print('ERROR: ' + str(exc), file=sys.stderr)
        sys.exit(2)
