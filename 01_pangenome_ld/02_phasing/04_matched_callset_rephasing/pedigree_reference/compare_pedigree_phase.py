#!/usr/bin/env python3
"""Compare native and statistically rephased assemblies with pedigree-informed phase.

Both estimates use identical phased heterozygotes and common phase-block
boundaries. All exact alleles from the actual assembly scaffold are excluded."""
import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from collections import Counter
from contextlib import ExitStack
from itertools import groupby, zip_longest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'lib'))
from flip_decomposition import decompose

VERSION = '1.0.0'
SCOPES = ('ALL_NON_SCAFFOLD', 'OUT_OF_PANEL', 'IN_PANEL_NON_SCAFFOLD')
METHODS = ('assembly_native', 'assembly_statistical')
ROLES = ('reference', *METHODS)
BASE_CLASSES = {('overall', 'ALL'), ('broad', 'SNP'), ('broad', 'INDEL'),
                ('broad', 'SV'), ('broad', 'OTHER_SMALL'),
                ('sv_class', 'INS'), ('sv_class', 'DEL'), ('sv_class', 'OTHER')}
COUNT_FIELDS = ('N_variants', 'N_interior', 'F_isolated', 'F_unique', 'F_lower', 'F_upper')
TOTAL_FIELDS = ('N_input_markers', 'N_variants', 'P_pairs', 'S_switches',
                'nonflip_switches', 'F_flips', 'H_hamming', 'n_blocks_with_pairs',
                'n_singleton_blocks', 'n_ambiguous_runs', 'F_ambiguous')

def read_tsv(path):
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'rt', newline='', encoding='utf-8-sig') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if not reader.fieldnames:
            raise ValueError('Missing TSV header: ' + str(path))
        reader.fieldnames = [v.lstrip('#').strip() for v in reader.fieldnames]
        if len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError('Repeated TSV column: ' + str(path))
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise ValueError('Truncated TSV row: ' + str(path))
            yield row

def write_tsv(path, fields, rows):
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'wt', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t',
                                lineterminator='\n', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)

def write_json(path, data):
    Path(path).write_text(json.dumps(data, indent=2, ensure_ascii=False) + '\n')

def samples_from(value):
    path = Path(value)
    if path.is_file():
        values = [line.split()[0] for line in path.read_text().splitlines()
                  if line.strip() and not line.lstrip().startswith('#')]
    else:
        values = [value]
    if not values or len(values) != len(set(values)):
        raise ValueError('Sample IDs must be nonempty and unique')
    for sample in values:
        if not re.fullmatch(r'[A-Za-z0-9_.-]+', sample) or sample in {'.', '..'}:
            raise ValueError('Invalid sample ID: ' + sample)
    return values

def stat_file(path):
    path = Path(path).resolve()
    s = path.stat()
    return {'path': str(path), 'size': s.st_size, 'mtime_ns': s.st_mtime_ns}

def source_files(assembly_root, pedigree_root, chrom, sample):
    a = assembly_root / 'assembly' / chrom / sample
    p = pedigree_root / 'strict' / chrom / sample
    prepared = assembly_root / 'prepared' / chrom
    return {
        'assembly_native': a / 'ALL_NON_SCAFFOLD/reference.bcf',
        'assembly_statistical': a / 'ALL_NON_SCAFFOLD/statistical.bcf',
        'reference': p / 'input/reference.bcf',
        'raw_eligible': p / 'input/raw.eligible.bcf',
        'panel': prepared / 'panel.sites.bcf',
        'scaffold': prepared / 'scaffold.sites.bcf',
        'assembly_duplicate_positions': prepared / 'excluded_positions.tsv',
        'raw_duplicate_positions': p / 'input/raw.duplicate_positions.tsv',
        'trio_duplicate_positions': p / 'input/trio.duplicate_positions.tsv',
        'assembly_run_info': a / 'run_info.tsv',
        'pedigree_run_info': p / 'run_info.tsv',
        'assembly_complete': a / 'SER_FER.complete',
        'pedigree_complete': p / 'SER_FER.complete',
        'assembly_source_manifest': prepared / 'source_manifest.json',
    }

def check_sources(sources, chrom, sample):
    for label, mode in (('assembly_run_info', 'assembly'), ('pedigree_run_info', 'strict')):
        with sources[label].open() as handle:
            info = {r[0]: r[1] for r in csv.reader(handle, delimiter='\t') if len(r) >= 2}
        if any(info.get(k) != v for k, v in
               [('reference_mode', mode), ('chromosome', chrom), ('sample', sample)]):
            raise ValueError(f'Upstream run metadata mismatch: {sources[label]}')

def manifest(sources, chrom, sample, missing_ps, annotation):
    files = {label: stat_file(path) for label, path in sources.items()}
    for label in (*ROLES, 'raw_eligible', 'panel', 'scaffold'):
        for suffix in ('.csi', '.tbi'):
            path = Path(str(sources[label]) + suffix)
            if path.is_file():
                files[label + '_index'] = stat_file(path)
    if annotation:
        files['classification_annotation'] = stat_file(annotation)
    code_files = [HERE / 'compare_pedigree_phase.py', HERE / 'lib/flip_decomposition.py',
                  HERE / 'lib/phase_utils.py', HERE / 'lib/safe_dedup_phasing.py']
    return {'version': VERSION, 'sample': sample, 'chrom': chrom, 'reference_mode': 'strict',
            'scaffold_phase_source': 'assembly_native', 'region_mask': None,
            'missing_ps': missing_ps, 'scopes': list(SCOPES), 'methods': list(METHODS),
            'inputs': files, 'code_sha256': {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                                          for p in code_files}}

def command(argv, log):
    log.write('$ ' + ' '.join(str(a) for a in argv) + '\n')
    log.flush()
    result = subprocess.run([str(a) for a in argv], stdout=log, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f'Command failed ({result.returncode}): {argv[0]} {argv[1]}')

def bcf_count(bcftools, path):
    r = subprocess.run([bcftools, 'index', '-n', str(path)], text=True,
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
    return int(r.stdout.strip())

def index_bcf(bcftools, path, log):
    command([bcftools, 'index', '-f', path], log)

def positions_union(paths, chrom, target):
    positions = set()
    for path in paths:
        for line in path.read_text().splitlines():
            if not line.strip():
                continue
            cells = line.split()
            if len(cells) != 2 or cells[0] != chrom or not cells[1].isdigit():
                raise ValueError('Malformed duplicate-position list: ' + str(path))
            positions.add(int(cells[1]))
    target.write_text(''.join(f'{chrom}\t{p}\n' for p in sorted(positions)))
    return len(positions)

def key(record):
    if len(record.alts or ()) != 1:
        raise ValueError('Evaluation markers must be biallelic')
    return (record.contig, record.pos, record.ref, record.alts[0])

def phase_id(record, sample, missing_ps):
    call = record.samples[sample]
    if not call.phased or call.get('GT') not in ((0, 1), (1, 0)):
        raise ValueError(f'Expected phased diploid heterozygote: {record.contig}:{record.pos}')
    if record.alts[0] in {'*', '.', '<NON_REF>', '<*>'}:
        raise ValueError('Placeholder allele in evaluation set')
    ps = call.get('PS')
    if ps is None:
        if missing_ps == 'error':
            raise ValueError('Phased genotype lacks PS; use chromosome only for ligated inputs')
        return 'CHROMOSOME'
    return json.dumps(ps, separators=(',', ':'))

def harmonize(paths, destination, chrom, sample, missing_ps):
    """Retain matched heterozygotes and refine blocks across all three phase sources."""
    import pysam
    blocks = []
    with ExitStack() as stack:
        readers = [stack.enter_context(pysam.VariantFile(str(paths[r]))) for r in ROLES]
        writers = []
        for role, reader in zip(ROLES, readers):
            if list(reader.header.samples) != [sample]:
                raise ValueError(f'{role}: expected exactly the requested sample')
            header = reader.header.copy()
            if 'PS' in header.formats:
                if header.formats['PS'].type != 'Integer':
                    raise ValueError('Non-integer PS not supported in this workflow')
            else:
                header.formats.add('PS', 1, 'Integer', 'Common phase block for matched pedigree-relative evaluation')
            header.add_line('##pedigree_comparison_phase_boundaries=common_refinement_GT_order_unchanged')
            writers.append(stack.enter_context(pysam.VariantFile(
                str(destination / (role + '.bcf')), 'wb', header=header)))
        previous_pos = 0
        previous_ps = None
        block = None
        for records in zip_longest(*readers):
            if any(r is None for r in records):
                raise ValueError('Matched BCF record counts differ')
            keys = [key(r) for r in records]
            if any(k != keys[0] for k in keys) or keys[0][0] != chrom:
                raise ValueError('Matched exact alleles differ')
            pos = keys[0][1]
            if pos <= previous_pos:
                raise ValueError('Evaluation POS must be strictly increasing and unique')
            previous_pos = pos
            pids = tuple(phase_id(r, sample, missing_ps) for r in records)
            if pids != previous_ps:
                block = {'common_PS': pos, 'start': pos, 'end': pos, 'n_markers': 0,
                         **dict(zip(('pedigree_PS', 'native_PS', 'statistical_PS'), pids))}
                blocks.append(block)
                previous_ps = pids
            block['end'] = pos
            block['n_markers'] += 1
            for r, writer in zip(records, writers):
                before = r.samples[sample]['GT']
                r = r.copy()
                r.translate(writer.header)
                r.samples[sample]['PS'] = block['common_PS']
                if r.samples[sample]['GT'] != before or not r.samples[sample].phased:
                    raise ValueError('Unexpected genotype/phase change during PS annotation')
                writer.write(r)
    write_tsv(destination / 'common_phase_blocks.tsv',
              ['common_PS', 'start', 'end', 'n_markers', 'pedigree_PS', 'native_PS', 'statistical_PS'], blocks)
    return sum(b['n_markers'] for b in blocks)

def analyze_scope(directory, sample, chrom, scope, annotations, tools, log):
    """Count switches and flips on the same mixed-marker chain for both estimates."""
    import pysam
    from phase_utils import classify
    markers = []
    digest = hashlib.sha256()
    with ExitStack() as stack:
        readers = [stack.enter_context(pysam.VariantFile(str(directory / (r + '.bcf'))))
                   for r in ROLES]
        previous_pos = 0
        for records in zip_longest(*readers):
            if any(r is None for r in records):
                raise ValueError('Evaluation BCFs have unequal lengths')
            keys = [key(r) for r in records]
            if any(k != keys[0] for k in keys) or keys[0][0] != chrom or keys[0][1] <= previous_pos:
                raise ValueError('Evaluation allele order mismatch or duplicate POS')
            previous_pos = keys[0][1]
            for record in records:
                phase_id(record, sample, 'error')
            ps = [r.samples[sample]['PS'] for r in records]
            if ps[0] is None or ps.count(ps[0]) != 3:
                raise ValueError('Common phase boundaries differ across methods')
            broad, sub, svtype, groups = classify(records[1], annotations)
            marker = {'key': keys[0], 'id': records[1].id or '.', 'broad_class': broad,
                      'sv_class': sub, 'sv_type': svtype, 'groups': set(groups), 'PS': ps[0],
                      'flags': {m: int(records[0].samples[sample]['GT'][0] ==
                                       records[j + 1].samples[sample]['GT'][0])
                                for j, m in enumerate(METHODS)}}
            markers.append(marker)
            digest.update((json.dumps([keys[0], broad, sub, svtype, ps[0]],
                                      separators=(',', ':')) + '\n').encode())
    blocks = [list(v) for _, v in groupby(markers, key=lambda m: m['PS'])]
    covered = [b for b in blocks if len(b) >= 2]
    singletons = sum(len(b) == 1 for b in blocks)
    n = sum(map(len, covered))
    pairs = sum(len(b) - 1 for b in covered)
    all_classes, all_totals = [], []
    for method in METHODS:
        if n:
            command([tools['whatshap'], 'compare', '--sample', sample,
                     '--names', 'pedigree,' + method,
                     '--tsv-pairwise', directory / (method + '.pairwise.tsv'),
                     '--switch-error-bed', directory / (method + '.switches.bed'),
                     '--longest-block-tsv', directory / (method + '.longest-block.tsv'),
                     directory / 'reference.bcf', directory / (method + '.bcf')], log)
        else:
            (directory / 'NO_ASSESSABLE_PAIRS.txt').write_text(
                'No common phase block with at least two markers; rates are NA.\n')
        totals = Counter(N_input_markers=len(markers), N_variants=n, P_pairs=pairs,
                         n_blocks_with_pairs=len(covered), n_singleton_blocks=singletons)
        nvars, ninterior, isolated, unique, low, high = (Counter() for _ in range(6))
        site_rows = []
        for block in covered:
            flags = [m['flags'][method] for m in block]
            groups = [m['groups'] for m in block]
            iso, uni, lo, hi, runs, sites, counts = decompose(flags, groups)
            for target, source in ((isolated, iso), (unique, uni), (low, lo), (high, hi)):
                target.update(source)
            nvars.update(c for m in block for c in m['groups'])
            ninterior.update(c for m in block[1:-1] for c in m['groups'])
            totals.update(counts)
            totals['H_hamming'] += min(flags.count(0), flags.count(1))
            for center, status, run_id, length, options in sites:
                m = block[center]
                site_rows.append({'sample': sample, 'chrom': chrom, 'scope': scope,
                                  'method': method, 'common_PS': m['PS'], 'POS': m['key'][1],
                                  'ID': m['id'], 'REF': m['key'][2], 'ALT': m['key'][3],
                                  'broad_class': m['broad_class'], 'sv_class': m['sv_class'],
                                  'sv_type': m['sv_type'], 'status': status,
                                  'switch_run_length': length,
                                  'left_neighbor_POS': block[center - 1]['key'][1],
                                  'right_neighbor_POS': block[center + 1]['key'][1]})
        if totals['S_switches'] != totals['nonflip_switches'] + 2 * totals['F_flips']:
            raise ValueError('Switch/flip decomposition inconsistency')
        if low[('overall', 'ALL')] != totals['F_flips'] or high[('overall', 'ALL')] != totals['F_flips']:
            raise ValueError('Overall class flip counts do not reproduce total flips')
        if n:
            rows = list(read_tsv(directory / (method + '.pairwise.tsv')))
            if len(rows) != 1:
                raise ValueError('Expected one WhatsHap pairwise row')
            pair = rows[0]
            if any(pair.get(k) != v for k, v in [('sample', sample), ('chromosome', chrom),
                                               ('dataset_name0', 'pedigree'), ('dataset_name1', method)]):
                raise ValueError('WhatsHap row metadata mismatch')
            expected = {'covered_variants': n, 'all_assessed_pairs': pairs,
                        'intersection_blocks': len(covered), 'all_switches': totals['S_switches'],
                        'blockwise_hamming': totals['H_hamming'], 'blockwise_diff_genotypes': 0,
                        'only_snvs': 0}
            for col, value in expected.items():
                if int(pair[col]) != value:
                    raise ValueError(f'WhatsHap mismatch {col}: {pair[col]} != {value}')
            if pair['all_switchflips'] != f"{totals['nonflip_switches']}/{totals['F_flips']}":
                raise ValueError('WhatsHap switch/flip counts differ from reconstruction')
            # Store authoritative totals only after the all-block reconstruction passes.
            for col, field in [('covered_variants', 'N_variants'), ('all_assessed_pairs', 'P_pairs'),
                               ('all_switches', 'S_switches'), ('blockwise_hamming', 'H_hamming')]:
                totals[field] = int(pair[col])
        for level, category in sorted(BASE_CLASSES | set(nvars)):
            c = (level, category)
            row = {'sample': sample, 'chrom': chrom, 'scope': scope, 'method': method,
                   'level': level, 'variant_class': category, 'N_variants': nvars[c],
                   'N_interior': ninterior[c], 'F_isolated': isolated[c], 'F_unique': unique[c],
                   'F_lower': low[c], 'F_upper': high[c]}
            if not 0 <= row['F_isolated'] <= row['F_unique'] <= row['F_lower'] <= row['F_upper'] <= row['N_interior'] <= row['N_variants']:
                raise ValueError('Invalid class-specific flip bounds')
            all_classes.append(row)
        row = {'sample': sample, 'chrom': chrom, 'scope': scope, 'method': method,
               **{f: totals[f] for f in TOTAL_FIELDS}}
        all_totals.append(row)
        site_fields = ['sample', 'chrom', 'scope', 'method', 'common_PS', 'POS', 'ID', 'REF', 'ALT',
                       'broad_class', 'sv_class', 'sv_type', 'status', 'switch_run_length',
                       'left_neighbor_POS', 'right_neighbor_POS']
        write_tsv(directory / (method + '.flip_sites.tsv.gz'), site_fields, site_rows)
    write_tsv(directory / 'counts.tsv', ['sample', 'chrom', 'scope', 'method', *TOTAL_FIELDS], all_totals)
    write_tsv(directory / 'classes.tsv',
              ['sample', 'chrom', 'scope', 'method', 'level', 'variant_class', *COUNT_FIELDS], all_classes)
    data = {'version': VERSION, 'status': 'PASS', 'sample': sample, 'chrom': chrom, 'scope': scope,
            'marker_class_block_sha256': digest.hexdigest(), 'N_input_markers': len(markers),
            'N_covered_variants': n, 'P_pairs': pairs, 'n_blocks_with_pairs': len(covered),
            'n_singleton_blocks': singletons, 'totals': all_totals,
            'rates_interpretation': 'Concordance with pedigree-informed phase; not independent assembly accuracy'}
    write_json(directory / 'qc.json', data)
    return data

def run_sample(args, sample, tools, annotations):
    sources = source_files(args.assembly_root, args.pedigree_root, args.chrom, sample)
    check_sources(sources, args.chrom, sample)
    frozen = manifest(sources, args.chrom, sample, args.missing_ps, args.annotation)
    parent = args.out / 'strict' / args.chrom
    parent.mkdir(parents=True, exist_ok=True)
    final = parent / sample
    stage = final
    stage.mkdir(parents=True, exist_ok=True)
    write_json(stage / 'source_manifest.json', frozen)
    work = stage / 'work'
    work.mkdir(exist_ok=True)
    with (stage / 'run.log').open('w') as log:
        command([tools['bcftools'], '--version'], log)
        command([tools['whatshap'], '--version'], log)
        excluded = work / 'excluded_positions.tsv'
        n_excluded = positions_union([sources[k] for k in
            ('assembly_duplicate_positions', 'raw_duplicate_positions', 'trio_duplicate_positions')],
            args.chrom, excluded)
        clean = {}
        for role in (*ROLES, 'raw_eligible'):
            path = work / (role + '.clean.bcf')
            argv = [tools['bcftools'], 'view', '-Ob', '-o', path]
            if role == 'raw_eligible':
                argv += ['-i', 'GT="0/1" || GT="1/0" || GT="0|1" || GT="1|0"']
            if n_excluded:
                argv += ['--targets-overlap', '0', '-T', '^' + str(excluded)]
            argv.append(sources[role])
            command(argv, log)
            index_bcf(tools['bcftools'], path, log)
            clean[role] = path
        matched = work / 'intersection'
        command([tools['bcftools'], 'isec', '-c', 'none', '-n=4', '-p', matched,
                 '-Ob', *(clean[r] for r in (*ROLES, 'raw_eligible'))], log)
        non_scaffold = {}
        before = None
        for i, role in enumerate(ROLES):
            source = matched / f'{i:04d}.bcf'
            if before is None:
                before = bcf_count(tools['bcftools'], source)
            target = work / (role + '.non_scaffold.bcf')
            command([tools['bcftools'], 'isec', '-c', 'none', '-n=1', '-w1',
                     '-Ob', '-o', target, source, sources['scaffold']], log)
            index_bcf(tools['bcftools'], target, log)
            non_scaffold[role] = target
        all_dir = stage / SCOPES[0]
        all_dir.mkdir(exist_ok=True)
        n_common = harmonize(non_scaffold, all_dir, args.chrom, sample, args.missing_ps)
        for role in ROLES:
            index_bcf(tools['bcftools'], all_dir / (role + '.bcf'), log)
        for scope, count in [('OUT_OF_PANEL', 1), ('IN_PANEL_NON_SCAFFOLD', 2)]:
            directory = stage / scope
            directory.mkdir(exist_ok=True)
            for role in ROLES:
                target = directory / (role + '.bcf')
                command([tools['bcftools'], 'isec', '-c', 'none', f'-n={count}', '-w1',
                         '-Ob', '-o', target, all_dir / (role + '.bcf'), sources['panel']], log)
                index_bcf(tools['bcftools'], target, log)
        qc = [analyze_scope(stage / scope, sample, args.chrom, scope, annotations, tools, log)
              for scope in SCOPES]
        if qc[0]['N_input_markers'] != qc[1]['N_input_markers'] + qc[2]['N_input_markers']:
            raise ValueError('Panel strata do not partition the non-scaffold input markers')
        write_tsv(stage / 'marker_selection.tsv', ['metric', 'value'], [
            {'metric': 'excluded_duplicate_positions_union', 'value': n_excluded},
            {'metric': 'common_before_actual_scaffold_exclusion', 'value': before},
            {'metric': 'common_non_scaffold', 'value': n_common},
            {'metric': 'actual_scaffold_alleles_removed', 'value': before - n_common},
            {'metric': 'additional_region_mask', 'value': 'NONE'},
            {'metric': 'pedigree_reference', 'value': 'strict/input/reference.bcf'},
            {'metric': 'raw_eligibility', 'value': 'strict/input/raw.eligible.bcf'},
        ])
        if not args.keep_intermediate:
            shutil.copy2(excluded, stage / 'excluded_positions.tsv')
            shutil.rmtree(work)
        write_json(stage / 'PEDIGREE_COMPARISON.complete', {'version': VERSION, 'status': 'PASS'})
    print('COMPLETED ' + args.chrom + ' ' + sample, flush=True)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action', choices=('check', 'run'))
    p.add_argument('--chrom', required=True)
    p.add_argument('--samples', default=str(HERE / 'inputs/136.probands.list'))
    p.add_argument('--out', type=Path, default=HERE / 'results_pedigree_comparison')
    p.add_argument('--assembly-root', type=Path, default=os.environ.get('ASSEMBLY_RESULTS'))
    p.add_argument('--pedigree-root', type=Path, default=os.environ.get('PEDIGREE_RESULTS'))
    p.add_argument('--missing-ps', choices=('chromosome', 'error'), default=os.environ.get('MISSING_PS', 'chromosome'))
    p.add_argument('--annotation', default=os.environ.get('ANNOTATION_TSV', ''))
    p.add_argument('--keep-intermediate', action='store_true', default=os.environ.get('KEEP_INTERMEDIATE', '0') == '1')
    args = p.parse_args()
    args.assembly_root = args.assembly_root.resolve()
    args.pedigree_root = args.pedigree_root.resolve()
    args.out = args.out.resolve()
    samples = samples_from(args.samples)
    pedigree = {line.split()[0] for line in (HERE / 'inputs/136.probands.list').read_text().splitlines() if line.strip()}
    if not set(samples) <= pedigree:
        p.error('Selected samples must belong to the supplied 136-proband pedigree')
    tools = {'bcftools': os.environ.get('BCFTOOLS', 'bcftools'),
             'whatshap': os.environ.get('WHATSHAP', 'whatshap')}
    import pysam
    from phase_utils import load_annotations
    annotations = load_annotations(args.annotation)
    if args.action == 'check':
        for sample in samples:
            sources = source_files(args.assembly_root, args.pedigree_root, args.chrom, sample)
            check_sources(sources, args.chrom, sample)
        print(f'PASS: {len(samples)} probands, {args.chrom}; both upstream result trees and indexes available.')
        print('Strict pedigree reference; original raw-GT eligibility; actual scaffold excluded; no extra region mask.')
        for role, executable in tools.items():
            r = subprocess.run([executable, '--version'], text=True, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, check=True)
            print(role + ': ' + r.stdout.splitlines()[0])
        return 0
    failures = []
    for sample in samples:
        try:
            run_sample(args, sample, tools, annotations)
        except (ValueError, OSError, RuntimeError, subprocess.SubprocessError, KeyError) as exc:
            failures.append({'sample': sample, 'chrom': args.chrom, 'error': str(exc)})
            print(f'FAILED {args.chrom} {sample}: {exc}', file=sys.stderr, flush=True)
    args.out.mkdir(parents=True, exist_ok=True)
    write_json(args.out / f'{args.chrom}.last_run.json', {'version': VERSION, 'requested_samples': samples,
               'n_completed_or_reused': len(samples) - len(failures), 'failures': failures})
    return 2 if failures else 0

if __name__ == '__main__':
    try:
        sys.exit(main())
    except (ValueError, OSError, RuntimeError, KeyError, subprocess.SubprocessError) as exc:
        print('ERROR: ' + str(exc), file=sys.stderr)
        sys.exit(2)
