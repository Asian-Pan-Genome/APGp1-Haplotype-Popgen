#!/usr/bin/env python3
"""Rebuild C069 inputs for pedigree-relative rephasing from archived outputs.

Retains archived small-variant phase and overlays corrected SV phase only
where exact alleles are present in the corrected pedigree comparison."""
import argparse
import csv
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

VERSION = '1.0.0'
SAMPLE = 'C069-CHA-NE09-01'
MARKER = 'GZ3_C069_INPUT_BRIDGE.complete'
REPORT = 'GZ3_C069_INPUT_BRIDGE.json'
POLICY = 'retain archived non-SVs; use current repaired ALL reference for SVs; exclude unrepaired SVs'

def allele(record):
    if len(record.alts or ()) != 1:
        raise ValueError('Expected a biallelic reference record')
    return record.contig, record.pos, record.ref, record.alts[0]

def validate_call(record, sample):
    call = record.samples[sample]
    if not call.phased or call.get('GT') not in ((0, 1), (1, 0)):
        raise ValueError(f'Invalid reference phased heterozygote: {record.contig}:{record.pos}')
    return call['GT']

def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()

def fingerprint(path):
    s = path.stat()
    return {'path': str(path.resolve()), 'size': s.st_size, 'mtime_ns': s.st_mtime_ns,
            'sha256': sha(path)}

def metadata(path):
    with path.open() as handle:
        return {r[0]: r[1] for r in csv.reader(handle, delimiter='\t') if len(r) >= 2}

def detect_annotation(unit, explicit):
    if explicit:
        return Path(explicit).resolve()
    found = set()
    for path in (unit / 'ALL').glob('*.classification.whatshap_qc.json'):
        value = json.loads(path.read_text()).get('arguments', {}).get('annotation_tsv')
        if value:
            found.add(value)
    if len(found) > 1:
        raise ValueError('More than one original annotation; supply --annotation-tsv')
    if found:
        return Path(next(iter(found))).resolve()
    value = os.environ.get('ANNOTATION_TSV', '')
    return Path(value).resolve() if value else None

def restore_one(root, chrom, workflow, bcftools, annotation):
    import pysam
    sys.path.insert(0, str(workflow / 'classification'))
    from phase_utils import classify, load_annotations
    unit = root / chrom / SAMPLE
    inp = unit / 'input'
    required = {
        'archived_reference': inp / 'reference.bcf.old',
        'archived_reference_index': inp / 'reference.bcf.csi.old',
        'current_repaired_reference': unit / 'ALL/reference.bcf',
        'archived_raw_duplicates': inp / 'raw.duplicate_positions.tsv.old',
        'archived_trio_duplicates': inp / 'trio.duplicate_positions.tsv.old',
        'raw_eligible': inp / 'raw.eligible.bcf',
        'raw_eligible_index': inp / 'raw.eligible.bcf.csi',
        'run_info': unit / 'run_info.tsv',
        'repair_metadata': unit / 'C069_SV_parent_repair.json',
        'repair_complete': unit / 'C069_SV_PARENT_REPAIR.complete',
        'upstream_complete': unit / 'SER_FER.complete',
    }
    if not required['raw_eligible_index'].exists():
        required['raw_eligible_index'] = inp / 'raw.eligible.bcf.tbi'
    if not required['archived_reference_index'].exists():
        required['archived_reference_index'] = inp / 'reference.bcf.tbi.old'
    info = metadata(required['run_info'])
    if any(info.get(k) != v for k, v in [('sample', SAMPLE), ('chromosome', chrom),
                                      ('reference_mode', 'strict')]):
        raise ValueError('C069 upstream run_info mismatch')
    repair = json.loads(required['repair_metadata'].read_text())
    if repair.get('chrom') != chrom or repair.get('correction_scope') != 'Frozen evaluated SV alleles only':
        raise ValueError('Unexpected original repair provenance; inspect C069_SV_parent_repair.json')
    ann_path = detect_annotation(unit, annotation)
    if ann_path:
        required['original_classification_annotation'] = ann_path
    required['classification_code'] = workflow / 'classification/phase_utils.py'
    sources = {k: fingerprint(p) for k, p in required.items()}
    expected = {'version': VERSION, 'sample': SAMPLE, 'chrom': chrom, 'policy': POLICY, 'sources': sources}
    annotations = load_annotations(str(ann_path) if ann_path else '')
    corrected = {}
    with pysam.VariantFile(str(required['current_repaired_reference'])) as handle:
        if list(handle.header.samples) != [SAMPLE]:
            raise ValueError('Current ALL reference must contain only C069')
        previous_pos = 0
        for record in handle:
            k = allele(record)
            gt = validate_call(record, SAMPLE)
            if k[0] != chrom or k[1] <= previous_pos:
                raise ValueError('Current repaired ALL reference has duplicate/unsorted positions')
            previous_pos = k[1]
            corrected[k] = {'GT': gt, 'SV': classify(record, annotations)[0] == 'SV',
                            'PS': record.samples[SAMPLE].get('PS')}
    if not corrected:
        raise ValueError('Current repaired ALL reference is empty')
    repaired_sv = sum(v['SV'] for v in corrected.values())
    if 'ALL' not in repair or int(repair['ALL']['N_variants']) != len(corrected) or int(repair['ALL']['N_SV']) != repaired_sv:
        raise ValueError('Current ALL reference differs from repair metadata counts')
    stage = Path(tempfile.mkdtemp(prefix='.C069_GZ3_bridge.', dir=unit))
    try:
        counts = {'archived_reference_records': 0, 'kept_non_SV_records': 0,
                  'kept_parent_corrected_SV_records': 0, 'SV_phase_changes_from_archived_reference': 0,
                  'excluded_SVs_outside_repaired_reference': 0,
                  'validated_current_ALL_markers': 0, 'retained_reference_records': 0}
        seen = set()
        target = stage / 'reference.bcf'
        excluded_path = stage / 'GZ3_C069_unrepaired_SVs.tsv.gz'
        audit_path = stage / 'GZ3_C069_SV_phase_overlay.tsv.gz'
        with pysam.VariantFile(str(required['archived_reference']),
                               index_filename=str(required['archived_reference_index'])) as src, \
                gzip.open(excluded_path, 'wt', newline='') as ex, \
                gzip.open(audit_path, 'wt', newline='') as au:
            if list(src.header.samples) != [SAMPLE]:
                raise ValueError('Archived pre-intersection reference must contain only C069')
            header = src.header.copy()
            header.add_line('##GZ3_C069_bridge=non_SVs_archived_SVs_from_parent_corrected_ALL_only')
            ex_writer = csv.writer(ex, delimiter='\t', lineterminator='\n')
            ex_writer.writerow(['chrom', 'POS', 'ID', 'REF_length', 'ALT_length', 'allele_sha256', 'reason'])
            audit_writer = csv.writer(au, delimiter='\t', lineterminator='\n')
            audit_writer.writerow(['chrom', 'POS', 'ID', 'old_GT', 'current_corrected_GT', 'phase_changed'])
            with pysam.VariantFile(str(target), 'wb', header=header) as out:
                for record in src:
                    k = allele(record)
                    if k[0] != chrom:
                        raise ValueError('Archived reference contains unexpected chromosome')
                    gt = validate_call(record, SAMPLE)
                    counts['archived_reference_records'] += 1
                    is_sv = classify(record, annotations)[0] == 'SV'
                    current = corrected.get(k)
                    if current is not None:
                        if k in seen:
                            raise ValueError('A repaired ALL allele is duplicated in archived reference')
                        if current['SV'] != is_sv:
                            raise ValueError('SV classification differs between archived and repaired reference')
                        if record.samples[SAMPLE].get('PS') != current['PS']:
                            raise ValueError('Phase-set labels changed between archived and repaired reference')
                        seen.add(k)
                        counts['validated_current_ALL_markers'] += 1
                    if is_sv:
                        if current is None:
                            ex_writer.writerow([chrom, k[1], record.id or '.', len(k[2]), len(k[3]),
                                                hashlib.sha256((k[2]+'\0'+k[3]).encode()).hexdigest(),
                                                'OUTSIDE_PARENT_CORRECTED_REFERENCE_SCOPE'])
                            counts['excluded_SVs_outside_repaired_reference'] += 1
                            continue
                        record = record.copy()
                        record.translate(header)
                        record.samples[SAMPLE]['GT'] = current['GT']
                        record.samples[SAMPLE].phased = True
                        changed = gt != current['GT']
                        counts['kept_parent_corrected_SV_records'] += 1
                        counts['SV_phase_changes_from_archived_reference'] += int(changed)
                        audit_writer.writerow([chrom, k[1], record.id or '.', '|'.join(map(str, gt)),
                                               '|'.join(map(str, current['GT'])), int(changed)])
                    else:
                        if current is not None and gt != current['GT']:
                            raise ValueError('SNP/indel phase changed in the repaired ALL reference')
                        counts['kept_non_SV_records'] += 1
                        record = record.copy()
                        record.translate(header)
                    out.write(record)
                    counts['retained_reference_records'] += 1
        if seen != set(corrected):
            raise ValueError('Some repaired ALL markers are absent from the archived pre-intersection reference')
        if counts['kept_parent_corrected_SV_records'] != repaired_sv:
            raise ValueError('Parent-corrected SV coverage mismatch')
        if counts['SV_phase_changes_from_archived_reference'] != int(repair['ALL']['changed_SV_phase']):
            raise ValueError('SV phase overlay changes differ from the original repair audit')
        subprocess.run([bcftools, 'index', '-f', str(target)], check=True)
        # Verify new BCF matches the already-corrected ALL at every shared marker.
        n = 0
        with pysam.VariantFile(str(target)) as handle:
            for record in handle:
                current = corrected.get(allele(record))
                if current is not None:
                    if record.samples[SAMPLE]['GT'] != current['GT']:
                        raise ValueError('Final recovered reference disagrees with corrected ALL')
                    n += 1
        if n != len(corrected):
            raise ValueError('Final repaired ALL overlap verification failed')
        outputs = [(target, inp / 'reference.bcf'),
                   (Path(str(target)+'.csi'), inp / 'reference.bcf.csi'),
                   (excluded_path, unit / excluded_path.name), (audit_path, unit / audit_path.name)]
        for name, source_key in [('raw.duplicate_positions.tsv', 'archived_raw_duplicates'),
                                 ('trio.duplicate_positions.tsv', 'archived_trio_duplicates')]:
            destination = inp / name
            if not destination.exists():
                staged = stage / name
                shutil.copy2(required[source_key], staged)
                outputs.append((staged, destination))
        report = {'manifest': expected, 'counts': counts,
                  'original_parent_gt_mode': repair.get('parent_gt_mode'),
                  'parent_GT_swaps_performed_by_this_script': 0,
                  'interpretation': 'C069 SNP/indel scope follows archived pre-intersection reference; SV scope is limited to the existing parental correction.',
                  'output_sha256': {str(destination.relative_to(unit)): sha(source)
                                    for source, destination in outputs}}
        for name, source_key in [('raw.duplicate_positions.tsv', 'archived_raw_duplicates'),
                                 ('trio.duplicate_positions.tsv', 'archived_trio_duplicates')]:
            report['output_sha256']['input/' + name] = sources[source_key]['sha256']
        (stage / REPORT).write_text(json.dumps(report, indent=2, ensure_ascii=False)+'\n')
        (stage / MARKER).write_text(VERSION+'\n')
        outputs += [(stage / REPORT, unit / REPORT), (stage / MARKER, unit / MARKER)]
        for source, destination in outputs:
            source.rename(destination)
        print(f'COMPLETE {chrom}: C069 GZ3 inputs recovered', flush=True)
        print(json.dumps(counts, ensure_ascii=False), flush=True)
        print('No parent calls exchanged; .old backups and ALL/IN_PANEL results unchanged.', flush=True)
    finally:
        shutil.rmtree(stage, ignore_errors=True)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True, help='results_bcftools or its strict directory')
    p.add_argument('--workflow-dir', type=Path, required=True)
    p.add_argument('--chromosomes', nargs='+', default=[f'chr{i}' for i in range(1, 23)])
    p.add_argument('--annotation-tsv', default='')
    p.add_argument('--bcftools', default=os.environ.get('BCFTOOLS', 'bcftools'))
    args = p.parse_args()
    root = args.root.resolve()
    if (root / 'strict').is_dir():
        root /= 'strict'
    workflow = args.workflow_dir.resolve()
    valid = {f'chr{i}' for i in range(1, 23)}
    if not args.chromosomes or len(set(args.chromosomes)) != len(args.chromosomes) or not set(args.chromosomes) <= valid:
        p.error('Use unique chr1..chr22 names')
    failed = []
    for chrom in args.chromosomes:
        try:
            restore_one(root, chrom, workflow, args.bcftools, args.annotation_tsv)
        except (OSError, ValueError, KeyError, subprocess.SubprocessError, ImportError) as exc:
            failed.append(chrom)
            print(f'FAILED {chrom}: {exc}', file=sys.stderr, flush=True)
    return 2 if failed else 0

if __name__ == '__main__':
    sys.exit(main())
