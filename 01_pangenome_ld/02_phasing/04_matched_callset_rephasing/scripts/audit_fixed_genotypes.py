#!/usr/bin/env python3
"""Compare genotype dosage, ploidy and missingness before and after rephasing.

Allele order, record order and sample order must match. Phase swaps are allowed.
Optionally count overlap between evaluated alleles and the actual scaffold."""
import argparse
import csv
import hashlib
import json
from collections import Counter
from itertools import zip_longest
from pathlib import Path
import sys

import pysam
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'assembly_reference'))
from prepare_assembly_inputs import allele_case

def key(record):
    return (record.contig, record.pos, *(allele_case(a) for a in record.alleles))

def unordered_gt(call):
    gt = call.get('GT')
    return None if gt is None else tuple(sorted(-1 if a is None else a for a in gt))

def fingerprint(path, with_hash):
    p = Path(path).resolve()
    stat = p.stat()
    result = dict(path=str(p), size_bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)
    if with_hash:
        digest = hashlib.sha256()
        with p.open('rb') as handle:
            for chunk in iter(lambda: handle.read(8*1024*1024), b''):
                digest.update(chunk)
        result['sha256'] = digest.hexdigest()
    return result

def iterate(handle, chrom):
    return handle.fetch(chrom) if chrom else iter(handle)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--native', required=True)
    parser.add_argument('--rephased', required=True)
    parser.add_argument('--chrom', help='Audit one indexed chromosome; default scans all records')
    parser.add_argument('--expected-samples', type=int)
    parser.add_argument('--scaffold', help='The actual, unchanged scaffold used by SHAPEIT5')
    parser.add_argument('--evaluated', action='append', default=[], help='Evaluated BCF/VCF; repeat as needed')
    parser.add_argument('--sha256', action='store_true', help='Also hash full source bytes')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    if args.evaluated and not args.scaffold:
        parser.error('--evaluated requires the actual --scaffold')
    if args.out.exists() and any(args.out.iterdir()):
        parser.error('Output is nonempty; choose a new directory')
    args.out.mkdir(parents=True, exist_ok=True)
    counts = Counter()
    inputs = {label: fingerprint(path, args.sha256) for label, path in
              [('native', args.native), ('rephased', args.rephased)]}
    with (args.out/'mismatches.tsv').open('w', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['reason','record_index','sample','native_key','rephased_key','native_GT','rephased_GT'])
        with pysam.VariantFile(args.native) as native, pysam.VariantFile(args.rephased) as rephased:
            samples = list(native.header.samples)
            other = list(rephased.header.samples)
            if samples != other:
                counts['sample_order_or_identity_mismatch'] += 1
                writer.writerow(['SAMPLE_ORDER_OR_IDENTITY',0,'.',','.join(samples),','.join(other),'.','.'])
            if args.expected_samples is not None and len(samples) != args.expected_samples:
                counts['unexpected_sample_count'] += 1
                writer.writerow(['UNEXPECTED_SAMPLE_COUNT',0,'.',len(samples),args.expected_samples,'.','.'])
            common = [s for s in samples if s in other]
            for index, (a,b) in enumerate(zip_longest(iterate(native,args.chrom), iterate(rephased,args.chrom)), 1):
                counts['records_examined'] += 1
                ka, kb = key(a) if a is not None else None, key(b) if b is not None else None
                if ka != kb:
                    counts['record_or_allele_mismatch'] += 1
                    writer.writerow(['RECORD_OR_ALLELE',index,'.',ka,kb,'.','.'])
                    continue
                for sample in common:
                    counts['genotype_calls_examined'] += 1
                    ga,gb = unordered_gt(a.samples[sample]),unordered_gt(b.samples[sample])
                    if ga != gb:
                        counts['genotype_mismatch'] += 1
                        writer.writerow(['GENOTYPE',index,sample,ka,kb,ga,gb])
    exclusion = []
    if args.scaffold:
        inputs['scaffold'] = fingerprint(args.scaffold, args.sha256)
        with pysam.VariantFile(args.scaffold) as source:
            fixed = {(r.contig,r.pos,allele_case(r.ref),allele_case(alt))
                     for r in iterate(source,args.chrom) for alt in (r.alts or ())}
        for path in args.evaluated:
            overlaps, n = 0, 0
            with pysam.VariantFile(path) as source:
                for r in iterate(source,args.chrom):
                    for alt in r.alts or ():
                        n += 1
                        overlaps += (r.contig,r.pos,allele_case(r.ref),allele_case(alt)) in fixed
            exclusion.append(dict(input=fingerprint(path,args.sha256), evaluated_alleles=n,
                                  scaffold_overlaps=overlaps))
            counts['scaffold_overlap'] += overlaps
        counts['actual_scaffold_unique_alleles'] = len(fixed)
    failed = any(counts[k] for k in ['sample_order_or_identity_mismatch','unexpected_sample_count',
                  'record_or_allele_mismatch','genotype_mismatch','scaffold_overlap'])
    if not counts['records_examined']:
        failed = True
        counts['empty_callset'] = 1
    report = dict(status='FAIL' if failed else 'PASS', counts=dict(counts), inputs=inputs,
                  chromosome=args.chrom, evaluated_files=exclusion,
                  scaffold_exclusion_status='CHECKED' if args.evaluated else 'NOT_REQUESTED',
                  policy='All original GT calls, including missingness and ploidy; ignore phase and sequence-letter case only; no record realignment')
    (args.out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report))
    return 2 if failed else 0

if __name__ == '__main__':
    raise SystemExit(main())
