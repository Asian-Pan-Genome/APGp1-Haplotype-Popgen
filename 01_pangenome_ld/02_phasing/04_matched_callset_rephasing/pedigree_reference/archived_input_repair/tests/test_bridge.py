#!/usr/bin/env python3
"""Test archived inputs, repaired reference overlay and real downstream GZ3."""
import argparse
import csv
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pysam

HERE = Path(__file__).resolve().parents[1]
SAMPLE = 'C069-CHA-NE09-01'

def file_sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def write_bcf(path, chrom, records, role):
    h = pysam.VariantHeader()
    h.contigs.add(chrom, length=100000)
    h.formats.add('GT', 1, 'String', 'Genotype')
    h.formats.add('PS', 1, 'Integer', 'Phase set')
    h.info.add('SVTYPE', 1, 'String', 'Variant type')
    h.info.add('SVLEN', 1, 'Integer', 'Variant length')
    if role not in ('panel', 'scaffold'):
        h.add_sample(SAMPLE)
    path.parent.mkdir(parents=True, exist_ok=True)
    with pysam.VariantFile(str(path), 'wb', header=h) as out:
        for pos, ref, alt, kind in records:
            r = out.new_record(contig=chrom, start=pos-1, stop=pos-1+len(ref), id=kind, alleles=(ref, alt))
            if kind in ('INS', 'DEL', 'INV'):
                r.info['SVTYPE'], r.info['SVLEN'] = kind, 50
            if role not in ('panel', 'scaffold'):
                gt = (0, 1)
                if role == 'archived' and kind in ('INS', 'DEL', 'INV'):
                    gt = (1, 0)
                if role == 'statistical' and pos in (1200, 1600):
                    gt = (1, 0)
                r.samples[SAMPLE]['GT'] = gt
                r.samples[SAMPLE].phased = role != 'raw'
            out.write(r)
    subprocess.run([os.environ.get('BCFTOOLS', 'bcftools'), 'index', '-f', str(path)], check=True)

def make_fixture(root, chrom):
    p = root / 'pedigree_results/strict' / chrom / SAMPLE
    inp = p / 'input'
    inp.mkdir(parents=True)
    data = [(100, 'A', 'C', 'scaffold'), (120, 'A', 'G', 'scaffold_outside_panel'),
            (1000, 'A', 'C', 'SNP'), (1200, 'A', 'A'+'C'*50, 'INS'),
            (1400, 'A', 'AC', 'INDEL'), (1600, 'A'+'C'*50, 'A', 'DEL'),
            (1800, 'A', 'G', 'SNP'), (2000, 'A', 'T', 'SNP'),
            (2200, 'A'+'C'*50, 'A'+'G'*50, 'INV'), (2400, 'A', 'AT', 'INDEL'),
            (2600, 'A', 'A'+'G'*50, 'INS'), (2800, 'A', 'C', 'SNP')]
    current = [r for r in data if r[0] in (1200, 1800, 2000, 2200, 2400, 2800)]
    write_bcf(inp / 'reference.bcf', chrom, data, 'archived')
    (inp / 'reference.bcf').rename(inp / 'reference.bcf.old')
    (inp / 'reference.bcf.csi').rename(inp / 'reference.bcf.csi.old')
    write_bcf(inp / 'raw.eligible.bcf', chrom, data, 'raw')
    for name in ('raw', 'trio'):
        (inp / f'{name}.duplicate_positions.tsv.old').write_text(f'{chrom}\t3600\n')
    write_bcf(p / 'ALL/reference.bcf', chrom, current, 'corrected')
    (p / 'run_info.tsv').write_text(f'reference_mode\tstrict\nchromosome\t{chrom}\nsample\t{SAMPLE}\nreference_repair\tC069_SV_parental_transmission_v1\n')
    (p / 'SER_FER.complete').touch()
    (p / 'C069_SV_PARENT_REPAIR.complete').touch()
    (p / 'C069_SV_parent_repair.json').write_text(json.dumps({
        'ALL': {'N_variants': 6, 'N_SV': 2, 'changed_SV_phase': 2},
        'chrom': chrom, 'hap0_paternal': True,
        'parent_gt_mode': 'already-corrected' if chrom == 'chr21' else 'swap-existing-sv',
        'correction_scope': 'Frozen evaluated SV alleles only'}))
    control = p.parent / 'C068-CHA-NE08-01/control.txt'
    control.parent.mkdir()
    control.write_text('Unaffected control\n')
    assembly = root / 'assembly_results'
    prepared = assembly / 'prepared' / chrom
    prepared.mkdir(parents=True)
    write_bcf(prepared / 'panel.sites.bcf', chrom, [r for r in data if r[0] in (100, 2200, 2400, 2600, 2800)], 'panel')
    write_bcf(prepared / 'scaffold.sites.bcf', chrom, [r for r in data if r[0] in (100, 120)], 'scaffold')
    (prepared / 'excluded_positions.tsv').write_text('')
    (prepared / 'source_manifest.json').write_text('{}\n')
    a = assembly / 'assembly' / chrom / SAMPLE
    non_scaffold = [r for r in data if r[0] > 120]
    write_bcf(a / 'ALL_NON_SCAFFOLD/reference.bcf', chrom, non_scaffold, 'native')
    write_bcf(a / 'ALL_NON_SCAFFOLD/statistical.bcf', chrom, non_scaffold, 'statistical')
    (a / 'SER_FER.complete').touch()
    (a / 'run_info.tsv').write_text(f'reference_mode\tassembly\nchromosome\t{chrom}\nsample\t{SAMPLE}\n')
    return p

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workdir', type=Path, required=True)
    p.add_argument('--workflow-dir', type=Path, required=True)
    p.add_argument('--gz3-dir', type=Path, required=True)
    args = p.parse_args()
    root = args.workdir.resolve()
    root.mkdir(parents=True)
    units = [make_fixture(root, chrom) for chrom in ('chr21', 'chr22')]
    before = {q: file_sha(q) for q in (root / 'pedigree_results').rglob('*') if q.is_file()}
    def run(argv, expected=0, label='command'):
        r = subprocess.run([str(a) for a in argv], text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        (root / (label+'.log')).write_text(r.stdout)
        if r.returncode != expected:
            raise AssertionError(f'Exit {r.returncode}, expected {expected}: {argv}\n{r.stdout[-6000:]}')
    command = [sys.executable, HERE / 'restore_C069_gz3_inputs.py', '--root', root / 'pedigree_results',
               '--workflow-dir', args.workflow_dir, '--chromosomes', 'chr21', 'chr22']
    run(command, label='bridge')
    for unit in units:
        result = json.loads((unit / 'GZ3_C069_INPUT_BRIDGE.json').read_text())
        c = result['counts']
        assert c['archived_reference_records'] == 12 and c['retained_reference_records'] == 10, c
        assert c['kept_non_SV_records'] == 8 and c['kept_parent_corrected_SV_records'] == 2
        assert c['SV_phase_changes_from_archived_reference'] == 2 and c['excluded_SVs_outside_repaired_reference'] == 2
        assert result['parent_GT_swaps_performed_by_this_script'] == 0
        with pysam.VariantFile(str(unit / 'input/reference.bcf')) as handle:
            kept = {r.pos: r.samples[SAMPLE]['GT'] for r in handle}
        assert 1000 in kept and 1400 in kept  # additional, correct small variants retained
        assert 1600 not in kept and 2600 not in kept
        assert all(gt == (0, 1) for gt in kept.values())
        with gzip.open(unit / 'GZ3_C069_unrepaired_SVs.tsv.gz', 'rt') as handle:
            excluded = list(csv.DictReader(handle, delimiter='\t'))
        assert {int(r['POS']) for r in excluded} == {1600, 2600}
    assert all(file_sha(q) == original for q, original in before.items())
    # Run the unchanged GZ3 workflow against the recovered C069 inputs.
    for chrom in ('chr21', 'chr22'):
        run([sys.executable, args.gz3_dir / 'gz3_pipeline.py', 'run', '--chrom', chrom,
             '--samples', SAMPLE, '--assembly-root', root / 'assembly_results',
             '--pedigree-root', root / 'pedigree_results', '--out', root / 'gz3_results'], label='gz3_'+chrom)
        path = root / 'gz3_results/strict' / chrom / SAMPLE / 'ALL_NON_SCAFFOLD/counts.tsv'
        with path.open() as handle:
            values = list(csv.DictReader(handle, delimiter='\t'))
        native, statistical = values
        assert native['N_variants'] == statistical['N_variants'] == '8', values
        assert native['S_switches'] == '0' and native['F_flips'] == '0', values
        assert statistical['S_switches'] == '2' and statistical['F_flips'] == '1', values
    # A non-SV mismatch must stop before any active input is installed.
    bad_unit = make_fixture(root, 'chr20')
    old = bad_unit / 'ALL/reference.bcf'
    temp = bad_unit / 'ALL/changed.bcf'
    with pysam.VariantFile(str(old)) as inp, pysam.VariantFile(str(temp), 'wb', header=inp.header) as out:
        for record in inp:
            if record.pos == 1800:
                record.samples[SAMPLE]['GT'] = (1, 0)
                record.samples[SAMPLE].phased = True
            out.write(record)
    temp.replace(old)
    run([sys.executable, HERE / 'restore_C069_gz3_inputs.py', '--root', root / 'pedigree_results',
         '--workflow-dir', args.workflow_dir, '--chromosomes', 'chr20'], expected=2, label='reject_small_variant_mismatch')
    assert not (bad_unit / 'input/reference.bcf').exists()
    assert not (bad_unit / 'input/raw.duplicate_positions.tsv').exists()
    assert (bad_unit / 'input/reference.bcf.old').exists()
    print('PASS: two original repair modes; retained small variants; corrected SV overlay;')
    print('explicit exclusion of unrepaired SVs; old/corrected/control files byte-identical;')
    print('non-SV consistency checks and downstream pedigree comparison with real WhatsHap.')

if __name__ == '__main__':
    main()
