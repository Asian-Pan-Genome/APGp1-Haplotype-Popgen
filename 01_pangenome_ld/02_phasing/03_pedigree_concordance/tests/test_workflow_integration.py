#!/usr/bin/env python3
"""Synthetic end-to-end regression with real bcftools and WhatsHap compare."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys

import pysam

HERE = Path(__file__).resolve().parents[1]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workdir', type=Path, required=True)
    args = parser.parse_args()
    args.workdir.mkdir(parents=True, exist_ok=False)
    root = args.workdir.resolve()
    positions = [100,200,300,400,500,600,700,800,900,1000,1200,1400,1600,1800,2000]
    def make(label, subset=None, flips=()):
        header = pysam.VariantHeader()
        header.contigs.add('chr22', length=10000)
        header.formats.add('GT',1,'String','Genotype')
        header.formats.add('PS',1,'Integer','Phase set')
        for sample in (['S1','F1','M1'] if label=='raw' else ['S1']):
            header.add_sample(sample)
        output = root/(label+'.bcf')
        with pysam.VariantFile(str(output),'wb',header=header) as out:
            for pos in (positions if subset is None else subset):
                ref,alt = ('A','A'+'C'*50) if pos in (400,1400) else ('A','C')
                record = out.new_record(contig='chr22',start=pos-1,stop=pos-1+len(ref),alleles=(ref,alt))
                for sample in header.samples:
                    gt = (0,0) if sample=='F1' else ((1,1) if sample=='M1' else ((1,0) if pos in flips else (0,1)))
                    record.samples[sample]['GT'] = gt
                    record.samples[sample].phased = label!='raw'
                    if label!='raw': record.samples[sample]['PS']=1
                out.write(record)
        subprocess.run([os.environ.get('BCFTOOLS','bcftools'),'index','-f',str(output)],check=True)
        return output
    inputs = dict(RAW=make('raw'), TRIO=make('trio'), ASSEMBLY=make('assembly'),
                  PLAIN=make('plain',flips=(600,)),
                  PANEL_SCAFFOLD=make('panel_scaffold',flips=(400,1400)),
                  PANEL_ONLY=make('panel_only',positions[:10],flips=(400,)),
                  PANEL_CATALOGUE=make('panel_catalogue',positions[:10]))
    pedigree = root/'pedigree.fam'
    pedigree.write_text('S1\tF1\tM1\n')
    ids = root/'samples.list'; ids.write_text('S1\n')
    env = dict(os.environ,**{k:str(v) for k,v in inputs.items()}, PEDIGREE=str(pedigree))
    def run(command):
        subprocess.run([str(x) for x in command],env=env,check=True)
    run(['bash',HERE/'workflow/run_chr.sh','chr22',root/'results',ids])
    run([sys.executable,HERE/'workflow/08.classify_flip_by_variant.py','merge',
         '--root',root/'results/flip_calls','--samples',ids,'--chromosomes','chr22',
         '--tracks','ALL','IN_PANEL','OUT_OF_PANEL','-o',root/'summary'])
    for track,expected_flips in [('ALL',2),('IN_PANEL',1),('OUT_OF_PANEL',1)]:
        with (root/'summary'/(track+'.individual.flip.tsv')).open() as handle:
            rows = list(csv.DictReader(handle,delimiter='\t'))
        selected = [r for r in rows if r['method']=='panel_scaffold' and r['level']=='broad' and r['variant_class']=='SV']
        assert len(selected)==1 and int(selected[0]['F_isolated'])==expected_flips,(track,selected)
        assert int(selected[0]['N_variants'])==expected_flips
        native=[r for r in rows if r['method']=='assembly' and r['level']=='overall']
        assert int(native[0]['F_isolated'])==0
    run([sys.executable,HERE/'plots/isolated_flips/09.plot_flip_discordance.py',
         '--summary-dir',root/'summary','--tracks','OUT_OF_PANEL','--methods','assembly','panel_scaffold',
         '--min-chromosomes','1','--tests','none','-o',root/'plots'])
    assert list((root/'plots').glob('*.svg'))
    print(json.dumps({'status':'PASS','partitions':3,'mixed_chain_SV_isolated_flips':[2,1,1]}))

if __name__=='__main__':
    main()
