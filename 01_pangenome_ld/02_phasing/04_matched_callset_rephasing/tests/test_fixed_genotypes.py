#!/usr/bin/env python3
"""Exercise fixed-genotype and scaffold-exclusion acceptance/failure paths."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import pysam

HERE=Path(__file__).resolve().parents[1]

class FixedGenotypes(unittest.TestCase):
    def test_phase_changes_missingness_and_scaffold_exclusion(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            def make(name,gt,positions=(100,200)):
                header=pysam.VariantHeader()
                header.contigs.add('chr22',length=1000)
                header.formats.add('GT',1,'String','GT')
                header.add_sample('S1')
                path=root/(name+'.vcf')
                with pysam.VariantFile(str(path),'w',header=header) as out:
                    for pos in positions:
                        r=out.new_record(contig='chr22',start=pos-1,stop=pos,alleles=('A','C'))
                        r.samples['S1']['GT']=gt;r.samples['S1'].phased=True;out.write(r)
                return path
            native=make('native',(0,1)); phase=make('phase',(1,0))
            changed=make('changed',(0,None)); haploid=make('haploid',(1,))
            scaffold=make('scaffold',(0,1),positions=(100,))
            target=make('target',(0,1),positions=(200,))
            def audit(name,estimate,extra=()):
                output=root/name
                result=subprocess.run([sys.executable,str(HERE/'scripts/audit_fixed_genotypes.py'),
                    '--native',str(native),'--rephased',str(estimate),'--out',str(output),*map(str,extra)],
                    capture_output=True,text=True)
                return result,json.loads((output/'report.json').read_text())
            result,report=audit('good',phase,['--scaffold',scaffold,'--evaluated',target])
            self.assertEqual(result.returncode,0,result.stderr)
            self.assertEqual(report['counts']['scaffold_overlap'],0)
            for label,path in [('missing_changed',changed),('ploidy_changed',haploid)]:
                result,report=audit(label,path)
                self.assertEqual(result.returncode,2)
                self.assertEqual(report['counts']['genotype_mismatch'],2)
            result,report=audit('overlap',phase,['--scaffold',scaffold,'--evaluated',native])
            self.assertEqual(result.returncode,2)
            self.assertEqual(report['counts']['scaffold_overlap'],1)

if __name__=='__main__':
    unittest.main()
