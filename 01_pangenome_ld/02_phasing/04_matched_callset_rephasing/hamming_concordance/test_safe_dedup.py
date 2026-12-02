#!/usr/bin/env python3
import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pysam
import pysam.bcftools

HERE = Path(__file__).resolve().parent

def create(path, records, no_ps=False):
    header=pysam.VariantHeader()
    header.contigs.add("chr22",length=100000000)
    header.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    if not no_ps:
        header.add_line('##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">')
    header.add_line('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">')
    header.add_line('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="SV length">')
    for s in ["S1","S2"]:
        header.add_sample(s)
    with pysam.VariantFile(str(path),"wb",header=header) as f:
        for data in records:
            r=f.new_record(contig="chr22",start=data.get("pos",21795310)-1,alleles=("A",data.get("alt","C")),id=data.get("id","."))
            if "SVTYPE" in data:
                r.info["SVTYPE"]=data["SVTYPE"]
            for s in ["S1","S2"]:
                r.samples[s]["GT"]=data.get(s,(0,1))
                r.samples[s].phased=data.get("phased",True)
                if not no_ps:
                    r.samples[s]["PS"]=data.get("ps",1)
            f.write(r)
    pysam.bcftools.index("-f","-c",str(path))

class DedupTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.p=Path(self.temp.name)

    def tearDown(self):
        self.temp.cleanup()

    def run_tool(self, records, code=0, extra=(), no_ps=False):
        create(self.p/"input.bcf",records,no_ps=no_ps)
        proc=subprocess.run([sys.executable,str(HERE/"safe_dedup_phasing.py"),"--input",str(self.p/"input.bcf"),
                             "--chrom","chr22","--out-prefix",str(self.p/"result"),*extra],capture_output=True,text=True)
        self.assertEqual(proc.returncode,code,proc.stderr)
        with open(self.p/"result.qc.json") as f:
            return json.load(f)

    def test_equivalent_copies_and_distinct_alt_retained(self):
        meta=self.run_tool([dict(id="first"),dict(id="second"),dict(id="otherALT",alt="G")])
        self.assertEqual(meta["qc_status"],"PASS")
        self.assertEqual(meta["counts"]["redundant_copies_collapsed"],1)
        self.assertEqual(meta["counts"]["positions_with_multiple_distinct_alleles"],1)
        with pysam.VariantFile(str(self.p/"result.dedup.bcf")) as f:
            records=list(f.fetch("chr22"))
            self.assertEqual([r.id for r in records],["first","otherALT"])
            self.assertEqual(records[0].samples["S1"]["GT"],(0,1))
            self.assertTrue(records[0].samples["S1"].phased)
            self.assertEqual(records[0].samples["S1"]["PS"],1)

    def test_conflicting_phase_releases_no_clean_file(self):
        meta=self.run_tool([dict(id="first"),dict(id="opposite",S1=(1,0))],code=2)
        self.assertEqual(meta["qc_status"],"FAIL")
        self.assertFalse((self.p/"result.dedup.bcf").exists())
        with pysam.VariantFile(str(self.p/"result.conflicts.bcf")) as f:
            self.assertEqual(len(list(f.fetch("chr22"))),2)
        with open(self.p/"result.duplicates.tsv") as f:
            row=next(csv.DictReader(f,delimiter="\t"))
            self.assertEqual(row["status"],"CONFLICT")
            self.assertIn("S1",json.loads(row["details_json"])["sample_phase_differences"])

    def test_ps_conflict(self):
        self.run_tool([dict(),dict(ps=2)],code=2)

    def test_genotype_conflict(self):
        self.run_tool([dict(),dict(S2=(1,1))],code=2)

    def test_class_conflict(self):
        self.run_tool([dict(SVTYPE="INS"),dict(SVTYPE="DUP")],code=2)

    def test_only_requested_sample_retained_and_checked(self):
        meta=self.run_tool([dict(),dict(S2=(1,0))],extra=("--sample","S1"))
        self.assertEqual(meta["samples_checked_and_retained"],["S1"])
        with pysam.VariantFile(str(self.p/"result.dedup.bcf")) as f:
            self.assertEqual(list(f.header.samples),["S1"])

    def test_no_ps_header(self):
        meta=self.run_tool([dict(),dict()],no_ps=True)
        self.assertEqual(meta["qc_status"],"PASS")

    def test_all_duplicate_groups_checked(self):
        meta=self.run_tool([dict(),dict(),dict(pos=21795311),dict(pos=21795311,S1=(0,0))],code=2)
        self.assertEqual(meta["counts"]["exact_duplicate_groups"],2)
        self.assertEqual(meta["counts"]["conflicting_duplicate_groups"],1)
        self.assertFalse((self.p/"result.dedup.bcf").exists())

if __name__=="__main__":
    unittest.main(verbosity=2)
