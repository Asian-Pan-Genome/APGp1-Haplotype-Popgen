#!/usr/bin/env python3
"""Integration checks for legacy WhatsHap imports and orientation semantics."""
import csv
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pysam
import pysam.bcftools

from test_synthetic import read_tsv, write_vcf

HERE = Path(__file__).resolve().parent

class ExistingWhatsHap(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.p = Path(self.temp.name)
        self.records = [dict(pos=100), dict(pos=200), dict(pos=300), dict(pos=400,alt="AT"),
                        dict(pos=500,alt="A"+"T"*50), dict(pos=600,ref="A"+"G"*50,alt="A"),
                        dict(pos=700,alt="<INV>",svtype="INV",svlen=100), dict(pos=800), dict(pos=900)]
        write_vcf(self.p/"ref.bcf", self.records, samples=("S1",))
        write_vcf(self.p/"est.bcf", [dict(x,S1=(1,0) if x["pos"] in {500,600} else (0,1)) for x in self.records], samples=("S1",))
        write_vcf(self.p/"scaf.bcf", self.records[:2], samples=("S1",))
        write_vcf(self.p/"panel.bcf", [x for x in self.records if x["pos"] in {100,200,800}], samples=())
        self.make_tables()

    def tearDown(self):
        self.temp.cleanup()

    def make_tables(self, complement=False, target_only=False, blocks=1, wrong_hamming=False, error_positions=None):
        records = [x for x in self.records if not target_only or x["pos"] not in {100,200,800}]
        error_positions = {500,600} if error_positions is None else error_positions
        flags = [int(x["pos"] not in error_positions) ^ int(complement) for x in records]
        hamming = min(flags.count(0),flags.count(1))
        header = ["#dataset_name0","dataset_name1","#sample","chromosome","position","phase_agreeing"]
        with open(self.p/"longest.tsv", "w", newline="") as f:
            w = csv.writer(f,delimiter="\t")
            w.writerow(header)
            for x,flag in zip(records,flags):
                w.writerow(["file0","file1","S1","chr1",x["pos"]-1,flag])
        row = dict(dataset_name0="file0",dataset_name1="file1",file_name0=str(self.p/"ref.bcf"),file_name1=str(self.p/"est.bcf"),
                   sample="S1",chromosome="chr1",intersection_blocks=blocks,covered_variants=len(records)+(2 if blocks>1 else 0),
                   largestblock_assessed_pairs=len(records)-1,largestblock_hamming=hamming+int(wrong_hamming),
                   largestblock_hamming_rate=hamming/len(records),largestblock_diff_genotypes=0)
        with open(self.p/"pairwise.tsv", "w", newline="") as f:
            w=csv.writer(f,delimiter="\t")
            w.writerow(["#"+k if k in {"dataset_name0","sample"} else k for k in row])
            w.writerow(row.values())

    def run_eval(self, extra=(), expected=0, name="out", longest=None, pairwise=None):
        pref = self.p/name
        cmd=[sys.executable,str(HERE/"classify_whatshap_tsv.py"),"--longest-block",str(longest or self.p/"longest.tsv"),
             "--pairwise",str(pairwise or self.p/"pairwise.tsv"),"--panel-sites",str(self.p/"panel.bcf"),"--out-prefix",str(pref)]
        proc=subprocess.run(cmd+list(extra),capture_output=True,text=True)
        self.assertEqual(proc.returncode,expected,proc.stderr)
        return pref

    def results(self, pref):
        return {(r["level"],r["variant_class"]):r for r in read_tsv(str(pref)+".whatshap_classes.tsv")}

    def test_zero_based_mapping_and_class_orientation(self):
        pref=self.run_eval()
        rows=self.results(pref)
        overall=rows[("overall","ALL")]
        self.assertEqual(int(overall["n_scored"]),6)
        self.assertEqual(int(overall["n_concordant"]),4)
        self.assertEqual(int(rows[("sv_class","INS")]["n_discordant"]),1)
        self.assertEqual(float(rows[("sv_class","DEL")]["concordance"]),0)
        self.assertEqual(float(rows[("sv_type","INV")]["concordance"]),1)

    def test_complemented_output_normalized_once(self):
        self.make_tables(complement=True)
        pref=self.run_eval()
        self.assertEqual(int(self.results(pref)[("overall","ALL")]["n_discordant"]),2)
        with open(str(pref)+".whatshap_qc.json") as f:
            self.assertEqual(json.load(f)["selected_agreement_flag"],0)

    def test_scaffold_direction_survives_complement(self):
        self.make_tables(complement=True)
        pref=self.run_eval(["--alignment","scaffold","--scaffold",str(self.p/"scaf.bcf")])
        row=self.results(pref)[("overall","ALL")]
        self.assertEqual(row["metric"],"scaffold_relative_phase_concordance")
        self.assertEqual(int(row["n_discordant"]),2)

    def test_target_only_cannot_claim_scaffold_metric(self):
        self.make_tables(target_only=True)
        pref=self.run_eval(["--alignment","scaffold","--scaffold",str(self.p/"scaf.bcf")],expected=2)
        with open(str(pref)+".whatshap_qc.json") as f:
            self.assertEqual(json.load(f)["qc_status"],"FAIL")
        pref=self.run_eval(name="block")
        self.assertEqual(self.results(pref)[("overall","ALL")]["metric"],"assembly_relative_block_hamming_concordance")

    def test_scaffold_direction_can_differ_from_minimum_hamming(self):
        errors={300,400,500,600,700,900}
        write_vcf(self.p/"est.bcf", [dict(x,S1=(1,0) if x["pos"] in errors else (0,1)) for x in self.records], samples=("S1",))
        self.make_tables(error_positions=errors)
        block=self.run_eval(name="block")
        anchored=self.run_eval(["--alignment","scaffold","--scaffold",str(self.p/"scaf.bcf")],name="anchored")
        self.assertEqual(float(self.results(block)[("overall","ALL")]["concordance"]),1)
        self.assertEqual(float(self.results(anchored)[("overall","ALL")]["concordance"]),0)

    def test_multiple_blocks_need_explicit_scope(self):
        self.make_tables(blocks=2)
        self.run_eval(expected=1)
        pref=self.run_eval(["--allow-longest-block-only"],name="partial")
        self.assertEqual(self.results(pref)[("overall","ALL")]["scope"],"longest_common_block_only")

    def test_wrong_coordinate_base_and_hamming_fail(self):
        self.run_eval(["--position-base","1"],expected=2)
        self.make_tables(wrong_hamming=True)
        self.run_eval(expected=1,name="hamming")

    def test_missing_info_header(self):
        header=pysam.VariantHeader()
        header.contigs.add("chr1")
        rec=header.new_record(contig="chr1",start=99,alleles=("A","C"))
        from classify_scaffold_phase import classify
        self.assertEqual(classify(rec,{})[0],"SNP")

    def test_aggregation_uses_counts_and_rejects_mixed_metrics(self):
        first=self.run_eval(name="first")
        self.make_tables(target_only=True)
        second=self.run_eval(name="second")
        # A second chromosome with two correct targets: independently verify
        # (4+2)/(6+2), rather than averaging chromosome rates.
        paths=[]
        for source,newchrom,nc,nd in [(first,"chr1",4,2),(second,"chr2",2,0)]:
            dest=self.p/newchrom
            rows=self.results(source)
            selected=rows[("overall","ALL")]
            selected.update(chrom=newchrom,n_target_rows=str(nc+nd),n_concordant=str(nc),n_discordant=str(nd),n_scored=str(nc+nd),n_excluded="0")
            path=str(dest)+".whatshap_classes.tsv"
            with open(path,"w",newline="") as f:
                w=csv.DictWriter(f,delimiter="\t",fieldnames=list(selected)); w.writeheader(); w.writerow(selected)
            with open(str(source)+".whatshap_qc.json") as f:
                meta=json.load(f)
            meta["chrom"]=newchrom
            with open(str(dest)+".whatshap_qc.json","w") as f:
                json.dump(meta,f)
            paths.append(path)
        proc=subprocess.run([sys.executable,str(HERE/"summarize_whatshap_classes.py"),"--summaries",*paths,"--out-prefix",str(self.p/"total")],capture_output=True,text=True)
        self.assertEqual(proc.returncode,0,proc.stderr)
        self.assertEqual(float(read_tsv(self.p/"total.whatshap_per_sample.tsv")[0]["concordance"]),0.75)
        anchored=self.run_eval(["--alignment","scaffold","--scaffold",str(self.p/"scaf.bcf")],expected=2,name="noanchor")
        self.make_tables()
        anchored=self.run_eval(["--alignment","scaffold","--scaffold",str(self.p/"scaf.bcf")],name="anchored")
        proc=subprocess.run([sys.executable,str(HERE/"summarize_whatshap_classes.py"),"--summaries",paths[0],str(anchored)+".whatshap_classes.tsv","--out-prefix",str(self.p/"mixed")],capture_output=True,text=True)
        self.assertNotEqual(proc.returncode,0)
        self.assertIn("Different metric",proc.stderr)

    @unittest.skipUnless(importlib.util.find_spec("whatshap"),"Optional real-WhatsHap integration: install whatshap==2.8")
    def test_real_whatshap_28_output(self):
        longest,pairwise=self.p/"real.longest.tsv",self.p/"real.pairwise.tsv"
        proc=subprocess.run([sys.executable,"-m","whatshap","compare","--sample","S1","--longest-block-tsv",str(longest),
                             "--tsv-pairwise",str(pairwise),str(self.p/"ref.bcf"),str(self.p/"est.bcf")],capture_output=True,text=True)
        self.assertEqual(proc.returncode,0,proc.stderr)
        first=read_tsv(longest)[0]
        self.assertEqual(int(first["position"]),99)  # VCF POS=100.
        pref=self.run_eval(longest=longest,pairwise=pairwise)
        self.assertEqual(int(self.results(pref)[("overall","ALL")]["n_discordant"]),2)

if __name__ == "__main__":
    unittest.main(verbosity=2)
