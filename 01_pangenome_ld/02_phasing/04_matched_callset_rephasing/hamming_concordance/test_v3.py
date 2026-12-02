#!/usr/bin/env python3
import csv
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
import pysam
import pysam.bcftools
from test_synthetic import write_vcf,read_tsv

HERE=Path(__file__).resolve().parent

class V3(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.p=Path(self.temp.name)
        self.records=[dict(pos=100),dict(pos=200),dict(pos=300,S2=(None,None)),dict(pos=400),
                      dict(pos=500,alt="AT"),dict(pos=600,alt="A"+"T"*50),dict(pos=700,ref="A"+"G"*50,alt="A"),
                      dict(pos=800,alt="<INV>",svtype="INV",svlen=100),dict(pos=900),dict(pos=1000,S1=(None,None))]
        self.errors={500,600}
        self.make()

    def tearDown(self):
        self.temp.cleanup()

    def make(self):
        write_vcf(self.p/"ref.bcf",self.records)
        self.estimate=[dict(x,S1=(1,0) if x["pos"] in self.errors else ((None,None) if x["pos"]==1000 else (0,1))) for x in self.records]
        write_vcf(self.p/"est.bcf",self.estimate)
        write_vcf(self.p/"scaf.bcf",self.records[:2])
        write_vcf(self.p/"panel.bcf",self.records[:3],samples=())

    def run_eval(self,extra=(),expected=0,name="result",sample="S1"):
        args=[sys.executable,str(HERE/"classify_scaffold_phase.py"),"--reference",str(self.p/"ref.bcf"),
              "--estimate",str(self.p/"est.bcf"),"--scaffold",str(self.p/"scaf.bcf"),"--panel-sites",str(self.p/"panel.bcf"),
              "--chrom","chr1","--out-prefix",str(self.p/name),"--write-sites"]
        if sample:
            args += ["--sample",sample]
        proc=subprocess.run(args+list(extra),capture_output=True,text=True)
        self.assertEqual(proc.returncode,expected,proc.stderr)
        return self.p/name

    def rows(self,prefix):
        return {(r["sample"],r["stratum"],r["level"],r["variant_class"]):r for r in read_tsv(str(prefix)+".summary.tsv")}

    def overall(self,prefix,sample="S1",stratum="ALL_NON_SCAFFOLD"):
        return self.rows(prefix)[(sample,stratum,"overall","ALL")]

    def test_in_panel_non_scaffold_and_missing_truth(self):
        pref=self.run_eval(sample=None)
        s1=self.overall(pref)
        self.assertEqual(int(s1["n_target_records"]),8)
        self.assertEqual(int(s1["n_reference_missing"]),1)
        self.assertEqual(int(s1["n_evaluated"]),7)
        self.assertEqual(int(s1["n_discordant"]),2)
        self.assertEqual(int(self.overall(pref,stratum="IN_PANEL_NON_SCAFFOLD")["n_evaluated"]),1)
        s2=self.overall(pref,sample="S2",stratum="IN_PANEL_NON_SCAFFOLD")
        self.assertEqual(int(s2["n_reference_missing"]),1)
        self.assertEqual(int(s2["n_evaluated"]),0)
        self.assertEqual(s2["concordance"],"NA")

    def test_imputed_missing_truth_never_scored(self):
        self.estimate[-1]["S1"]=(0,1)
        write_vcf(self.p/"est.bcf",self.estimate)
        pref=self.run_eval()
        self.assertEqual(int(self.overall(pref)["n_evaluated"]),7)
        self.assertEqual(int(self.overall(pref)["n_reference_missing"]),1)

    def test_panel_type_counts_partition_without_reorientation(self):
        pref=self.run_eval()
        rows=self.rows(pref)
        allr=self.overall(pref)
        for field in ["n_target_records","n_reference_het","n_concordant","n_discordant","n_evaluated"]:
            self.assertEqual(int(allr[field]),sum(int(self.overall(pref,stratum=st)[field]) for st in ["OUT_OF_PANEL","IN_PANEL_NON_SCAFFOLD"]))
        self.assertEqual(float(rows[("S1","OUT_OF_PANEL","sv_class","INS")]["concordance"]),0)
        self.assertEqual(float(rows[("S1","OUT_OF_PANEL","broad","INDEL")]["concordance"]),0)

    def test_scope_and_two_alignment_modes(self):
        subset=self.run_eval(["--target-scope","out-of-panel"],name="subset")
        self.assertEqual(int(self.overall(subset)["n_evaluated"]),6)
        self.errors={300,400,500,600,700,800,900}
        self.make()
        h=self.run_eval(name="hamming")
        sc=self.run_eval(["--alignment","scaffold"],name="scaffold")
        self.assertEqual(float(self.overall(h)["concordance"]),1)
        self.assertEqual(float(self.overall(sc)["concordance"]),0)

    def test_duplicate_collapsed_and_conflicts_logged(self):
        records=[x for r in self.records for x in ([r,dict(r,id="copy")] if r["pos"]==300 else [r])]
        write_vcf(self.p/"ref.bcf",records)
        pref=self.run_eval()
        self.assertEqual(int(self.overall(pref)["n_target_records"]),8)
        with open(str(pref)+".metadata.json") as f:
            self.assertEqual(json.load(f)["duplicate_counts_by_file"]["reference"]["equivalent_duplicate_copies_collapsed"],1)
        records[3]["S1"]=(1,0)
        write_vcf(self.p/"ref.bcf",records)
        failed=self.run_eval(extra=["--duplicate-policy","identical"],expected=2,name="conflict")
        with open(str(failed)+".metadata.json") as f:
            self.assertEqual(json.load(f)["qc_status"],"FAIL")
        self.assertEqual(read_tsv(str(failed)+".duplicate_audit.tsv")[0]["status"],"CONFLICT")

    def test_distinct_alt_at_same_position_is_not_deduplicated(self):
        records=[]
        for r in self.records:
            records.append(r)
            if r["pos"]==400:
                records.append(dict(pos=400,alt="G"))
        write_vcf(self.p/"ref.bcf",records)
        write_vcf(self.p/"est.bcf",[dict(x,S1=(1,0) if x["pos"] in self.errors else x.get("S1",(0,1))) for x in records])
        pref=self.run_eval()
        self.assertEqual(int(self.overall(pref)["n_target_records"]),9)

    def test_panel_multiallelic_membership_and_duplicate_gts_ignored(self):
        path=self.p/"panel.bcf"
        with pysam.VariantFile(str(path)) as f:
            header=f.header.copy()
            existing=list(f)
        with pysam.VariantFile(str(path),"wb",header=header) as f:
            for r in existing:
                f.write(r)
            f.write(f.new_record(contig="chr1",start=399,alleles=("A","C","G")))
        pysam.bcftools.index("-f",str(path))
        pref=self.run_eval()
        self.assertEqual(int(self.overall(pref,stratum="IN_PANEL_NON_SCAFFOLD")["n_evaluated"]),2)

    def test_hamming_singletons_and_ties_reported(self):
        for r in self.estimate:
            if r["pos"]==800:
                r["ps"]=2
        write_vcf(self.p/"est.bcf",self.estimate)
        pref=self.run_eval(name="singleton")
        self.assertEqual(int(self.overall(pref)["n_excluded"]),1)
        self.assertIn("INSUFFICIENT_TARGETS_FOR_HAMMING",[r["reason"] for r in read_tsv(str(pref)+".exclusions.tsv")])
        self.make()
        for r in self.estimate:
            if r["pos"] in {400,500}:
                r["ps"]=2
        write_vcf(self.p/"est.bcf",self.estimate)
        pref=self.run_eval(name="tie")
        self.assertEqual(int(self.overall(pref)["n_excluded"]),2)
        self.assertIn("HAMMING_ORIENTATION_TIE",[r["reason"] for r in read_tsv(str(pref)+".exclusions.tsv")])

    def test_wrapper_accepts_id_or_list_and_correct_default_estimate(self):
        data=self.p/"data/chr1"
        data.mkdir(parents=True)
        base="CHM13-APGp1_MC.chr1.ex_tc.final.SNPs_INDELs_SVs.filtered.norm.rename"
        for source,suffix in [("ref.bcf",".bcf"),("est.bcf",".1kg.in_panel_scaffolding.phased.full.bcf"),("scaf.bcf",".1kg.in_panel.no_missing.bcf")]:
            (data/(base+suffix)).symlink_to(self.p/source)
            (data/(base+suffix+".csi")).symlink_to(self.p/(source+".csi"))
        env=dict(os.environ,DATA_ROOT=str(self.p/"data"),PANEL_SITES_VCF=str(self.p/"panel.bcf"),PYTHON_BIN=sys.executable)
        (self.p/"samples.txt").write_text("S1\n")
        for selection,label in [("S1","S1"),(str(self.p/"samples.txt"),"cohort")]:
            proc=subprocess.run(["bash",str(HERE/"run_chr.sh"),"chr1",selection,str(self.p/"wrapped")],env=env,capture_output=True,text=True)
            self.assertEqual(proc.returncode,0,proc.stderr)
            self.assertTrue((self.p/f"wrapped/chr1/{label}.summary.tsv").is_file())

    def test_aggregator_preserves_strata_and_rejects_mixed_alignment(self):
        first=self.run_eval(name="a")
        second=self.run_eval(["--alignment","scaffold"],name="b")
        command=[sys.executable,str(HERE/"summarize_concordance.py"),"--summaries",str(first)+".summary.tsv","--out-prefix",str(self.p/"agg")]
        proc=subprocess.run(command,capture_output=True,text=True)
        self.assertEqual(proc.returncode,0,proc.stderr)
        rows=read_tsv(self.p/"agg.cohort.tsv")
        self.assertEqual({r["stratum"] for r in rows},{"ALL_NON_SCAFFOLD","OUT_OF_PANEL","IN_PANEL_NON_SCAFFOLD"})
        command=[sys.executable,str(HERE/"summarize_concordance.py"),"--summaries",str(first)+".summary.tsv",str(second)+".summary.tsv","--out-prefix",str(self.p/"mixed")]
        proc=subprocess.run(command,capture_output=True,text=True)
        self.assertNotEqual(proc.returncode,0)
        self.assertIn("Different metric",proc.stderr)

    @unittest.skipUnless(importlib.util.find_spec("whatshap"),"Optional WhatsHap 2.8 integration")
    def test_complete_non_scaffold_hamming_matches_real_whatshap(self):
        pref=self.run_eval()
        write_vcf(self.p/"target.ref.bcf",self.records[2:])
        write_vcf(self.p/"target.est.bcf",self.estimate[2:])
        proc=subprocess.run([sys.executable,"-m","whatshap","compare","--sample","S1","--tsv-pairwise",str(self.p/"real.tsv"),
                             str(self.p/"target.ref.bcf"),str(self.p/"target.est.bcf")],capture_output=True,text=True)
        self.assertEqual(proc.returncode,0,proc.stderr)
        row=read_tsv(self.p/"real.tsv")[0]
        self.assertEqual(int(row["blockwise_hamming"]),int(self.overall(pref)["n_discordant"]))
        self.assertAlmostEqual(float(row["blockwise_hamming_rate"]),float(self.overall(pref)["discordance"]))

if __name__=="__main__":
    unittest.main(verbosity=2)
