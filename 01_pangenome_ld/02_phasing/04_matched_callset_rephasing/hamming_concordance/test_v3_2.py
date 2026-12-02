#!/usr/bin/env python3
"""Checks for panel-excluded scaffold alleles and incomplete sample calls."""
import json
import os
import subprocess
import sys
import unittest
from pathlib import Path

import pysam
import pysam.bcftools
import test_v3 as baseline
import test_whatshap_tsv as legacy
from test_synthetic import read_tsv, write_vcf

HERE=Path(__file__).resolve().parent

class ScaffoldCallQC(unittest.TestCase):
    setUp=baseline.V3.setUp
    tearDown=baseline.V3.tearDown
    make=baseline.V3.make
    run_eval=baseline.V3.run_eval
    rows=baseline.V3.rows
    overall=baseline.V3.overall

    def reports(self,prefix):
        return read_tsv(str(prefix)+".scaffold_exclusions.tsv")

    def metadata(self,prefix):
        return json.loads(Path(str(prefix)+".metadata.json").read_text())

    def setup_calls(self,reference_gt=(1,None),scaffold_gt=(1,None),phased=True,no_ps=False):
        reference=[dict(r) for r in self.records]
        for r in reference:
            if r["pos"]==200:
                r.update(S1=reference_gt,phased_S1=phased)
        scaffold=[dict(r) for r in reference if r["pos"] in {100,200,400}]
        for r in scaffold:
            if r["pos"]==200:
                r.update(S1=scaffold_gt,phased_S1=phased)
        write_vcf(self.p/"ref.bcf",reference,no_ps=no_ps)
        write_vcf(self.p/"scaf.bcf",scaffold,no_ps=no_ps)
        write_vcf(self.p/"panel.bcf",[r for r in self.records if r["pos"] in {100,200,300,400}],samples=(),no_ps=no_ps)
        if no_ps:
            write_vcf(self.p/"est.bcf",self.estimate,no_ps=True)

    def test_outside_panel_scaffold_does_not_define_or_invalidate_orientation(self):
        scaffold=[dict(r) for r in self.records if r["pos"] in {100,200,400}]
        scaffold[1]["S1"]=(1,0)  # Would conflict with assembly phase if used.
        write_vcf(self.p/"scaf.bcf",scaffold)
        write_vcf(self.p/"panel.bcf",[r for r in self.records if r["pos"] in {100,300,400}],samples=())
        pref=self.run_eval(["--alignment","scaffold"])
        self.assertEqual(self.metadata(pref)["qc_status"],"PASS")
        self.assertEqual(self.metadata(pref)["qc_counts"]["scaffold_alleles_not_in_panel"],1)
        self.assertEqual((int(self.overall(pref)["n_target_records"]),int(self.overall(pref)["n_evaluated"])),(7,6))
        self.assertEqual(read_tsv(str(pref)+".blocks.tsv")[0]["n_anchors"],"2")
        report=self.reports(pref)
        self.assertEqual([(r["scope"],r["pos"],r["reason"]) for r in report],[("ALLELE","200","SCAFFOLD_NOT_IN_PANEL")])

    def test_same_position_target_alt_survives_outside_panel_scaffold_exclusion(self):
        reference=[]
        for r in self.records:
            reference.append(r)
            if r["pos"]==400:
                reference.append(dict(r,alt="G"))
        estimate=[]
        for r in self.estimate:
            estimate.append(r)
            if r["pos"]==400:
                estimate.append(dict(r,alt="G"))
        write_vcf(self.p/"ref.bcf",reference)
        write_vcf(self.p/"est.bcf",estimate)
        write_vcf(self.p/"scaf.bcf",self.records[:2]+[dict(pos=400,alt="G")])
        pref=self.run_eval()
        self.assertEqual(int(self.overall(pref)["n_target_records"]),8)
        self.assertEqual(int(self.overall(pref)["n_evaluated"]),7)
        self.assertEqual(self.reports(pref)[0]["pos"],"400")

    def test_panel_not_supplied_does_not_mean_all_scaffold_is_outside_panel(self):
        pref=self.run_eval(["--panel-sites",""])
        self.assertFalse(self.metadata(pref)["panel_membership_verified"])
        self.assertEqual(self.metadata(pref)["qc_counts"]["scaffold_alleles_not_in_panel"],0)
        self.assertEqual(self.reports(pref),[])

    def test_no_usable_panel_anchors_is_allowed_only_for_hamming_alignment(self):
        write_vcf(self.p/"panel.bcf",[],samples=())
        pref=self.run_eval(name="hamming")
        self.assertEqual(int(self.overall(pref)["n_evaluated"]),7)
        self.assertEqual(len(self.reports(pref)),2)
        pref=self.run_eval(["--alignment","scaffold"],name="anchored",expected=2)
        self.assertEqual(int(self.overall(pref)["n_evaluated"]),0)
        self.assertIn("INSUFFICIENT_ANCHORS",[r["reason"] for r in read_tsv(str(pref)+".exclusions.tsv")])

    def test_partial_missing_on_both_sides_is_reported_and_skipped_in_both_modes(self):
        self.setup_calls()
        for mode in ["whatshap","scaffold"]:
            pref=self.run_eval(["--alignment",mode],name=mode)
            row=self.overall(pref)
            self.assertEqual((int(row["n_evaluated"]),int(row["n_discordant"])),(6,2))
            report=self.reports(pref)
            self.assertEqual(len(report),1)
            self.assertEqual((report[0]["reason"],report[0]["reference_gt"],report[0]["scaffold_gt"],report[0]["action"]),
                             ("SCAFFOLD_PARTIAL_MISSING_GT","1|.","1|.","SKIPPED_REFERENCE_INCOMPLETE"))
            qc=self.metadata(pref)["qc_counts"]
            self.assertEqual(qc["scaffold_partial_missing_gt_observations"],1)
            self.assertEqual(qc["scaffold_reference_genotype_disagreements"],0)
            self.assertTrue(self.metadata(pref)["warnings"])

    def test_partial_missing_in_first_allele_is_also_skipped(self):
        self.setup_calls(reference_gt=(None,1),scaffold_gt=(None,1))
        pref=self.run_eval()
        self.assertEqual(self.reports(pref)[0]["reason"],"SCAFFOLD_PARTIAL_MISSING_GT")
        self.assertEqual(int(self.overall(pref)["n_evaluated"]),6)

    def test_fully_missing_on_both_sides_is_separate_from_partial_missing(self):
        self.setup_calls(reference_gt=(None,None),scaffold_gt=(None,None))
        pref=self.run_eval()
        self.assertEqual(self.reports(pref)[0]["reason"],"SCAFFOLD_FULLY_MISSING_GT")
        self.assertEqual(self.metadata(pref)["qc_counts"]["scaffold_fully_missing_gt_observations"],1)
        self.assertEqual(self.metadata(pref)["qc_counts"].get("scaffold_partial_missing_gt_observations",0),0)

    def test_complete_reference_with_partial_scaffold_still_fails(self):
        self.setup_calls(reference_gt=(0,1),scaffold_gt=(1,None))
        pref=self.run_eval(expected=2)
        self.assertEqual(self.reports(pref)[0]["action"],"QC_FAIL")
        self.assertEqual(self.metadata(pref)["qc_counts"]["scaffold_incomplete_with_complete_reference"],1)
        self.assertTrue(any("fully called diploid" in x for x in self.metadata(pref)["problems"]))

    def test_incomplete_reference_with_complete_scaffold_still_fails(self):
        self.setup_calls(reference_gt=(1,None),scaffold_gt=(0,1))
        pref=self.run_eval(expected=2)
        self.assertEqual(self.reports(pref)[0]["reason"],"REFERENCE_PARTIAL_MISSING_GT")
        self.assertEqual(self.reports(pref)[0]["action"],"QC_FAIL")

    def test_complete_genotype_disagreement_is_not_hidden_by_missing_policy(self):
        self.setup_calls(reference_gt=(0,1),scaffold_gt=(1,1))
        pref=self.run_eval(expected=2)
        self.assertEqual(self.reports(pref)[0]["reason"],"SCAFFOLD_REFERENCE_GT_DISAGREEMENT")

    def test_non_diploid_both_sides_is_skipped_and_not_called_missing(self):
        self.setup_calls(reference_gt=(1,),scaffold_gt=(1,))
        pref=self.run_eval()
        self.assertEqual(self.reports(pref)[0]["reason"],"SCAFFOLD_NON_DIPLOID_GT")
        self.assertEqual(self.metadata(pref)["qc_counts"]["scaffold_non_diploid_gt_observations"],1)
        self.assertEqual(self.metadata(pref)["qc_counts"].get("scaffold_missing_gt_observations",0),0)

    def test_non_diploid_scaffold_with_complete_reference_still_fails(self):
        self.setup_calls(reference_gt=(0,1),scaffold_gt=(1,))
        pref=self.run_eval(expected=2)
        self.assertEqual(self.reports(pref)[0]["action"],"QC_FAIL")

    def test_unavailable_call_is_excluded_only_for_affected_sample(self):
        self.setup_calls()
        pref=self.run_eval(["--alignment","scaffold"],sample=None)
        self.assertEqual({r["sample"] for r in self.reports(pref)},{"S1"})
        blocks={r["sample"]:r for r in read_tsv(str(pref)+".blocks.tsv")}
        self.assertEqual((blocks["S1"]["n_anchors"],blocks["S2"]["n_anchors"]),("2","3"))

    def test_unphased_partial_call_is_missing_rather_than_unphased_heterozygote(self):
        self.setup_calls(reference_gt=(0,None),scaffold_gt=(0,None),phased=False)
        pref=self.run_eval()
        self.assertEqual(self.metadata(pref)["qc_counts"]["scaffold_unphased_heterozygotes"],0)
        self.assertEqual(self.reports(pref)[0]["action"],"SKIPPED_REFERENCE_INCOMPLETE")

    def test_stored_zero_missingness_tag_does_not_override_actual_gt(self):
        self.setup_calls()
        path=self.p/"scaf.bcf"
        with pysam.VariantFile(path) as source:
            header=source.header.copy()
            records=list(source)
        header.add_line('##INFO=<ID=F_MISSING,Number=1,Type=Float,Description="Stored annotation">')
        with pysam.VariantFile(path,"wb",header=header) as out:
            for r in records:
                r.translate(header)
                r.info["F_MISSING"]=0.0
                out.write(r)
        pysam.bcftools.index("-f",str(path))
        pref=self.run_eval()
        self.assertEqual(self.metadata(pref)["qc_counts"]["scaffold_partial_missing_gt_observations"],1)
        self.assertEqual(self.reports(pref)[0]["action"],"SKIPPED_REFERENCE_INCOMPLETE")

    def test_outside_panel_allele_is_excluded_before_incomplete_call_qc(self):
        self.setup_calls(reference_gt=(0,1),scaffold_gt=(1,None))
        write_vcf(self.p/"panel.bcf",[r for r in self.records if r["pos"] in {100,300,400}],samples=())
        pref=self.run_eval(["--alignment","scaffold"])
        self.assertEqual([(r["scope"],r["reason"]) for r in self.reports(pref)],[("ALLELE","SCAFFOLD_NOT_IN_PANEL")])
        self.assertEqual(self.metadata(pref)["qc_counts"]["scaffold_reference_genotype_disagreements"],0)

    def test_default_wrapper_completes_with_partial_gt_and_no_ps(self):
        self.setup_calls(no_ps=True)
        env=dict(os.environ,REFERENCE_VCF=str(self.p/"ref.bcf"),ESTIMATE_VCF=str(self.p/"est.bcf"),
                 SCAFFOLD_VCF=str(self.p/"scaf.bcf"),PANEL_SITES_VCF=str(self.p/"panel.bcf"),
                 MISSING_PS="chromosome",PYTHON_BIN=sys.executable,DUPLICATE_POLICY="exclude-conflicts")
        proc=subprocess.run(["bash",str(HERE/"run_chr.sh"),"chr1","S1",str(self.p/"wrapped")],env=env,capture_output=True,text=True)
        self.assertEqual(proc.returncode,0,proc.stderr)
        self.assertEqual(self.metadata(self.p/"wrapped/chr1/S1")["qc_status"],"PASS")

    def test_successful_missing_call_result_can_be_aggregated(self):
        self.setup_calls()
        pref=self.run_eval()
        proc=subprocess.run([sys.executable,str(HERE/"summarize_concordance.py"),"--summaries",str(pref)+".summary.tsv",
                             "--out-prefix",str(self.p/"pooled")],capture_output=True,text=True)
        self.assertEqual(proc.returncode,0,proc.stderr)

class LegacyScaffoldCallQC(unittest.TestCase):
    setUp=legacy.ExistingWhatsHap.setUp
    tearDown=legacy.ExistingWhatsHap.tearDown
    make_tables=legacy.ExistingWhatsHap.make_tables
    run_eval=legacy.ExistingWhatsHap.run_eval
    results=legacy.ExistingWhatsHap.results

    def test_legacy_skips_partial_scaffold_and_reference_without_unmapped_failure(self):
        reference=[dict(r,S1=(1,None)) if r["pos"]==200 else r for r in self.records]
        write_vcf(self.p/"ref.bcf",reference,samples=("S1",))
        write_vcf(self.p/"scaf.bcf",[r for r in reference if r["pos"] in {100,200,800}],samples=("S1",))
        pref=self.run_eval(["--scaffold",str(self.p/"scaf.bcf"),"--alignment","scaffold"])
        self.assertEqual(int(self.results(pref)[("overall","ALL")]["n_scored"]),6)
        report=read_tsv(str(pref)+".scaffold_exclusions.tsv")
        self.assertEqual(report[0]["action"],"SKIPPED_REFERENCE_INCOMPLETE")

    def test_legacy_outside_panel_scaffold_is_not_used_as_an_anchor(self):
        write_vcf(self.p/"scaf.bcf",[dict(r,S1=(1,0)) if r["pos"]==200 else r for r in self.records if r["pos"] in {100,200,800}],samples=("S1",))
        write_vcf(self.p/"panel.bcf",[r for r in self.records if r["pos"] in {100,800}],samples=())
        pref=self.run_eval(["--scaffold",str(self.p/"scaf.bcf"),"--alignment","scaffold"])
        report=read_tsv(str(pref)+".scaffold_exclusions.tsv")
        self.assertEqual(report[0]["reason"],"SCAFFOLD_NOT_IN_PANEL")
        self.assertEqual(int(self.results(pref)[("overall","ALL")]["n_scored"]),6)

    def test_legacy_complete_reference_with_partial_scaffold_remains_qc_failure(self):
        write_vcf(self.p/"scaf.bcf",[dict(r,S1=(1,None)) if r["pos"]==200 else r for r in self.records[:2]],samples=("S1",))
        pref=self.run_eval(["--scaffold",str(self.p/"scaf.bcf")],expected=2)
        self.assertEqual(read_tsv(str(pref)+".scaffold_exclusions.tsv")[0]["action"],"QC_FAIL")

if __name__=="__main__":
    unittest.main(verbosity=2)
