#!/usr/bin/env python3
"""Regression cases for exclusion rather than choosing a duplicate genotype."""
import gzip
import json
import os
import subprocess
import sys
import unittest
from pathlib import Path

import test_v3 as baseline
import test_whatshap_tsv as legacy
from test_synthetic import read_tsv, write_vcf

HERE=Path(__file__).resolve().parent

class DuplicateExclusion(unittest.TestCase):
    setUp=baseline.V3.setUp
    tearDown=baseline.V3.tearDown
    make=baseline.V3.make
    run_eval=baseline.V3.run_eval
    rows=baseline.V3.rows
    overall=baseline.V3.overall

    def replace_group(self, records, pos, copies):
        return [x for r in records for x in (copies if r["pos"]==pos else [r])]

    def duplicate_rows(self,prefix):
        return read_tsv(str(prefix)+".duplicate_exclusions.tsv")

    def metadata(self,prefix):
        return json.loads(Path(str(prefix)+".metadata.json").read_text())

    def sites(self,prefix):
        with gzip.open(str(prefix)+".sites.tsv.gz","rt") as f:
            import csv
            return list(csv.DictReader(f,delimiter="\t"))

    def test_homozygous_conflict_is_not_a_phase_error(self):
        source=next(r for r in self.records if r["pos"]==400)
        records=self.replace_group(self.records,400,[dict(source,S1=(1,1),id="bubble1"),dict(source,S1=(0,0),id="bubble2")])
        write_vcf(self.p/"ref.bcf",records)
        pref=self.run_eval(sample=None)
        row=self.overall(pref)
        self.assertEqual((int(row["n_duplicate_conflict"]),int(row["n_reference_duplicate_conflict"])),(1,1))
        self.assertEqual((int(row["n_reference_het"]),int(row["n_evaluated"]),int(row["n_discordant"])),(6,6,2))
        self.assertEqual(int(self.overall(pref,sample="S2")["n_duplicate_conflict"]),0)
        report=self.duplicate_rows(pref)
        self.assertEqual(len(report),1)
        self.assertEqual(report[0]["conflict_reasons"],"GT")
        self.assertEqual(self.metadata(pref)["qc_status"],"PASS")

    def test_reference_phase_conflict_has_no_arbitrary_representative(self):
        source=next(r for r in self.records if r["pos"]==500)
        write_vcf(self.p/"ref.bcf",self.replace_group(self.records,500,[source,dict(source,S1=(1,0))]))
        pref=self.run_eval()
        self.assertEqual(int(self.overall(pref)["n_discordant"]),1)
        self.assertEqual(self.duplicate_rows(pref)[0]["conflict_reasons"],"PHASE")
        self.assertEqual([r["status"] for r in self.sites(pref) if r["pos"]=="500"],["DUPLICATE_PHASE_CONFLICT"])

    def test_estimate_conflict_is_a_reported_heterozygote_exclusion(self):
        source=next(r for r in self.estimate if r["pos"]==500)
        write_vcf(self.p/"est.bcf",self.replace_group(self.estimate,500,[source,dict(source,S1=(0,1))]))
        pref=self.run_eval()
        row=self.overall(pref)
        self.assertEqual((int(row["n_reference_het"]),int(row["n_evaluated"]),int(row["n_excluded"])),(7,6,1))
        self.assertEqual(int(row["n_reference_duplicate_conflict"]),0)
        exc=[r for r in read_tsv(str(pref)+".exclusions.tsv") if r["stratum"]=="ALL_NON_SCAFFOLD" and r["level"]=="overall"]
        self.assertEqual([(r["reason"],r["n"]) for r in exc],[("DUPLICATE_PHASE_CONFLICT","1")])

    def test_missing_vs_called_duplicate_in_original_input_is_excluded(self):
        source=next(r for r in self.records if r["pos"]==400)
        write_vcf(self.p/"input.bcf",self.replace_group(self.records,400,[source,dict(source,S1=(None,None))]))
        pref=self.run_eval(["--input-genotypes",str(self.p/"input.bcf")])
        self.assertEqual(int(self.overall(pref)["n_evaluated"]),6)
        self.assertEqual(self.duplicate_rows(pref)[0]["conflict_roles"],"input")
        self.assertEqual(self.duplicate_rows(pref)[0]["conflict_reasons"],"GT")

    def test_estimate_homozygous_vs_heterozygous_copies_are_not_resolved_to_truth(self):
        source=next(r for r in self.estimate if r["pos"]==400)
        write_vcf(self.p/"est.bcf",self.replace_group(self.estimate,400,[dict(source,S1=(1,1)),source]))
        pref=self.run_eval()
        self.assertEqual(int(self.overall(pref)["n_evaluated"]),6)
        self.assertEqual(self.duplicate_rows(pref)[0]["conflict_reasons"],"GT")

    def test_reference_class_conflict_is_unclassified_and_excludes_all_samples(self):
        source=next(r for r in self.records if r["pos"]==800)
        write_vcf(self.p/"ref.bcf",self.replace_group(self.records,800,[source,dict(source,svtype="DUP")]))
        pref=self.run_eval(sample=None)
        rows=self.rows(pref)
        for sample in ["S1","S2"]:
            r=rows[(sample,"ALL_NON_SCAFFOLD","broad","UNCLASSIFIED_DUPLICATE")]
            self.assertEqual((int(r["n_target_records"]),int(r["n_duplicate_conflict"]),int(r["n_evaluated"])),(1,1,0))
        self.assertEqual({r["conflict_reasons"] for r in self.duplicate_rows(pref)},{"CLASS"})
        self.assertEqual(self.metadata(pref)["qc_status"],"PASS")

    def test_estimate_class_conflict_uses_reliable_reference_class_for_reporting(self):
        source=next(r for r in self.estimate if r["pos"]==800)
        write_vcf(self.p/"est.bcf",self.replace_group(self.estimate,800,[source,dict(source,svtype="DUP")]))
        pref=self.run_eval(sample=None)
        for sample in ["S1","S2"]:
            row=self.rows(pref)[(sample,"ALL_NON_SCAFFOLD","sv_type","INV")]
            self.assertEqual((int(row["n_duplicate_conflict"]),int(row["n_evaluated"])),(1,0))
        self.assertEqual(int(self.overall(pref)["n_reference_duplicate_conflict"]),0)

    def test_three_copies_stay_excluded_in_every_record_order(self):
        source=next(r for r in self.records if r["pos"]==400)
        copies=[dict(source,id="first"),dict(source,id="bad",S1=(1,0)),dict(source,id="third")]
        observed=[]
        for i,order in enumerate([copies,copies[1:]+copies[:1],copies[::-1]]):
            write_vcf(self.p/"ref.bcf",self.replace_group(self.records,400,order))
            pref=self.run_eval(name=f"order{i}")
            row=self.overall(pref)
            observed.append((row["n_evaluated"],row["n_discordant"],row["n_duplicate_conflict"]))
            self.assertEqual(len(self.duplicate_rows(pref)),1)
        self.assertEqual(len(set(observed)),1)

    def test_multiple_copies_union_conflicting_samples_without_double_counting(self):
        source=next(r for r in self.records if r["pos"]==400)
        copies=[source,dict(source,S1=(1,0)),dict(source,S2=(1,0)),dict(source)]
        write_vcf(self.p/"ref.bcf",self.replace_group(self.records,400,copies))
        pref=self.run_eval(sample=None)
        self.assertEqual({r["sample"] for r in self.duplicate_rows(pref)},{"S1","S2"})
        for sample in ["S1","S2"]:
            self.assertEqual(int(self.overall(pref,sample=sample)["n_duplicate_conflict"]),1)
        stats=self.metadata(pref)["duplicate_counts_by_file"]["reference"]
        self.assertEqual((stats["conflicting_allele_groups"],stats["conflicting_sample_alleles"]),(1,2))

    def test_other_alt_at_same_position_remains_evaluable(self):
        source=next(r for r in self.records if r["pos"]==400)
        records=self.replace_group(self.records,400,[source,dict(source,S1=(1,0)),dict(source,alt="G")])
        estimate=self.replace_group(self.estimate,400,[next(r for r in self.estimate if r["pos"]==400),dict(source,alt="G")])
        write_vcf(self.p/"ref.bcf",records)
        write_vcf(self.p/"est.bcf",estimate)
        pref=self.run_eval()
        row=self.overall(pref)
        self.assertEqual((int(row["n_target_records"]),int(row["n_evaluated"])),(9,7))
        sites=[r for r in self.sites(pref) if r["pos"]=="400"]
        self.assertEqual({r["status"] for r in sites},{"DUPLICATE_PHASE_CONFLICT","CONCORDANT"})
        self.assertEqual(len({r["allele_sha256"] for r in sites}),2)

    def test_conflicted_scaffold_stays_fixed_and_is_not_an_anchor(self):
        anchors=[r for r in self.records if r["pos"] in {100,200,400}]
        write_vcf(self.p/"panel.bcf",[r for r in self.records if r["pos"] in {100,200,300,400}],samples=())
        source=next(r for r in anchors if r["pos"]==200)
        write_vcf(self.p/"scaf.bcf",self.replace_group(anchors,200,[source,dict(source,S1=(1,0))]))
        pref=self.run_eval(["--alignment","scaffold"])
        self.assertEqual(int(self.overall(pref)["n_target_records"]),7)
        self.assertNotIn("200",{r["pos"] for r in self.sites(pref)})
        blocks=read_tsv(str(pref)+".blocks.tsv")
        self.assertEqual(int(blocks[0]["n_anchors"]),2)
        self.assertEqual([(r["context"],r["pos"]) for r in self.duplicate_rows(pref)],[("SCAFFOLD","200")])
        self.assertEqual(self.metadata(pref)["qc_status"],"PASS")

    def test_reference_conflict_in_first_position_does_not_change_scaffold_membership(self):
        source=self.records[0]
        write_vcf(self.p/"ref.bcf",[source,dict(source,S1=(1,0))]+self.records[1:])
        pref=self.run_eval()
        self.assertEqual(int(self.overall(pref)["n_target_records"]),8)
        self.assertEqual(self.duplicate_rows(pref)[0]["context"],"SCAFFOLD")

    def test_conflict_in_unselected_sample_is_not_used_to_filter_selected_sample(self):
        source=next(r for r in self.records if r["pos"]==400)
        write_vcf(self.p/"ref.bcf",self.replace_group(self.records,400,[source,dict(source,S2=(1,0))]))
        pref=self.run_eval()
        self.assertEqual(int(self.overall(pref)["n_duplicate_conflict"]),0)
        self.assertEqual(self.duplicate_rows(pref),[])

    def test_shared_reference_input_reader_excludes_once(self):
        source=next(r for r in self.records if r["pos"]==400)
        write_vcf(self.p/"ref.bcf",self.replace_group(self.records,400,[source,dict(source,S1=(1,0))]))
        pref=self.run_eval(["--input-genotypes",str(self.p/"ref.bcf")])
        self.assertEqual(len(self.duplicate_rows(pref)),1)
        self.assertEqual(int(self.overall(pref)["n_duplicate_conflict"]),1)
        self.assertEqual(self.duplicate_rows(pref)[0]["conflict_roles"],"input,reference")

    def test_scan_continues_through_later_conflicts(self):
        records=[]
        for r in self.records:
            records.append(r)
            if r["pos"] in {400,800}:
                records.append(dict(r,S1=(1,0)))
        write_vcf(self.p/"ref.bcf",records)
        pref=self.run_eval()
        self.assertEqual({r["pos"] for r in self.duplicate_rows(pref)},{"400","800"})
        self.assertEqual(int(self.overall(pref)["n_duplicate_conflict"]),2)
        self.assertEqual(self.metadata(pref)["duplicate_counts_by_file"]["reference"]["conflicting_allele_groups"],2)

    def test_hamming_orientation_recomputed_only_from_retained_targets(self):
        records=[]
        for r in self.records:
            records.append(r)
            if r["pos"] in {300,400,700,900}:
                records.append(dict(r,S1=(1,0)))
        write_vcf(self.p/"ref.bcf",records)
        pref=self.run_eval()
        row=self.overall(pref)
        self.assertEqual((int(row["n_evaluated"]),int(row["n_concordant"]),int(row["n_discordant"])),(3,2,1))
        block=read_tsv(str(pref)+".blocks.tsv")[0]
        self.assertEqual(block["orientation"],"SWAPPED")
        self.assertEqual((int(block["eligible_targets_same"]),int(block["eligible_targets_opposite"])),(1,2))

    def test_strict_identical_mode_still_rejects_conflicts(self):
        source=next(r for r in self.records if r["pos"]==400)
        write_vcf(self.p/"ref.bcf",self.replace_group(self.records,400,[source,dict(source,S1=(1,0))]))
        pref=self.run_eval(["--duplicate-policy","identical"],name="strict",expected=2)
        self.assertEqual(self.metadata(pref)["qc_status"],"FAIL")

    def test_wrapper_with_no_ps_defaults_to_exclusion(self):
        source=next(r for r in self.records if r["pos"]==400)
        records=self.replace_group(self.records,400,[dict(source,S1=(1,1)),dict(source,S1=(0,0))])
        write_vcf(self.p/"ref.bcf",records,no_ps=True)
        write_vcf(self.p/"est.bcf",self.estimate,no_ps=True)
        write_vcf(self.p/"scaf.bcf",self.records[:2],no_ps=True)
        env=dict(os.environ,REFERENCE_VCF=str(self.p/"ref.bcf"),ESTIMATE_VCF=str(self.p/"est.bcf"),
                 SCAFFOLD_VCF=str(self.p/"scaf.bcf"),PANEL_SITES_VCF=str(self.p/"panel.bcf"),
                 MISSING_PS="chromosome",PYTHON_BIN=sys.executable)
        env.pop("DUPLICATE_POLICY",None)
        proc=subprocess.run(["bash",str(HERE/"run_chr.sh"),"chr1","S1",str(self.p/"wrapped")],env=env,capture_output=True,text=True)
        self.assertEqual(proc.returncode,0,proc.stderr)
        pref=self.p/"wrapped/chr1/S1"
        self.assertEqual(self.metadata(pref)["arguments"]["duplicate_policy"],"exclude-conflicts")
        self.assertEqual(len(self.duplicate_rows(pref)),1)

    def test_aggregation_preserves_conflict_counts_and_accounting(self):
        source=next(r for r in self.records if r["pos"]==400)
        write_vcf(self.p/"ref.bcf",self.replace_group(self.records,400,[source,dict(source,S1=(1,0),S2=(1,0))]))
        pref=self.run_eval(sample=None)
        proc=subprocess.run([sys.executable,str(HERE/"summarize_concordance.py"),"--summaries",str(pref)+".summary.tsv",
                             "--out-prefix",str(self.p/"agg")],capture_output=True,text=True)
        self.assertEqual(proc.returncode,0,proc.stderr)
        overall=next(r for r in read_tsv(self.p/"agg.cohort.tsv") if r["stratum"]=="ALL_NON_SCAFFOLD" and r["level"]=="overall")
        self.assertEqual((int(overall["n_duplicate_conflict"]),int(overall["n_reference_duplicate_conflict"])),(2,2))

class LegacyDuplicateExclusion(unittest.TestCase):
    setUp=legacy.ExistingWhatsHap.setUp
    tearDown=legacy.ExistingWhatsHap.tearDown
    make_tables=legacy.ExistingWhatsHap.make_tables
    run_eval=legacy.ExistingWhatsHap.run_eval
    results=legacy.ExistingWhatsHap.results

    def test_legacy_conflict_row_excluded_and_original_hamming_not_reused(self):
        records=[]
        for r in self.records:
            records.append(r)
            if r["pos"]==500:
                records.append(dict(r,S1=(1,0)))
        write_vcf(self.p/"ref.bcf",records,samples=("S1",))
        pref=self.run_eval()
        overall=self.results(pref)[("overall","ALL")]
        self.assertEqual((int(overall["n_scored"]),int(overall["n_discordant"])),(5,1))
        meta=json.loads(Path(str(pref)+".whatshap_qc.json").read_text())
        self.assertEqual(meta["reported_largestblock_hamming"],2)
        self.assertEqual(meta["qc_counts"]["DUPLICATE_CONFLICT_POSITION_EXCLUDED"],1)
        self.assertEqual(meta["qc_status"],"PASS")

    def test_legacy_position_with_conflicted_other_alt_is_conservatively_excluded(self):
        records=[]
        for r in self.records:
            records.append(r)
            if r["pos"]==300:
                records.extend([dict(r,alt="G"),dict(r,alt="G",S1=(1,0))])
        write_vcf(self.p/"ref.bcf",records,samples=("S1",))
        pref=self.run_eval()
        self.assertEqual(int(self.results(pref)[("overall","ALL")]["n_scored"]),5)

if __name__=="__main__":
    unittest.main(verbosity=2)
