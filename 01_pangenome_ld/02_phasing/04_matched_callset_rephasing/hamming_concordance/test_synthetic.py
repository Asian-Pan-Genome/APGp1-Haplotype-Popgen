#!/usr/bin/env python3
"""Small independent integration cases for scientific denominator/orientation checks."""
import csv
import gzip
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pysam
import pysam.bcftools

HERE = Path(__file__).resolve().parent

def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write_vcf(path, records, samples=("S1", "S2"), no_ps=False, chrom="chr1"):
    header = pysam.VariantHeader()
    header.contigs.add(chrom, length=100000)
    header.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    if not no_ps:
        header.add_line('##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">')
    header.add_line('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV class">')
    header.add_line('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="SV length">')
    header.add_line('##INFO=<ID=END,Number=1,Type=Integer,Description="End coordinate">')
    for s in samples:
        header.add_sample(s)
    with pysam.VariantFile(str(path), "wb", header=header) as f:
        for x in records:
            span = abs(x.get("svlen", 1)) if x.get("alt", "").startswith("<") else len(x.get("ref", "A"))
            r = f.new_record(contig=chrom, start=x["pos"]-1, stop=x["pos"]-1+span,
                             alleles=(x.get("ref", "A"), x.get("alt", "C")), id=x.get("id", str(x["pos"])))
            if "svtype" in x:
                r.info["SVTYPE"] = x["svtype"]
            if "svlen" in x:
                r.info["SVLEN"] = x["svlen"]
            for s in samples:
                r.samples[s]["GT"] = x.get(s, (0, 1))
                r.samples[s].phased = x.get("phased_"+s, True)
                if not no_ps:
                    r.samples[s]["PS"] = x.get("ps", 1)
            f.write(r)
    pysam.bcftools.index("-f", str(path))

class Integration(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.p = Path(self.temp.name)
        self.records = [
            dict(pos=100), dict(pos=200),
            dict(pos=300),
            dict(pos=400, alt="AT"),
            dict(pos=500, alt="A"+"T"*50),
            dict(pos=600, ref="A"+"G"*50, alt="A"),
            dict(pos=700), dict(pos=800),
            dict(pos=900, alt="<INV>", svtype="INV", svlen=100),
            dict(pos=1000), dict(pos=1100), dict(pos=1200), dict(pos=1300),
        ]
        self.make()

    def tearDown(self):
        self.temp.cleanup()

    def make(self, conflict=False, wrong_scaffold=False, no_anchors=False, no_ps=False, only_scaffold_samples=None, chrom="chr1"):
        write_vcf(self.p/"ref.bcf", self.records, no_ps=no_ps, chrom=chrom)
        q = []
        for r in self.records:
            if r["pos"] == 1100:
                continue
            x = dict(r, S1=(1, 0))  # Whole chromosome labelling swapped for S1.
            if r["pos"] in {400, 500, 600, 700}:
                x["S1"] = (0, 1)  # Truly misplaced after scaffold orientation.
            if r["pos"] == 1000:
                x["ps"] = 2  # Both samples: target block with no anchors.
            if r["pos"] == 1200:
                x["phased_S1"] = False
                x["phased_S2"] = False
            if conflict and r["pos"] == 200:
                x["S1"] = (0, 1)
            if no_anchors and r["pos"] in {100, 200, 800}:
                continue
            q.append(x)
        write_vcf(self.p/"est.bcf", q, no_ps=no_ps, chrom=chrom)
        scaffold = [dict(x) for x in self.records if x["pos"] in {100, 200, 800}]
        if wrong_scaffold:
            scaffold[1]["S1"] = (1, 0)
        write_vcf(self.p/"scaf.bcf", scaffold, samples=only_scaffold_samples or ("S1", "S2"), no_ps=no_ps, chrom=chrom)
        # Position 300 is in the panel, but allele A>C is NOT: A>G must not exclude it.
        panel = [dict(pos=100), dict(pos=200), dict(pos=300, alt="G"), dict(pos=700)]
        write_vcf(self.p/"panel.bcf", panel, samples=(), no_ps=no_ps, chrom=chrom)
        raw = [dict(x) for x in self.records]
        raw[-1]["S1"] = (None, None)
        raw[-1]["S2"] = (None, None)
        write_vcf(self.p/"input.bcf", raw, no_ps=no_ps, chrom=chrom)

    def run_eval(self, extra=(), expected=0, name="result", use_input=True):
        cmd = [sys.executable, str(HERE/"classify_scaffold_phase.py"),
               "--reference", str(self.p/"ref.bcf"), "--estimate", str(self.p/"est.bcf"),
               "--scaffold", str(self.p/"scaf.bcf"), "--panel-sites", str(self.p/"panel.bcf"),
               "--chrom", "chr1", "--out-prefix", str(self.p/name), "--write-sites",
               "--alignment", "scaffold", "--target-scope", "out-of-panel"]
        if use_input:
            cmd += ["--input-genotypes", str(self.p/"input.bcf")]
        proc = subprocess.run(cmd+list(extra), capture_output=True, text=True)
        self.assertEqual(proc.returncode, expected, proc.stderr)
        return self.p/name

    def test_denominators_and_fixed_orientation(self):
        pref = self.run_eval()
        rows = read_tsv(str(pref)+".summary.tsv")
        s1 = {(r["level"], r["variant_class"]): r for r in rows if r["sample"] == "S1" and r["stratum"] == "ALL_NON_SCAFFOLD"}
        allr = s1[("overall", "ALL")]
        # Targets: 300/400/500/600/900/1000/1100/1200/1300 = 9.
        # Scored: 300,400,500,600,900 = 5. Wrong: 400,500,600 = 3.
        self.assertEqual(int(allr["n_target_records"]), 9)
        self.assertEqual(int(allr["n_reference_het"]), 9)
        self.assertEqual(int(allr["n_evaluated"]), 5)
        self.assertEqual(int(allr["n_concordant"]), 2)
        self.assertEqual(int(allr["n_discordant"]), 3)
        self.assertEqual(float(allr["concordance"]), 0.4)
        self.assertEqual(float(s1[("sv_class", "INS")]["concordance"]), 0)
        self.assertEqual(float(s1[("sv_class", "DEL")]["concordance"]), 0)
        self.assertEqual(int(s1[("sv_type", "INV")]["n_evaluated"]), 1)
        exc = {r["reason"]: int(r["n"]) for r in read_tsv(str(pref)+".exclusions.tsv") if r["sample"] == "S1" and r["level"] == "overall"}
        self.assertEqual(exc, {"INSUFFICIENT_ANCHORS":1, "ESTIMATE_SITE_ABSENT":1, "ESTIMATE_UNPHASED":1, "INPUT_GT_MISSING_OR_NON_DIPLOID":1})
        with gzip.open(str(pref)+".sites.tsv.gz", "rt") as f:
            sites = list(csv.DictReader(f, delimiter="\t"))
        self.assertNotIn("700", {r["pos"] for r in sites})
        self.assertNotIn("800", {r["pos"] for r in sites})
        self.assertEqual({r["status"] for r in sites if r["pos"] == "300"}, {"CONCORDANT"})

    def test_conflicting_anchors_fail(self):
        self.make(conflict=True)
        pref = self.run_eval(expected=2)
        with open(str(pref)+".metadata.json") as f:
            self.assertEqual(json.load(f)["qc_status"], "FAIL")

    def test_wrong_assembly_scaffold_fail(self):
        self.make(wrong_scaffold=True)
        pref = self.run_eval(expected=2)
        with open(str(pref)+".metadata.json") as f:
            self.assertGreater(json.load(f)["n_scaffold_reference_conflicts"], 0)

    def test_target_only_estimate_fail(self):
        self.make(no_anchors=True)
        self.run_eval(expected=2)

    def test_missing_ps_requires_explicit_policy(self):
        self.make(no_ps=True)
        self.run_eval(expected=1, name="no_policy")
        self.run_eval(extra=["--missing-ps", "chromosome"], name="explicit_policy")

    def test_declared_targets_absent_reference_counted(self):
        targets = [dict(pos=300), next(x for x in self.records if x["pos"] == 900), dict(pos=9999)]
        write_vcf(self.p/"targets.bcf", targets, samples=())
        pref = self.run_eval(extra=["--targets", str(self.p/"targets.bcf")])
        with open(str(pref)+".metadata.json") as f:
            meta = json.load(f)
        self.assertEqual(meta["qc_counts"]["declared_target_records_absent_reference"], 1)
        self.assertEqual(meta["qc_counts"]["non_scaffold_target_records"], 2)

    def test_no_input_does_not_claim_original_genotypes_checked(self):
        pref = self.run_eval(use_input=False)
        with open(str(pref)+".metadata.json") as f:
            self.assertFalse(json.load(f)["prephasing_genotypes_checked"])

    def test_duplicate_exact_records_fail(self):
        write_vcf(self.p/"ref.bcf", [dict(pos=100),dict(pos=100),dict(pos=200)])
        self.run_eval(extra=["--duplicate-policy", "error"], expected=2)

    def test_aggregation_counts_and_unique_sites(self):
        pref = self.run_eval()
        result = subprocess.run([sys.executable, str(HERE/"summarize_concordance.py"),
                                 "--summaries", str(pref)+".summary.tsv", "--out-prefix", str(self.p/"total")], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        row = next(r for r in read_tsv(self.p/"total.cohort.tsv") if r["level"] == "overall")
        self.assertEqual(int(row["n_unique_target_records"]), 9)
        self.assertEqual(int(row["n_evaluated"]), 10)
        self.assertEqual(float(row["pooled_concordance"]), 0.7)

    def test_chromosome_aggregation_is_count_weighted(self):
        write_vcf(self.p/"targets_all.bcf", self.records, samples=())
        first = self.run_eval(extra=["--targets", str(self.p/"targets_all.bcf")], name="first")
        self.make(chrom="chr2")
        write_vcf(self.p/"targets_one.bcf", [dict(pos=300)], samples=(), chrom="chr2")
        second = self.run_eval(extra=["--targets", str(self.p/"targets_one.bcf"), "--chrom", "chr2"], name="second")
        proc = subprocess.run([sys.executable, str(HERE/"summarize_concordance.py"), "--summaries",
                               str(first)+".summary.tsv", str(second)+".summary.tsv",
                               "--out-prefix", str(self.p/"weighted")], capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        row = next(r for r in read_tsv(self.p/"weighted.per_sample.tsv") if r["sample"] == "S1" and r["level"] == "overall")
        self.assertEqual(int(row["n_evaluated"]), 6)
        self.assertEqual(float(row["concordance"]), 0.5)  # (2+1)/(5+1), not (0.4+1)/2.

if __name__ == "__main__":
    unittest.main(verbosity=2)
