from __future__ import annotations

import contextlib
import io
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SCRIPT_DIR))

import pangenie_panel_eval as pe  # noqa: E402


class VariantDefinitionTests(unittest.TestCase):
    def test_sv_length_50_is_inclusive(self) -> None:
        sv_class, length = pe.infer_sv_class_and_length("A", "A" * 50, {"TYPE": "INS", "SVLEN": "49"})
        self.assertEqual((sv_class, length), ("INS", 49))
        self.assertLess(length, 50)

        sv_class, length = pe.infer_sv_class_and_length("A", "A" * 51, {"TYPE": "INS", "SVLEN": "50"})
        self.assertEqual((sv_class, length), ("INS", 50))
        self.assertGreaterEqual(length, 50)

    def test_af_boundaries(self) -> None:
        self.assertEqual(pe.af_bin(0.009999), "rare_<1%")
        self.assertEqual(pe.af_bin(0.01), "low_frequency_1-<5%")
        self.assertEqual(pe.af_bin(0.049999), "low_frequency_1-<5%")
        self.assertEqual(pe.af_bin(0.05), "common_>=5%")
        self.assertIsNone(pe.af_bin(None))

    def test_partial_gt_contributes_known_haplotype(self) -> None:
        genotypes = [
            pe.parse_gt_alleles("GT", "1/."),
            pe.parse_gt_alleles("GT", "0|."),
            pe.parse_gt_alleles("GT", "1|0"),
        ]
        self.assertEqual(pe.donor_ac_an(genotypes), (2, 4))
        self.assertIsNone(pe.diploid_dosage(genotypes[0]))
        with self.assertRaises(pe.EvaluationError):
            pe.diploid_dosage([2, None])


class RepresentationTests(unittest.TestCase):
    def test_carried_alt_paths_determine_representation(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            panel = Path(tmpdir) / "panel.vcf"
            panel.write_text(
                "##fileformat=VCFv4.2\n"
                "##INFO=<ID=ID,Number=A,Type=String,Description=\"IDs\">\n"
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tp1\tp2\n"
                "chr1\t10\tb1\tA\tC,G\t.\tPASS\tID=a:b,c\tGT\t1|.\t0/2\n"
                "chr1\t20\tb2\tA\tT\t.\tPASS\tID=d\tGT\t0|.\t0/0\n",
                encoding="utf-8",
            )
            represented, samples = pe.represented_atomic_ids(panel)
        self.assertEqual(samples, ["p1", "p2"])
        self.assertEqual(represented, {"a", "b", "c"})


class MetricTests(unittest.TestCase):
    @staticmethod
    def make_sites() -> list[pe.EvalSite]:
        return [
            pe.EvalSite("truth1_exact", True, 1, True, pe.Call(1, 200)),
            pe.EvalSite("truth2_wrong_dosage", True, 2, True, pe.Call(1, 199)),
            pe.EvalSite("truth0_false_positive", True, 0, True, pe.Call(1, 200)),
            pe.EvalSite("truth1_unrepresented", True, 1, False, pe.Call(1, 1000)),
            pe.EvalSite("truth0_no_call", True, 0, True, None),
            pe.EvalSite("globally_unavailable", False, 1, False, None),
            pe.EvalSite("missing_truth", True, None, True, pe.Call(0, 1000)),
        ]

    def test_gq_boundary_and_no_call(self) -> None:
        self.assertTrue(pe.call_passes(pe.Call(1, 200), 200))
        self.assertFalse(pe.call_passes(pe.Call(1, 199), 200))
        self.assertFalse(pe.call_passes(pe.Call(None, 1000), None))
        self.assertFalse(pe.call_passes(None, None))
        self.assertEqual(pe.format_threshold(200.0), "200")

    def test_unfiltered_metrics(self) -> None:
        result = pe.summarize_sites(self.make_sites(), None)
        self.assertEqual(result["n_eligible_truth_positive"], 3)
        self.assertEqual(result["n_globally_unavailable_truth_positive"], 1)
        self.assertEqual(result["n_truth_missing"], 1)
        self.assertEqual(result["n_exact_truth_positive"], 1)
        self.assertEqual((result["tp_nonref"], result["fp_nonref"], result["fn_nonref"]), (2, 1, 1))
        self.assertAlmostEqual(result["representation_rate"], 2 / 3)
        self.assertAlmostEqual(result["exact_recovery"], 1 / 3)
        self.assertAlmostEqual(result["nonref_precision"], 2 / 3)
        self.assertAlmostEqual(result["nonref_recall"], 2 / 3)
        self.assertAlmostEqual(result["nonref_f1"], 2 / 3)
        self.assertAlmostEqual(result["conditional_wgc"], 1 / 3)
        self.assertAlmostEqual(result["conditional_call_rate"], 3 / 4)

    def test_gq200_metrics_keep_truth_denominator(self) -> None:
        result = pe.summarize_sites(self.make_sites(), 200)
        self.assertEqual(result["n_eligible_truth_positive"], 3)
        self.assertEqual(result["n_exact_truth_positive"], 1)
        self.assertEqual((result["tp_nonref"], result["fp_nonref"], result["fn_nonref"]), (1, 1, 2))
        self.assertAlmostEqual(result["representation_rate"], 2 / 3)
        self.assertAlmostEqual(result["exact_recovery"], 1 / 3)
        self.assertAlmostEqual(result["nonref_precision"], 1 / 2)
        self.assertAlmostEqual(result["nonref_recall"], 1 / 3)
        self.assertAlmostEqual(result["nonref_f1"], 0.4)
        self.assertAlmostEqual(result["conditional_wgc"], 0.5)
        self.assertAlmostEqual(result["conditional_call_rate"], 2 / 4)

    def test_empty_denominators_are_none(self) -> None:
        result = pe.summarize_sites([], 200)
        for metric in (
            "representation_rate",
            "exact_recovery",
            "nonref_precision",
            "nonref_recall",
            "nonref_f1",
            "conditional_wgc",
            "conditional_call_rate",
        ):
            self.assertIsNone(result[metric])

    def test_no_positive_calls_has_zero_recall_and_f1(self) -> None:
        sites = [pe.EvalSite("v", True, 1, True, pe.Call(0, 500))]
        result = pe.summarize_sites(sites, 200)
        self.assertIsNone(result["nonref_precision"])
        self.assertEqual(result["nonref_recall"], 0)
        self.assertEqual(result["nonref_f1"], 0)


class BedTests(unittest.TestCase):
    def test_half_coverage_is_inclusive(self) -> None:
        intervals = [
            pe.VariantInterval("half", "chr1", 0, 100),
            pe.VariantInterval("below", "chr1", 100, 200),
        ]
        with tempfile.TemporaryDirectory() as tmpdir:
            bed = Path(tmpdir) / "context.bed"
            bed.write_text("chr1\t0\t50\nchr1\t100\t149\n", encoding="utf-8")
            fractions = pe.compute_bed_fractions(intervals, bed)
        self.assertEqual(fractions["half"], 0.5)
        self.assertEqual(fractions["below"], 0.49)
        selected = {variant_id for variant_id, fraction in fractions.items() if fraction >= 0.5}
        self.assertEqual(selected, {"half"})

    def test_overlapping_bed_is_rejected(self) -> None:
        intervals = [pe.VariantInterval("v", "chr1", 0, 100)]
        with tempfile.TemporaryDirectory() as tmpdir:
            bed = Path(tmpdir) / "overlap.bed"
            bed.write_text("chr1\t0\t60\nchr1\t50\t90\n", encoding="utf-8")
            with self.assertRaises(pe.EvaluationError):
                pe.compute_bed_fractions(intervals, bed)


class CliErrorTests(unittest.TestCase):
    def test_input_error_returns_nonzero_with_stderr(self) -> None:
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            code = pe.main(
                [
                    "prepare",
                    "--master-bi",
                    "missing.bi.vcf.gz",
                    "--master-multi",
                    "missing.multi.vcf.gz",
                    "--heldout-tsv",
                    "missing.tsv",
                    "--context-bed",
                    "A=missing1.bed",
                    "--context-bed",
                    "B=missing2.bed",
                    "--context-bed",
                    "C=missing3.bed",
                    "--catalog",
                    "out.sqlite",
                ]
            )
        self.assertNotEqual(code, 0)
        self.assertIn("ERROR:", stderr.getvalue())


if __name__ == "__main__":
    unittest.main()
