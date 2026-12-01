from pathlib import Path

import pandas as pd

from controlled_panel_core import EvalRun, make_pair_effect, read_eval_run


def test_historical_filter_and_no_call(tmp_path: Path):
    path = tmp_path / "BAL40.rep1.eval.csv"
    path.write_text(
        "sample\tlocus\tgenotype\tquality\ttotal_reads\tunexpl_reads\tweight_dist\twarnings\tquery_type\tedit\tsize\tdiv\tqv\n"
        "E1\tL1\tA,B\t1\t1\t0\t0\t*\thap\t1\t100\t0.01\t20\n"
        "E1\tL1\tA,B\t1\t1\t0\t0\t*\thap\tNA\tNA\tNA\tNA\n"
        "E1\tL1\tA,B\t1\t1\t0\t0\t*\tgt\t1\t100\t0.01\t20\n"
        "E1\tL2\t*\thap\tNA\tNA\tNA\tNA\n"
    )
    df, qc = read_eval_run(EvalRun("BAL40", 1, path), {"E1": "EAS"}, 45)
    assert len(df) == 2
    assert df.is_no_call.sum() == 1
    assert qc["genotype_star_rows"] == 1
    assert qc["genotype_star_sample_loci"] == 1
    assert list(df.qv_capped) == [20.0, 0.0]


def test_ancestry_orientation():
    rows = []
    for panel, eas_qv, non_qv in [("EAS20", 10, 30), ("EAS80", 30, 10)]:
        for sample, ancestry, qv in [("E", "EAS", eas_qv), ("N", "Non-EAS", non_qv)]:
            for hap_index in (0, 1):
                rows.append(
                    {
                        "panel": panel,
                        "replicate": 1,
                        "sample": sample,
                        "ancestry": ancestry,
                        "locus": "L",
                        "hap_index": hap_index,
                        "qv_capped": qv,
                        "div": 0.01,
                        "is_no_call": False,
                        "qv": qv,
                    }
                )
    data = pd.DataFrame(rows)
    effect, _ = make_pair_effect(data, "EAS20", "EAS80", reverse_non_eas=True)
    assert set(effect.qv_effect) == {20.0}
