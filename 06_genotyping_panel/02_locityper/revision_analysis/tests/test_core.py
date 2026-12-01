from __future__ import annotations

import pandas as pd

from locityper_core import (
    CATEGORY_ORDER,
    CohortDefinition,
    build_threshold_grid,
    classify_cohort,
    read_and_prepare_eval,
)


def test_metric_selection_uses_direct_calls_only_for_requested_prefixes(tmp_path):
    table = pd.DataFrame(
        {
            "sample": ["C001", "C001", "HG001", "HG001"],
            "locus": ["L1"] * 4,
            "genotype": ["a,b"] * 4,
            "query_type": ["hap"] * 4,
            "qv": [10, 11, 12, 13],
            "div": [0.1, 0.09, 0.08, 0.07],
            "avail_qv": [20, 21, 22, 23],
            "avail_div": [0.01, 0.009, 0.008, 0.007],
        }
    )
    path = tmp_path / "eval.tsv"
    table.to_csv(path, sep="\t", index=False)
    prepared = read_and_prepare_eval(path, "minus", use_direct_call_prefixes=("C", "K"))
    assert prepared.loc[prepared["sample"] == "C001", "selected_qv"].tolist() == [10, 11]
    assert prepared.loc[prepared["sample"] == "HG001", "selected_qv"].tolist() == [22, 23]


def _synthetic_tables():
    rows_plus = []
    rows_minus = []
    paired_rows = []
    samples = [("EAS1", "EAS"), ("NON1", "AFR")]
    loci = ["refractory", "stable", "responsive"]
    for sample, population in samples:
        for locus in loci:
            for hap_index in (0, 1):
                plus_qv = 30.0
                minus_qv = 30.0
                plus_missing = minus_missing = False
                if locus == "refractory" and hap_index == 0:
                    plus_qv = minus_qv = float("nan")
                    plus_missing = minus_missing = True
                elif locus == "stable" and sample == "EAS1":
                    plus_qv, minus_qv = 30.5, 30.0
                elif locus == "responsive" and sample == "EAS1":
                    plus_qv, minus_qv = 33.0, 30.0
                common = {"sample": sample, "locus": locus, "hap_index": hap_index}
                rows_plus.append({**common, "panel": "plus", "metric_source": "availability", "selected_qv": plus_qv, "selected_div": 0.001, "is_no_call": plus_missing})
                rows_minus.append({**common, "panel": "minus", "metric_source": "availability", "selected_qv": minus_qv, "selected_div": 0.002, "is_no_call": minus_missing})
                paired_rows.append(
                    {
                        **common,
                        "metric_source_plus": "availability",
                        "selected_qv_plus": plus_qv,
                        "selected_div_plus": 0.001,
                        "is_no_call_plus": plus_missing,
                        "metric_source_minus": "availability",
                        "selected_qv_minus": minus_qv,
                        "selected_div_minus": 0.002,
                        "is_no_call_minus": minus_missing,
                        "population": population,
                    }
                )
    return pd.DataFrame(rows_plus), pd.DataFrame(rows_minus), pd.DataFrame(paired_rows)


def test_three_class_rule_and_threshold_grid():
    plus, minus, paired = _synthetic_tables()
    cohort = CohortDefinition(
        name="test",
        samples=("EAS1", "NON1"),
        eas_samples=("EAS1",),
        non_eas_samples=("NON1",),
    )
    result = classify_cohort(plus, minus, paired, cohort)
    labels = result.set_index("locus")["category"].to_dict()
    assert labels == {
        "refractory": "Locityper-refractory",
        "stable": "Panel-saturated",
        "responsive": "Panel-responsive",
    }
    assert set(labels.values()) == set(CATEGORY_ORDER)

    grid = build_threshold_grid(plus, minus, paired, cohort)
    assert len(grid) == 3 * 9
    assert grid[["qv_cap", "no_call_threshold", "delta_qv_threshold"]].drop_duplicates().shape[0] == 9
    assert set(grid["qv_cap"]) == {45.0}
