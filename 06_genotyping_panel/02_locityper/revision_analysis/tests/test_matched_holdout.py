from __future__ import annotations

import pandas as pd

from matched_holdout import make_matched_holdout_assignments


def test_matched_holdout_split_is_source_and_size_matched():
    rows = []
    for i in range(160):
        rows.append({"sample": f"C{i:03d}", "population": "EAS"})
    for population, n in [("AFR", 47), ("AMR", 23), ("EUR", 7), ("SAS", 9)]:
        for i in range(n):
            rows.append({"sample": f"HG{population}{i:03d}", "population": population})
    for i in range(14):
        rows.append({"sample": f"HGEAS{i:03d}", "population": "EAS"})

    meta = pd.DataFrame(rows)
    assignments, development, validation = make_matched_holdout_assignments(
        meta,
        meta["sample"],
        seed=42,
        direct_prefixes=("C",),
    )

    assert len(development.eas_samples) == len(validation.eas_samples) == 80
    assert len(development.non_eas_samples) == len(validation.non_eas_samples) == 43
    assert not (set(development.samples) & set(validation.samples))
    excluded = assignments.loc[
        assignments["reviewer7_group"] == "excluded_public_EAS_metric_mismatch",
        "sample",
    ]
    assert len(excluded) == 14
