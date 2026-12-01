#!/usr/bin/env python3
"""Source- and metric-matched cohort construction for Reviewer 7."""

from __future__ import annotations

from typing import Iterable, Sequence

import numpy as np
import pandas as pd

from locityper_core import CohortDefinition, DIRECT_CALL_PREFIXES, InputError


def make_matched_holdout_assignments(
    sample_population: pd.DataFrame,
    evaluation_samples: Iterable[str],
    seed: int = 42,
    direct_prefixes: Sequence[str] = DIRECT_CALL_PREFIXES,
    eas_label: str = "EAS",
) -> tuple[pd.DataFrame, CohortDefinition, CohortDefinition]:
    """Create source-matched development and held-out validation cohorts.

    The split removes public EAS individuals because their APGp1+ and APGp1-
    metrics use a different availability/LOO construction from the APGp1 EAS
    individuals that define Delta QV. All APGp1 EAS individuals are split
    80/80, and all public non-EAS individuals are split 43/43 while preserving
    ancestry composition as closely as possible.

    Within each source/ancestry stratum, sample IDs are sorted before a single
    seeded shuffle. For odd-sized public non-EAS strata, the two largest strata
    are rounded up in development so that both cohorts contain exactly 43
    public non-EAS individuals.
    """
    evaluation_samples = set(map(str, evaluation_samples))
    meta = sample_population[sample_population["sample"].isin(evaluation_samples)].copy()
    if set(meta["sample"]) != evaluation_samples:
        missing = sorted(evaluation_samples - set(meta["sample"]))
        raise InputError(f"Population metadata missing evaluation samples: {missing[:10]}")

    meta["source_group"] = np.where(
        meta["sample"].str.startswith(tuple(direct_prefixes)),
        "APGp1",
        "public",
    )

    apgp1_eas = sorted(
        meta.loc[(meta["source_group"] == "APGp1") & (meta["population"] == eas_label), "sample"]
    )
    public_eas = sorted(
        meta.loc[(meta["source_group"] == "public") & (meta["population"] == eas_label), "sample"]
    )
    public_non_eas = meta.loc[
        (meta["source_group"] == "public") & (meta["population"] != eas_label),
        ["sample", "population"],
    ].copy()

    if len(apgp1_eas) != 160:
        raise InputError(f"Expected 160 APGp1 EAS samples; found {len(apgp1_eas)}")
    if len(public_non_eas) != 86:
        raise InputError(f"Expected 86 public non-EAS samples; found {len(public_non_eas)}")

    rng = np.random.default_rng(seed)
    apgp1_array = np.asarray(apgp1_eas, dtype=object)
    rng.shuffle(apgp1_array)
    development_eas = sorted(apgp1_array[:80].tolist())
    validation_eas = sorted(apgp1_array[80:].tolist())

    stratum_sizes = public_non_eas.groupby("population", observed=True)["sample"].size().sort_values(ascending=False)
    base_counts = (stratum_sizes // 2).astype(int)
    extra_needed = 43 - int(base_counts.sum())
    odd_strata = [pop for pop in stratum_sizes.index if stratum_sizes.loc[pop] % 2 == 1]
    odd_strata = sorted(odd_strata, key=lambda pop: (-int(stratum_sizes.loc[pop]), str(pop)))
    development_counts = base_counts.copy()
    for pop in odd_strata[:extra_needed]:
        development_counts.loc[pop] += 1

    development_non_eas: list[str] = []
    validation_non_eas: list[str] = []
    for population in sorted(stratum_sizes.index):
        samples = np.asarray(
            sorted(public_non_eas.loc[public_non_eas["population"] == population, "sample"]),
            dtype=object,
        )
        rng.shuffle(samples)
        n_development = int(development_counts.loc[population])
        development_non_eas.extend(samples[:n_development].tolist())
        validation_non_eas.extend(samples[n_development:].tolist())

    development_non_eas = sorted(development_non_eas)
    validation_non_eas = sorted(validation_non_eas)
    if len(development_non_eas) != 43 or len(validation_non_eas) != 43:
        raise InputError(
            "Matched non-EAS split failed: "
            f"development={len(development_non_eas)}, validation={len(validation_non_eas)}"
        )

    development = CohortDefinition(
        name="development",
        samples=tuple(development_eas + development_non_eas),
        eas_samples=tuple(development_eas),
        non_eas_samples=tuple(development_non_eas),
    )
    validation = CohortDefinition(
        name="validation",
        samples=tuple(validation_eas + validation_non_eas),
        eas_samples=tuple(validation_eas),
        non_eas_samples=tuple(validation_non_eas),
    )

    assignment = meta[["sample", "population", "source_group"]].copy()
    assignment["reviewer7_group"] = "not_used"
    assignment.loc[assignment["sample"].isin(development.eas_samples), "reviewer7_group"] = "development_EAS"
    assignment.loc[assignment["sample"].isin(development.non_eas_samples), "reviewer7_group"] = "development_non_EAS"
    assignment.loc[assignment["sample"].isin(validation.eas_samples), "reviewer7_group"] = "validation_EAS"
    assignment.loc[assignment["sample"].isin(validation.non_eas_samples), "reviewer7_group"] = "validation_non_EAS"
    assignment.loc[assignment["sample"].isin(public_eas), "reviewer7_group"] = "excluded_public_EAS_metric_mismatch"
    assignment = assignment.sort_values(["reviewer7_group", "population", "sample"]).reset_index(drop=True)
    return assignment, development, validation
