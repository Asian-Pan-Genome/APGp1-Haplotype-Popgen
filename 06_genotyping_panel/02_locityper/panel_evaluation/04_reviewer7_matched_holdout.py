#!/usr/bin/env python3
"""Reviewer 7 sensitivity, uncertainty, and matched held-out validation."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from locityper_core import (
    DEFAULT_DELTA_QV_THRESHOLD,
    DEFAULT_NO_CALL_THRESHOLD,
    DEFAULT_QV_CAP,
    bootstrap_cohort,
    build_threshold_grid,
    category_counts,
    classification_agreement,
    classify_cohort,
    continuous_validation_metrics,
    read_prepared_table,
    read_sample_population,
    threshold_grid_agreement,
    threshold_stability,
    write_tsv,
)
from matched_holdout import make_matched_holdout_assignments


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run source- and metric-matched Reviewer 7 robustness analyses.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--workdir", default="work")
    parser.add_argument("--sample-pop", required=True)
    parser.add_argument("--outdir", default="results/reviewer7_matched")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--bootstrap", type=int, default=1000)
    return parser.parse_args()


def summarize_stability(table: pd.DataFrame, cohort_name: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Summarize threshold, sampling, and joint stability across loci."""
    metrics = ["threshold_stability", "sampling_stability", "joint_stability"]
    overall_rows = []
    category_rows = []
    for metric in metrics:
        values = table[metric].astype(float)
        overall_rows.append({
            "cohort": cohort_name,
            "metric": metric,
            "n_loci": int(values.notna().sum()),
            "min": float(values.min()),
            "q025": float(values.quantile(0.025)),
            "q25": float(values.quantile(0.25)),
            "median": float(values.median()),
            "mean": float(values.mean()),
            "q75": float(values.quantile(0.75)),
            "q975": float(values.quantile(0.975)),
            "max": float(values.max()),
        })
        for category, group in table.groupby("category", observed=True):
            category_values = group[metric].astype(float)
            category_rows.append({
                "cohort": cohort_name,
                "category": category,
                "metric": metric,
                "n_loci": int(category_values.notna().sum()),
                "min": float(category_values.min()),
                "q025": float(category_values.quantile(0.025)),
                "q25": float(category_values.quantile(0.25)),
                "median": float(category_values.median()),
                "mean": float(category_values.mean()),
                "q75": float(category_values.quantile(0.75)),
                "q975": float(category_values.quantile(0.975)),
                "max": float(category_values.max()),
            })
    return pd.DataFrame(overall_rows), pd.DataFrame(category_rows)


def classification_transitions(confusion: pd.DataFrame) -> pd.DataFrame:
    """Convert the wide confusion matrix into a long transition table."""
    return confusion.melt(
        id_vars="development_category",
        var_name="validation_category",
        value_name="n_loci",
    )


def main() -> None:
    args = parse_args()
    workdir = Path(args.workdir)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    panel_plus = read_prepared_table(workdir / "panel_plus.prepared.tsv.gz")
    panel_minus = read_prepared_table(workdir / "panel_minus.prepared.tsv.gz")
    paired = read_prepared_table(workdir / "paired_haplotypes.tsv.gz")
    sample_population = read_sample_population(args.sample_pop)

    evaluation_samples = sorted(set(panel_plus["sample"]).union(panel_minus["sample"]))
    assignments, development, validation = make_matched_holdout_assignments(
        sample_population,
        evaluation_samples,
        seed=args.seed,
    )
    write_tsv(assignments, outdir / "cohort_assignment.tsv")
    split_summary = (
        assignments.groupby(["reviewer7_group", "source_group", "population"], observed=True)
        .size()
        .rename("n_samples")
        .reset_index()
    )
    write_tsv(split_summary, outdir / "cohort_composition.tsv")

    paired_audit = paired.copy()
    plus_qv = paired_audit["selected_qv_plus"].replace(float("inf"), DEFAULT_QV_CAP).clip(upper=DEFAULT_QV_CAP).fillna(0.0)
    minus_qv = paired_audit["selected_qv_minus"].replace(float("inf"), DEFAULT_QV_CAP).clip(upper=DEFAULT_QV_CAP).fillna(0.0)
    paired_audit["delta_qv_default"] = plus_qv - minus_qv
    paired_audit["source_group"] = paired_audit["sample"].str.startswith(("C", "K")).map({True: "APGp1", False: "public"})
    paired_audit["ancestry_group"] = paired_audit["population"].eq("EAS").map({True: "EAS", False: "Non-EAS"})
    audit_rows = []
    for (source_group, ancestry_group), group in paired_audit.groupby(["source_group", "ancestry_group"], observed=True):
        delta = group["delta_qv_default"]
        audit_rows.append({
            "source_group": source_group,
            "ancestry_group": ancestry_group,
            "n_haplotypes": len(group),
            "n_samples": group["sample"].nunique(),
            "fraction_nonzero_delta_qv": float((delta != 0).mean()),
            "median_delta_qv": float(delta.median()),
            "mean_delta_qv": float(delta.mean()),
            "min_delta_qv": float(delta.min()),
            "max_delta_qv": float(delta.max()),
        })
    write_tsv(pd.DataFrame(audit_rows), outdir / "panel_metric_difference_audit.tsv")

    development_default = classify_cohort(
        panel_plus, panel_minus, paired, development,
        qv_cap=DEFAULT_QV_CAP,
        no_call_threshold=DEFAULT_NO_CALL_THRESHOLD,
        delta_qv_threshold=DEFAULT_DELTA_QV_THRESHOLD,
    )
    validation_default = classify_cohort(
        panel_plus, panel_minus, paired, validation,
        qv_cap=DEFAULT_QV_CAP,
        no_call_threshold=DEFAULT_NO_CALL_THRESHOLD,
        delta_qv_threshold=DEFAULT_DELTA_QV_THRESHOLD,
    )
    write_tsv(development_default, outdir / "development_default_classification.tsv")
    write_tsv(validation_default, outdir / "validation_default_classification.tsv")
    write_tsv(category_counts(development_default), outdir / "development_category_counts.tsv")
    write_tsv(category_counts(validation_default), outdir / "validation_category_counts.tsv")

    development_grid = build_threshold_grid(panel_plus, panel_minus, paired, development)
    validation_grid = build_threshold_grid(panel_plus, panel_minus, paired, validation)
    write_tsv(development_grid, outdir / "development_threshold_grid.tsv")
    write_tsv(validation_grid, outdir / "validation_threshold_grid.tsv")

    development_threshold_stability = threshold_stability(development_grid, development_default)
    validation_threshold_stability = threshold_stability(validation_grid, validation_default)
    write_tsv(development_threshold_stability, outdir / "development_threshold_stability.tsv")
    write_tsv(validation_threshold_stability, outdir / "validation_threshold_stability.tsv")

    development_bootstrap = bootstrap_cohort(
        panel_plus, panel_minus, paired, development, development_default,
        n_bootstrap=args.bootstrap, seed=args.seed,
    )
    validation_bootstrap = bootstrap_cohort(
        panel_plus, panel_minus, paired, validation, validation_default,
        n_bootstrap=args.bootstrap, seed=args.seed + 1,
    )

    def write_bootstrap(prefix: str, result) -> None:
        write_tsv(result.locus_summary, outdir / f"{prefix}_bootstrap_summary.tsv")
        write_tsv(result.default_category_frequencies, outdir / f"{prefix}_bootstrap_category_frequencies.tsv")
        write_tsv(result.joint_category_frequencies, outdir / f"{prefix}_joint_category_frequencies.tsv")

    write_bootstrap("development", development_bootstrap)
    write_bootstrap("validation", validation_bootstrap)

    development_robustness = (
        development_default[["locus", "category"]]
        .merge(development_threshold_stability, on="locus", validate="one_to_one")
        .merge(development_bootstrap.locus_summary, on="locus", validate="one_to_one")
        .merge(development_bootstrap.default_category_frequencies, on="locus", validate="one_to_one")
        .merge(development_bootstrap.joint_category_frequencies, on="locus", validate="one_to_one")
    )
    validation_robustness = (
        validation_default[["locus", "category"]]
        .merge(validation_threshold_stability, on="locus", validate="one_to_one")
        .merge(validation_bootstrap.locus_summary, on="locus", validate="one_to_one")
        .merge(validation_bootstrap.default_category_frequencies, on="locus", validate="one_to_one")
        .merge(validation_bootstrap.joint_category_frequencies, on="locus", validate="one_to_one")
    )
    write_tsv(development_robustness, outdir / "development_locus_robustness.tsv")
    write_tsv(validation_robustness, outdir / "validation_locus_robustness.tsv")

    development_stability_overall, development_stability_by_category = summarize_stability(
        development_robustness, "development"
    )
    validation_stability_overall, validation_stability_by_category = summarize_stability(
        validation_robustness, "validation"
    )
    write_tsv(
        pd.concat([development_stability_overall, validation_stability_overall], ignore_index=True),
        outdir / "stability_summary_overall.tsv",
    )
    write_tsv(
        pd.concat([development_stability_by_category, validation_stability_by_category], ignore_index=True),
        outdir / "stability_summary_by_category.tsv",
    )

    confusion, global_agreement, per_class = classification_agreement(development_default, validation_default)
    continuous_locus, correlations = continuous_validation_metrics(development_default, validation_default)
    grid_agreement = threshold_grid_agreement(development_grid, validation_grid)
    write_tsv(confusion, outdir / "validation_confusion_matrix.tsv")
    write_tsv(classification_transitions(confusion), outdir / "classification_transition_counts.tsv")
    write_tsv(global_agreement, outdir / "validation_global_agreement.tsv")
    write_tsv(per_class, outdir / "validation_per_class_metrics.tsv")
    write_tsv(continuous_locus, outdir / "development_validation_locus_metrics.tsv")
    write_tsv(correlations, outdir / "development_validation_correlations.tsv")
    write_tsv(grid_agreement, outdir / "threshold_grid_validation_agreement.tsv")

    summary = []
    for cohort_name, classification in [("development", development_default), ("validation", validation_default)]:
        counts = category_counts(classification)
        for row in counts.itertuples(index=False):
            summary.append({"section": "category_count", "cohort": cohort_name, "metric": row.category, "value": row.n_loci})
    for metric, value in global_agreement.iloc[0].items():
        summary.append({"section": "held_out_agreement", "cohort": "development_vs_validation", "metric": metric, "value": value})
    write_tsv(pd.DataFrame(summary), outdir / "analysis_summary.tsv")

    print("Development categories")
    print(category_counts(development_default).to_string(index=False))
    print("\nValidation categories")
    print(category_counts(validation_default).to_string(index=False))
    print("\nHeld-out agreement")
    print(global_agreement.to_string(index=False))
    print(f"\nResults written to {outdir}")


if __name__ == "__main__":
    main()
