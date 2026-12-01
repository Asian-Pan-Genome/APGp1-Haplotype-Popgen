#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from reviewer6_core import (
    DEFAULT_QV_CAP,
    Reviewer6Error,
    assign_driver,
    bootstrap_effects,
    comparison_summary,
    discover_eval_runs,
    make_pair_effect,
    panel_summary,
    point_effect_summary,
    read_eval_run,
    read_heldout_metadata,
    read_locus_list,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Reviewer 6 controlled-panel Locityper analysis"
    )
    parser.add_argument("--eval-dir", required=True)
    parser.add_argument("--heldout-metadata", required=True)
    parser.add_argument(
        "--panel-responsive-loci",
        default=None,
        help=(
            "Optional Panel-responsive locus list. Without it, report effects for all loci "
            "and use the full-cohort classification in step 07 to restrict attribution."
        ),
    )
    parser.add_argument("--qv-cap", type=float, default=DEFAULT_QV_CAP)
    parser.add_argument("--bootstrap", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--expected-replicates", type=int, default=3)
    parser.add_argument("--outdir", required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    metadata = read_heldout_metadata(args.heldout_metadata)
    ancestry_map = dict(zip(metadata["sample"], metadata["ancestry"]))
    runs = discover_eval_runs(args.eval_dir)
    replicates = sorted({run.replicate for run in runs})

    frames: list[pd.DataFrame] = []
    qc_rows: list[dict[str, object]] = []
    for run in runs:
        frame, qc = read_eval_run(run, ancestry_map, args.qv_cap)
        frames.append(frame)
        qc_rows.append(qc)
    long_df = pd.concat(frames, ignore_index=True)

    pd.DataFrame(qc_rows).sort_values(["replicate", "panel"]).to_csv(
        outdir / "eval_qc.tsv", sep="\t", index=False
    )
    panel_summary(long_df).to_csv(
        outdir / "panel_summary.tsv", sep="\t", index=False
    )

    # Balanced panel-size series.
    size_early, audit1 = make_pair_effect(long_df, "BAL40", "BAL100")
    size_late, audit2 = make_pair_effect(long_df, "BAL100", "BAL160")
    size_total, audit3 = make_pair_effect(long_df, "BAL40", "BAL160")

    # Fixed-n=100 ancestry-composition contrast. Positive is always defined as
    # ancestry matching: EAS80-EAS20 for EAS test genomes, EAS20-EAS80 for
    # non-EAS test genomes.
    ancestry_total, audit4 = make_pair_effect(
        long_df, "EAS20", "EAS80", reverse_non_eas=True
    )

    pd.DataFrame([audit1, audit2, audit3, audit4]).to_csv(
        outdir / "pairing_audit.tsv", sep="\t", index=False
    )
    pd.concat(
        [
            comparison_summary(size_early, "BAL40->BAL100"),
            comparison_summary(size_late, "BAL100->BAL160"),
            comparison_summary(size_total, "BAL40->BAL160"),
            comparison_summary(
                ancestry_total, "ancestry-matched EAS20<->EAS80"
            ),
        ],
        ignore_index=True,
    ).to_csv(outdir / "comparison_summary.tsv", sep="\t", index=False)

    point = point_effect_summary(size_total, ancestry_total)
    bootstrap = bootstrap_effects(
        size_total,
        ancestry_total,
        n_bootstrap=args.bootstrap,
        seed=args.seed,
    )
    effects = assign_driver(
        point.merge(bootstrap, on="locus", how="left", validate="one_to_one")
    )

    responsive = read_locus_list(args.panel_responsive_loci)
    if responsive is None:
        effects["in_panel_responsive_list"] = pd.NA
        effects["attribution_scope"] = "all_loci; responsive_list_not_supplied"
        target = effects.copy()
    else:
        effects["in_panel_responsive_list"] = effects["locus"].isin(responsive)
        effects["attribution_scope"] = "provided_panel_responsive_loci"
        missing = sorted(responsive - set(effects["locus"]))
        if missing:
            raise Reviewer6Error(
                "Panel-responsive locus list contains loci absent from controlled "
                f"benchmark: {missing[:10]}"
            )
        target = effects.loc[effects["in_panel_responsive_list"]].copy()

    effects.to_csv(outdir / "locus_effects_all.tsv", sep="\t", index=False)
    target.to_csv(outdir / "locus_driver_attribution.tsv", sep="\t", index=False)

    counts = (
        target["driver"]
        .value_counts()
        .reindex(
            ["Panel-size effect", "Ancestry effect", "Both", "Unresolved"],
            fill_value=0,
        )
        .rename_axis("driver")
        .reset_index(name="n_loci")
    )
    counts["fraction"] = counts["n_loci"] / len(target) if len(target) else float("nan")
    counts.to_csv(outdir / "driver_counts.tsv", sep="\t", index=False)

    analysis_metadata = {
        "observed_replicates": replicates,
        "n_observed_replicates": len(replicates),
        "expected_replicates": args.expected_replicates,
        "complete_expected_replicates": len(replicates) == args.expected_replicates,
        "qv_cap": args.qv_cap,
        "bootstrap": args.bootstrap,
        "bootstrap_unit": (
            "held-out individual within EAS/non-EAS; replicate cluster resampled "
            "when more than one donor-panel replicate is available"
        ),
        "historical_no_call_definition": (
            "missing qv after removing genotype='*' and query_type='gt' rows"
        ),
        "size_effect": (
            "equal-weight mean of EAS and non-EAS median paired QV gain, BAL160-BAL40"
        ),
        "ancestry_effect": (
            "equal-weight mean of EAS [EAS80-EAS20] and non-EAS [EAS20-EAS80] "
            "median paired QV gain"
        ),
        "driver_rule": "95% bootstrap CI lower bound >0; genotyping QV only",
        "availability_role": (
            "mechanistic support only; does not determine driver class"
        ),
        "attribution_loci": len(target),
    }
    (outdir / "analysis_metadata.json").write_text(
        json.dumps(analysis_metadata, indent=2) + "\n"
    )

    summary = [
        "# Reviewer 6 controlled-panel Locityper analysis",
        "",
        f"Observed panel-subsampling replicates: **{len(replicates)}** "
        f"({', '.join(map(str, replicates))}); planned final design: "
        f"**{args.expected_replicates}**.",
        "",
    ]
    if len(replicates) < args.expected_replicates:
        summary.append(
            "The current driver labels are therefore **provisional** until all "
            "planned donor-panel replicates are present."
        )
    else:
        summary.append("All planned donor-panel replicates are present.")
    summary += [
        "",
        "## Driver counts",
        "",
        counts.to_markdown(index=False),
        "",
        "## Frozen definitions",
        "",
        "- Historical filtering removes `genotype == '*'` and `query_type == 'gt'`; missing QV among retained haplotype rows is the historical no-call.",
        f"- QV is capped at {args.qv_cap:g}; missing retained-haplotype QV contributes 0 to paired QV effects, matching the historical Delta-QV convention.",
        "- Panel-size effect: BAL40 -> BAL160 with 50:50 ancestry composition fixed.",
        "- Ancestry-matching effect: EAS80-EAS20 for EAS held-out genomes and EAS20-EAS80 for non-EAS held-out genomes, equally weighted.",
        "- A positive effect is supported when its individual/replicate-aware bootstrap 95% CI is entirely >0.",
        "- Driver attribution is based on genotyping QV; availability is used only as mechanistic support.",
    ]
    if responsive is None:
        summary += [
            "",
            "## Important limitation",
            "",
            "These counts cover all controlled-benchmark loci. Use step 07 with the revised full-cohort classification to report attribution only among Panel-responsive loci.",
        ]
    (outdir / "RESULTS_SUMMARY.md").write_text("\n".join(summary) + "\n")


if __name__ == "__main__":
    main()
