#!/usr/bin/env python3
"""Summarize the three-replicate Reviewer 6 haplotype-availability benchmark."""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import PercentFormatter
from scipy.stats import spearmanr

PANELS = ["BAL40", "BAL100", "BAL160", "EAS20", "EAS80"]
TARGETS = ["PANEL_ALL", "HELDOUT_EAS", "HELDOUT_NON_EAS"]
QV_BINS = [">45", "40-45", "35-40", "30-35", "25-30", "20-25", "<20"]


def read_tsv(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(path)
    return pd.read_csv(path, sep="\t", low_memory=False)


def check_input(qv: pd.DataFrame, overall: pd.DataFrame, panel_qc: pd.DataFrame,
                failed: pd.DataFrame) -> None:
    if sorted(overall["replicate"].unique().tolist()) != [1, 2, 3]:
        raise ValueError("Expected donor-panel replicates 1, 2 and 3")
    observed = set(map(tuple, overall[["panel", "replicate", "target_group"]].to_numpy()))
    expected = {(p, r, t) for p in PANELS for r in (1, 2, 3) for t in TARGETS}
    if observed != expected:
        raise ValueError(f"Missing/extra panel combinations: missing={expected-observed}; extra={observed-expected}")
    if not failed.empty:
        raise ValueError(f"failed_loci.tsv contains {len(failed)} failed loci")
    if (pd.to_numeric(panel_qc["heldout_overlap_n"], errors="coerce").fillna(0) != 0).any():
        raise ValueError("Held-out donor leakage detected")
    sums = qv.groupby(["panel", "replicate", "target_group"], observed=True)["frac_haplotypes"].sum()
    if not np.allclose(sums.to_numpy(), 1.0, atol=1e-10):
        raise ValueError("QV-bin fractions do not sum to one")


def summarize_qv(qv: pd.DataFrame) -> pd.DataFrame:
    return (qv.groupby(["panel", "target_group", "qv_bin"], observed=True)
            .agg(n_replicates=("replicate", "nunique"),
                 mean_fraction=("frac_haplotypes", "mean"),
                 sd_fraction=("frac_haplotypes", "std"),
                 min_fraction=("frac_haplotypes", "min"),
                 max_fraction=("frac_haplotypes", "max"))
            .reset_index())


def summarize_overall(df: pd.DataFrame) -> pd.DataFrame:
    metrics = ["availability_rate", "mean_divergence", "median_divergence", "mean_qv",
               "median_qv", "exact_match_fraction", "qv_ge_45_fraction"]
    rows = []
    for (panel, target), x in df.groupby(["panel", "target_group"], observed=True):
        row = {"panel": panel, "target_group": target, "n_replicates": x["replicate"].nunique()}
        for metric in metrics:
            row[f"{metric}_mean"] = x[metric].mean()
            row[f"{metric}_sd"] = x[metric].std(ddof=1)
        rows.append(row)
    return pd.DataFrame(rows)


def paired_effect(overall: pd.DataFrame, a: str, b: str, target: str,
                  reverse_non_eas: bool = False) -> pd.DataFrame:
    left = overall[(overall.panel == a) & (overall.target_group == target)].set_index("replicate")
    right = overall[(overall.panel == b) & (overall.target_group == target)].set_index("replicate")
    reps = left.index.intersection(right.index)
    orient = -1.0 if reverse_non_eas and target == "HELDOUT_NON_EAS" else 1.0
    return pd.DataFrame({
        "replicate": reps,
        "median_divergence_improvement": (left.loc[reps, "median_divergence"].to_numpy() - right.loc[reps, "median_divergence"].to_numpy()) * orient,
        "median_qv_change": (right.loc[reps, "median_qv"].to_numpy() - left.loc[reps, "median_qv"].to_numpy()) * orient,
        "qv_ge_45_change_pp": (right.loc[reps, "qv_ge_45_fraction"].to_numpy() - left.loc[reps, "qv_ge_45_fraction"].to_numpy()) * 100 * orient,
        "exact_match_change_pp": (right.loc[reps, "exact_match_fraction"].to_numpy() - left.loc[reps, "exact_match_fraction"].to_numpy()) * 100 * orient,
    })


def summarize_effects(overall: pd.DataFrame) -> pd.DataFrame:
    specs = [
        ("BAL40->BAL100", "Panel size", "BAL40", "BAL100", False),
        ("BAL100->BAL160", "Panel size", "BAL100", "BAL160", False),
        ("BAL40->BAL160", "Panel size", "BAL40", "BAL160", False),
        ("EAS20->BAL100", "Ancestry matching", "EAS20", "BAL100", True),
        ("BAL100->EAS80", "Ancestry matching", "BAL100", "EAS80", True),
        ("EAS20<->EAS80", "Ancestry matching", "EAS20", "EAS80", True),
    ]
    rows = []
    for label, kind, a, b, reverse in specs:
        for target in ("HELDOUT_EAS", "HELDOUT_NON_EAS"):
            x = paired_effect(overall, a, b, target, reverse)
            row = {"comparison": label, "effect_type": kind, "target_group": target,
                   "n_replicates": x["replicate"].nunique()}
            for col in ("median_divergence_improvement", "median_qv_change",
                        "qv_ge_45_change_pp", "exact_match_change_pp"):
                row[f"{col}_mean"] = x[col].mean()
                row[f"{col}_sd"] = x[col].std(ddof=1)
            rows.append(row)
    return pd.DataFrame(rows)


def locus_effect(by_locus: pd.DataFrame, a: str, b: str, target: str,
                 reverse_non_eas: bool = False) -> pd.DataFrame:
    cols = ["replicate", "locus", "median_divergence"]
    x = by_locus[(by_locus.panel == a) & (by_locus.target_group == target)][cols].rename(columns={"median_divergence": "a"})
    y = by_locus[(by_locus.panel == b) & (by_locus.target_group == target)][cols].rename(columns={"median_divergence": "b"})
    z = x.merge(y, on=["replicate", "locus"], validate="one_to_one")
    orient = -1.0 if reverse_non_eas and target == "HELDOUT_NON_EAS" else 1.0
    z["effect"] = (z["a"] - z["b"]) * orient
    return z


def replicate_correlations(by_locus: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for name, a, b, reverse in (("panel_size", "BAL40", "BAL160", False),
                                ("ancestry_matching", "EAS20", "EAS80", True)):
        for target in ("HELDOUT_EAS", "HELDOUT_NON_EAS"):
            p = locus_effect(by_locus, a, b, target, reverse).pivot(index="locus", columns="replicate", values="effect")
            for r1, r2 in ((1, 2), (1, 3), (2, 3)):
                s = p[[r1, r2]].dropna()
                rho, pval = spearmanr(s[r1], s[r2])
                rows.append({"effect": name, "target_group": target, "replicate_1": r1,
                             "replicate_2": r2, "n_loci": len(s), "spearman_rho": rho,
                             "p_value": pval})
    return pd.DataFrame(rows)


def direction_summary(by_locus: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for name, a, b, reverse in (("panel_size", "BAL40", "BAL160", False),
                                ("ancestry_matching", "EAS20", "EAS80", True)):
        for target in ("HELDOUT_EAS", "HELDOUT_NON_EAS"):
            p = locus_effect(by_locus, a, b, target, reverse).pivot(index="locus", columns="replicate", values="effect")
            rows.append({"effect": name, "target_group": target, "n_loci": len(p),
                         "positive_all_3": int((p > 0).all(axis=1).sum()),
                         "nonnegative_all_3": int((p >= 0).all(axis=1).sum()),
                         "positive_any": int((p > 0).any(axis=1).sum()),
                         "fraction_positive_all_3": float((p > 0).all(axis=1).mean()),
                         "fraction_nonnegative_all_3": float((p >= 0).all(axis=1).mean())})
    return pd.DataFrame(rows)


def plot_qv(qv: pd.DataFrame, output: Path) -> None:
    plt.rcParams["svg.fonttype"] = "none"
    fig, axes = plt.subplots(2, 3, figsize=(15, 8), sharey=True)
    rows = [("Panel-size effect", ["BAL40", "BAL100", "BAL160"]),
            ("Ancestry effect", ["EAS20", "BAL100", "EAS80"])]
    titles = {"PANEL_ALL": "Panel all", "HELDOUT_EAS": "Held-out EAS",
              "HELDOUT_NON_EAS": "Held-out non-EAS"}
    for i, (row_label, panels) in enumerate(rows):
        for j, target in enumerate(TARGETS):
            ax = axes[i, j]
            s = qv[(qv.panel.isin(panels)) & (qv.target_group == target)].copy()
            for qv_bin in QV_BINS:
                b = s[s.qv_bin == qv_bin]
                means = [b.loc[b.panel == p, "frac_haplotypes"].mean() for p in panels]
                sds = [b.loc[b.panel == p, "frac_haplotypes"].std(ddof=1) for p in panels]
                ax.errorbar(range(3), means, yerr=sds, marker="o", linewidth=1.5,
                            capsize=2, label=qv_bin)
            ax.set_xticks(range(3), panels)
            ax.set_title(titles[target])
            ax.set_xlabel("Sub-panel")
            if j == 0:
                ax.set_ylabel(f"{row_label}\nFraction of target haplotypes")
            ax.yaxis.set_major_formatter(PercentFormatter(1.0))
            ax.set_ylim(0, 0.42)
            ax.grid(axis="y", alpha=0.2)
            ax.spines[["top", "right"]].set_visible(False)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, title="Availability QV", loc="center right", frameon=False)
    fig.tight_layout(rect=(0, 0, 0.91, 1))
    fig.savefig(output, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-dir", required=True, type=Path)
    ap.add_argument("--outdir", required=True, type=Path)
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    qv = read_tsv(args.input_dir / "haplotype_availability.qv_bins.tsv")
    overall = read_tsv(args.input_dir / "haplotype_availability.overall.tsv")
    by_locus = read_tsv(args.input_dir / "haplotype_availability.by_locus.tsv")
    panel_qc = read_tsv(args.input_dir / "panel_qc.tsv")
    heldout_qc = read_tsv(args.input_dir / "heldout_qc.tsv")
    failed = read_tsv(args.input_dir / "failed_loci.tsv")
    check_input(qv, overall, panel_qc, failed)

    summarize_qv(qv).to_csv(args.outdir / "availability_qv_fraction_summary.tsv", sep="\t", index=False)
    summarize_overall(overall).to_csv(args.outdir / "availability_overall_summary.tsv", sep="\t", index=False)
    summarize_effects(overall).to_csv(args.outdir / "availability_effect_summary.tsv", sep="\t", index=False)
    replicate_correlations(by_locus).to_csv(args.outdir / "availability_locus_replicate_correlations.tsv", sep="\t", index=False)
    direction_summary(by_locus).to_csv(args.outdir / "availability_locus_direction_summary.tsv", sep="\t", index=False)
    panel_qc.to_csv(args.outdir / "availability_panel_qc.tsv", sep="\t", index=False)
    heldout_qc.to_csv(args.outdir / "availability_heldout_qc.tsv", sep="\t", index=False)
    failed.to_csv(args.outdir / "availability_failed_loci.tsv", sep="\t", index=False)
    plot_qv(qv, args.outdir / "haplotype_availability_qv_fraction.svg")


if __name__ == "__main__":
    main()
