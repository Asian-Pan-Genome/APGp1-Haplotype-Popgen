#!/usr/bin/env python3

import matplotlib
matplotlib.use("Agg")  # silent/non-interactive backend

import argparse
import math

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from scipy.stats import spearmanr, norm


# Keep PDF text editable in Illustrator
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42


def spearman_ci_fisher(rho, n, confidence=0.95):
    """
    Approximate confidence interval for Spearman's rho
    using Fisher's z transformation.
    """
    if n <= 3 or not np.isfinite(rho):
        return np.nan, np.nan

    eps = 1e-12
    rho = min(max(rho, -1 + eps), 1 - eps)

    z = np.arctanh(rho)
    se = 1.0 / math.sqrt(n - 3)
    zcrit = norm.ppf(0.5 + confidence / 2.0)

    lo = np.tanh(z - zcrit * se)
    hi = np.tanh(z + zcrit * se)

    return lo, hi


def format_pvalue(p):
    if not np.isfinite(p):
        return "NA"
    if p == 0 or p < 1e-300:
        return "< 1e-300"
    if p < 0.001:
        return f"= {p:.2e}"
    return f"= {p:.3g}"


def plot_hexbin(df, xcol, ycol, outprefix, dpi=600, gridsize=70):
    d = df[[xcol, ycol]].copy()

    # Convert to numeric and remove invalid values
    d[xcol] = pd.to_numeric(d[xcol], errors="coerce")
    d[ycol] = pd.to_numeric(d[ycol], errors="coerce")
    d = d.dropna()

    # Both axes are logarithmic, so values must be > 0
    d = d[(d[xcol] > 0) & (d[ycol] > 0)]

    if len(d) < 4:
        raise ValueError(
            f"{xcol}: fewer than 4 valid observations after filtering."
        )

    x = d[xcol].to_numpy()
    y = d[ycol].to_numpy()

    # Spearman correlation
    rho, pvalue = spearmanr(x, y)
    ci_low, ci_high = spearman_ci_fisher(
        rho,
        len(d),
        confidence=0.95
    )

    fig, ax = plt.subplots(figsize=(6, 5))

    # Hexbin density plot
    hb = ax.hexbin(
        x,
        y,
        gridsize=gridsize,
        xscale="log",
        yscale="log",
        mincnt=1,
        norm=LogNorm(),
        linewidths=0,
        rasterized=True
    )

    # Color bar: number of observations per hexagon
    cbar = fig.colorbar(
        hb,
        ax=ax,
        pad=0.02
    )
    cbar.set_label(
        "Number of bubbles",
        fontsize=11
    )
    cbar.ax.tick_params(
        labelsize=9,
        direction="out"
    )

    ax.set_xlabel(
        xcol,
        fontsize=12
    )
    ax.set_ylabel(
        "Number of decomposed variants",
        fontsize=12
    )

    ax.tick_params(
        axis="both",
        which="both",
        direction="out",
        labelsize=10
    )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    annotation = (
        f"Spearman rho = {rho:.3f}\n"
        f"95% CI = [{ci_low:.3f}, {ci_high:.3f}]\n"
        f"P {format_pvalue(pvalue)}\n"
        f"N = {len(d):,}"
    )

    ax.text(
        0.03,
        0.97,
        annotation,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=8.5
    )

    plt.tight_layout()

    pdf = f"{outprefix}.{xcol}.vs.repeat_count.hexbin.pdf"
    png = f"{outprefix}.{xcol}.vs.repeat_count.hexbin.png"

    fig.savefig(
        pdf,
        bbox_inches="tight"
    )
    fig.savefig(
        png,
        dpi=dpi,
        bbox_inches="tight"
    )

    plt.close(fig)

    return {
        "X": xcol,
        "Y": ycol,
        "N": len(d),
        "Spearman_rho": rho,
        "CI95_low": ci_low,
        "CI95_high": ci_high,
        "P_value": pvalue,
        "X_min": np.min(x),
        "X_max": np.max(x),
        "Y_min": np.min(y),
        "Y_max": np.max(y),
        "PDF": pdf,
        "PNG": png,
    }


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Draw log-log hexbin density plots for REF_LEN, ALT_LEN_MAX "
            "and MAX_ALLELE_LEN versus repeat_count, with Spearman "
            "correlation and 95% CI."
        )
    )

    parser.add_argument(
        "-i", "--input",
        required=True,
        help="Input whitespace/tab-delimited TSV file"
    )

    parser.add_argument(
        "-o", "--outprefix",
        default="repeat_decompose",
        help="Output prefix [default: repeat_decompose]"
    )

    parser.add_argument(
        "--dpi",
        type=int,
        default=600,
        help="PNG resolution [default: 600]"
    )

    parser.add_argument(
        "--gridsize",
        type=int,
        default=70,
        help="Hexbin grid size [default: 70]"
    )

    args = parser.parse_args()

    df = pd.read_csv(
        args.input,
        sep=r"\s+",
        engine="python"
    )

    required = [
        "REF_LEN",
        "ALT_LEN_MAX",
        "MAX_ALLELE_LEN",
        "repeat_count"
    ]

    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(
            "Missing required columns: " + ", ".join(missing)
        )

    results = []

    for xcol in [
        "REF_LEN",
        "ALT_LEN_MAX",
        "MAX_ALLELE_LEN"
    ]:
        results.append(
            plot_hexbin(
                df=df,
                xcol=xcol,
                ycol="repeat_count",
                outprefix=args.outprefix,
                dpi=args.dpi,
                gridsize=args.gridsize
            )
        )

    stats_out = f"{args.outprefix}.spearman_stats.tsv"

    pd.DataFrame(results).to_csv(
        stats_out,
        sep="\t",
        index=False
    )

    # No plt.show() and no verbose stdout output.


if __name__ == "__main__":
    main()
