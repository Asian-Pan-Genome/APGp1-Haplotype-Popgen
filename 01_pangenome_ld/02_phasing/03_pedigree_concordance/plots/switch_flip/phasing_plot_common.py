"""Shared plotting and paired statistics for per-individual phasing rates."""
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, ScalarFormatter
import numpy as np
from scipy.stats import t, wilcoxon

METHODS = ("assembly", "panel_scaffold", "plain")
LABELS = {"assembly": "Assembly", "panel_scaffold": "Panel scaffold", "plain": "Plain"}
COLORS = {"assembly": "#66C5CF", "panel_scaffold": "#DDA85C", "plain": "#9B9896"}
TRACKS = ("ALL", "IN_PANEL", "OUT_OF_PANEL")
TITLES = {"ALL": "All shared sites", "IN_PANEL": "In-panel", "OUT_OF_PANEL": "Out-of-panel"}

def options(parser):
    parser.add_argument("--methods", nargs="+", choices=METHODS, default=METHODS,
                        help="Methods to plot and pair (default: all three); use assembly panel_scaffold for two-method plots")
    parser.add_argument("--scope", "--scopes", dest="scopes", nargs="+", type=track_name, choices=TRACKS,
                        help="Select one or more scopes; omitted: plot all scopes present in the input")
    parser.add_argument("--mode", choices=("strict", "joint"), default="strict")
    parser.add_argument("-o", "--outdir", type=Path, default=Path("phasing_plots"))
    parser.add_argument("--errorbar", choices=("sd", "ci95"), default="sd",
                        help="Mean +/- sample SD (default) or t-based 95%% CI of the individual mean")
    parser.add_argument("--tests", choices=("holm", "raw", "none"), default="holm",
                        help="Paired two-sided Wilcoxon vs the first selected method in canonical order; Holm per figure")
    parser.add_argument("--min-chromosomes", type=int, default=22,
                        help="Minimum completed chromosomes per individual/method (default 22; use 1 for a chr22-only analysis)")
    parser.add_argument("--font-size", type=float, default=9)
    parser.add_argument("--width", type=float, default=None, help="Figure width in inches")
    parser.add_argument("--height", type=float, default=None, help="Figure height in inches")

def style(font_size):
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": font_size, "axes.labelsize": font_size + 1, "axes.titlesize": font_size + 1,
        "axes.linewidth": .85, "xtick.major.width": .8, "ytick.major.width": .8,
        "xtick.direction": "out", "ytick.direction": "out", "axes.grid": False,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "savefig.facecolor": "white", "figure.facecolor": "white",
    })

def read_tsv(path):
    with Path(path).open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError("Empty TSV: " + str(path))
        reader.fieldnames = [x.lstrip("#").strip() for x in reader.fieldnames]
        return list(reader)

def number(value):
    try:
        x = float(value)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None

def count(value, field):
    x = number(value)
    if x is None or x < 0 or not x.is_integer():
        raise ValueError("Invalid non-negative integer {}={}".format(field, value))
    return int(x)

def track_name(value):
    return str(value).strip().upper().replace("-", "_")

def select_scopes(requested, available):
    """Resolve input scopes without inferring OUT_OF_PANEL from ALL/IN_PANEL."""
    available = set(available)
    if requested is not None:
        selected = tuple(dict.fromkeys(requested))
        missing = [track for track in selected if track not in available]
        if missing:
            raise ValueError("Requested scope(s) not found in the input: " + ", ".join(missing) +
                             ". Available scopes: " + (", ".join(t for t in TRACKS if t in available) or "none"))
    else:
        selected = tuple(track for track in TRACKS if track in available)
    if not selected:
        raise ValueError("No supported scope found; expected ALL, IN_PANEL and/or OUT_OF_PANEL")
    return selected

def write_tsv(path, fields, rows):
    with Path(path).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

def prepare(records, definitions, minimum, tracks=TRACKS, methods=METHODS):
    """Match individuals across selected methods within each category."""
    if minimum < 1:
        raise ValueError("--min-chromosomes must be >=1")
    data, used, audit = {}, [], []
    for track in tracks:
        for panel, category, label in definitions:
            by_sample = {}
            for record in records:
                if record["method"] not in methods:
                    continue
                if (record["track"], record["panel"], record["category"]) != (track, panel, category):
                    continue
                sample = record["sample"]
                bucket = by_sample.setdefault(sample, {})
                method = record["method"]
                if method in bucket:
                    raise ValueError("Duplicate individual row: " + repr((track, category, sample, method)))
                bucket[method] = record
            paired = []
            sample_ids = []
            for sample, bucket in sorted(by_sample.items()):
                problem = None
                if set(bucket) != set(methods):
                    problem = "missing method(s): " + ",".join(m for m in methods if m not in bucket)
                elif any(bucket[m]["n_chromosomes"] < minimum for m in methods):
                    problem = "fewer than {} completed chromosomes".format(minimum)
                elif len({bucket[m]["n_chromosomes"] for m in methods}) != 1:
                    problem = "chromosome counts differ across methods"
                elif any(bucket[m]["denominator"] <= 0 for m in methods):
                    problem = "no evaluable variants/pairs in this category"
                elif len({bucket[m]["denominator"] for m in methods}) != 1:
                    problem = "denominators differ across methods"
                elif any(bucket[m]["rate"] is None or not 0 <= bucket[m]["rate"] <= 1 for m in methods):
                    problem = "missing/invalid rate"
                elif len({bucket[m].get("chromosomes", "") for m in methods}) != 1:
                    problem = "chromosome identities differ across methods"
                audit.append(dict(track=track, panel=panel, category=category, sample=sample,
                                  status="EXCLUDED" if problem else "INCLUDED", reason=problem or "paired complete cases"))
                if problem:
                    continue
                sample_ids.append(sample)
                paired.append([bucket[m]["rate"] * 100 for m in methods])
                for method in methods:
                    r = bucket[method]
                    used.append(dict(r, rate_fraction=r["rate"], rate_pct=r["rate"] * 100))
            data[(track, panel, category)] = dict(samples=sample_ids, values=np.asarray(paired, dtype=float).reshape((-1, len(methods))), label=label)
    return data, used, audit

def describe(values, errorbar):
    n = len(values)
    if not n:
        return dict(n=0, mean_pct="NA", sd_pct="NA", median_pct="NA", interval_low_raw_pct="NA",
                    interval_high_raw_pct="NA", interval_low_plot_pct="NA", interval_high_plot_pct="NA", clipped=False)
    mean = float(np.mean(values))
    sd = float(np.std(values, ddof=1)) if n > 1 else 0.0
    half = sd if errorbar == "sd" else (float(t.ppf(.975, n - 1)) * sd / math.sqrt(n) if n > 1 else 0.0)
    low, high = mean - half, mean + half
    return dict(n=n, mean_pct=mean, sd_pct=sd if n > 1 else "NA", median_pct=float(np.median(values)),
                interval_low_raw_pct=low, interval_high_raw_pct=high,
                interval_low_plot_pct=max(0., low), interval_high_plot_pct=min(100., high),
                clipped=low < 0 or high > 100)

def statistics(data, definitions, args):
    summaries, tests = [], []
    summary_map = {}
    for track in args.scopes:
        for panel, category, label in definitions:
            block = data[(track, panel, category)]
            matrix = block["values"]
            for j, method in enumerate(args.methods):
                row = dict(track=track, reference_mode=args.mode, panel=panel, category=category, method=method,
                           errorbar=args.errorbar, **describe(matrix[:, j], args.errorbar))
                summaries.append(row)
                summary_map[(track, panel, category, method)] = row
            if args.tests == "none":
                continue
            for j, method in enumerate(args.methods[1:], 1):
                # Percent-point differences rounded at 12 decimal places to avoid
                # artificial rank differences from binary subtraction roundoff.
                differences = np.round(matrix[:, j] - matrix[:, 0], 12)
                n = len(differences)
                nonzero = int(np.count_nonzero(differences))
                if n < 2:
                    statistic, p = "NA", None
                elif not nonzero:
                    statistic, p = 0.0, 1.0
                else:
                    result = wilcoxon(differences, zero_method="wilcox", alternative="two-sided", method="auto")
                    statistic, p = float(result.statistic), float(result.pvalue)
                tests.append(dict(track=track, reference_mode=args.mode, panel=panel, category=category,
                                  reference_method=args.methods[0], method=method, n_paired=n, n_nonzero=nonzero,
                                  statistic=statistic, p_raw=p, p_adjusted=p,
                                  adjustment="Holm within this track/figure" if args.tests == "holm" else "none",
                                  test="two-sided paired Wilcoxon signed-rank"))
    if args.tests == "holm":
        for track in args.scopes:
            indices = [i for i, row in enumerate(tests) if row["track"] == track and row["p_raw"] is not None]
            ordered = sorted(indices, key=lambda i: tests[i]["p_raw"])
            previous = 0.
            for rank, i in enumerate(ordered):
                previous = max(previous, min(1., (len(ordered) - rank) * tests[i]["p_raw"]))
                tests[i]["p_adjusted"] = previous
    return summaries, tests, summary_map

def p_label(p, adjusted):
    symbol = r"P_{\mathrm{Holm}}" if adjusted else "P"
    if p is None:
        return r"$" + symbol + r"=\mathrm{NA}$"
    if p <= 0:
        return r"$" + symbol + r"<10^{-300}$"
    if p < .001:
        exponent = int(math.floor(math.log10(p)))
        mantissa = p / 10 ** exponent
        if round(mantissa, 1) >= 10:
            mantissa /= 10
            exponent += 1
        return r"$" + symbol + "=" + "{:.1f}".format(mantissa) + r"\times10^{" + str(exponent) + r"}$"
    return r"$" + symbol + "=" + "{:.3g}".format(p) + "$"

def draw_panel(ax, track, definitions, data, summary_map, tests, args, ylabel):
    centers = np.arange(len(definitions), dtype=float) * 1.3
    offsets = (np.arange(len(args.methods), dtype=float) - (len(args.methods) - 1) / 2) * .25
    visible = [summary_map[(track, panel, cat, m)] for panel, cat, _ in definitions for m in args.methods]
    top = max([r["interval_high_plot_pct"] for r in visible if r["n"]] or [0.])
    scale = max(top, .01)
    text_tops = []
    labels = []
    for center, (panel, category, label) in zip(centers, definitions):
        n = len(data[(track, panel, category)]["samples"])
        labels.append(label + "\n" + r"$n=" + str(n) + "$")
        local_top = 0.
        for j, method in enumerate(args.methods):
            row = summary_map[(track, panel, category, method)]
            if not row["n"]:
                continue
            mean = row["mean_pct"]
            lower, upper = row["interval_low_plot_pct"], row["interval_high_plot_pct"]
            local_top = max(local_top, upper)
            ax.errorbar(center + offsets[j], mean,
                        yerr=np.array([[max(0., mean - lower)], [max(0., upper - mean)]]),
                        fmt="o", markersize=4.3, color=COLORS[method],
                        elinewidth=1.15, capsize=3.5, capthick=1.15, zorder=3)
        if not n:
            ax.text(center, scale * .06, "NA", ha="center", va="bottom", fontsize=args.font_size - 1, color="0.45")
        comparisons = [r for r in tests if (r["track"], r["panel"], r["category"]) == (track, panel, category) and r["p_raw"] is not None]
        for k, row in enumerate(comparisons):
            j = args.methods.index(row["method"])
            y = local_top + scale * (.11 + .25 * k)
            height = scale * .035
            x0, x1 = center + offsets[0], center + offsets[j]
            ax.plot([x0, x0, x1, x1], [y, y + height, y + height, y], color="black", lw=.8, clip_on=False)
            ax.text((x0 + x1) / 2, y + height + scale * .022,
                    p_label(row["p_adjusted"], args.tests == "holm"),
                    ha="center", va="bottom", fontsize=args.font_size - 1.1)
            text_tops.append(y + height + scale * .13)
        # Grouping bracket below the x-axis, following the reference panel.
        if len(args.methods) > 1:
            ax.plot([center + offsets[0], center + offsets[0], center + offsets[-1], center + offsets[-1]],
                    [-.014, -.045, -.045, -.014], transform=ax.get_xaxis_transform(),
                    color="black", lw=.8, clip_on=False)
    ax.set_xlim(centers[0] - .65, centers[-1] + .65)
    ax.set_ylim(0, max(scale * 1.12, max(text_tops or [0.]) + scale * .03))
    ax.set_xticks(centers)
    ax.set_xticklabels(labels)
    ax.tick_params(axis="x", length=0, pad=12)
    ax.tick_params(axis="y", length=3.5, pad=3)
    ax.set_ylabel(ylabel)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=3))
    formatter = ScalarFormatter(useOffset=False, useMathText=True)
    formatter.set_powerlimits((-3, 4))
    ax.yaxis.set_major_formatter(formatter)

def render(kind, panels, definitions, data, used, audit, args):
    style(args.font_size)
    args.outdir.mkdir(parents=True, exist_ok=True)
    summaries, tests, summary_map = statistics(data, definitions, args)
    total_paired = sum(len(v["samples"]) for v in data.values())
    if not total_paired:
        write_tsv(args.outdir / (kind + "." + args.mode + ".sample_audit.tsv"),
                  ["track", "panel", "category", "sample", "status", "reason"], audit)
        raise ValueError("No paired evaluable individuals after filtering. Check sample_audit.tsv; for a subset of chromosomes use --min-chromosomes 1.")
    default_size = (4.3, 4.5) if len(panels) == 1 else (5.5, 7.0)
    for track in args.scopes:
        if not any(len(data[(track, p, c)]["samples"]) for p, c, label in definitions):
            print("No paired data for " + track + "; figure skipped")
            continue
        fig, axes = plt.subplots(len(panels), 1, figsize=(args.width or default_size[0], args.height or default_size[1]), squeeze=False)
        if len(panels) == 1:
            fig.subplots_adjust(left=.20, right=.98, bottom=.22, top=.76)
        else:
            fig.subplots_adjust(left=.17, right=.98, bottom=.14, top=.84, hspace=.68)
        fig.suptitle(TITLES[track], fontsize=args.font_size + 2, y=.985)
        handles = [Line2D([], [], color=COLORS[m], marker="o", linestyle="none", markersize=5, label=LABELS[m]) for m in args.methods]
        legend = fig.legend(handles=handles, title="Phasing method", ncol=len(args.methods), loc="upper center", bbox_to_anchor=(.58, .93 if len(panels) == 1 else .945),
                            frameon=False, handlelength=.9, handletextpad=.4, columnspacing=1.1,
                            fontsize=args.font_size - 1, title_fontsize=args.font_size)
        legend.get_title().set_fontweight("bold")
        for i, (panel_key, ylabel) in enumerate(panels):
            selected = [d for d in definitions if d[0] == panel_key]
            draw_panel(axes[i, 0], track, selected, data, summary_map, tests, args, ylabel)
            if len(panels) > 1:
                axes[i, 0].text(-.16, 1.03, chr(ord("a") + i), transform=axes[i, 0].transAxes,
                                fontsize=args.font_size + 2, fontweight="bold", ha="left", va="bottom")
        interval = "Mean ± SD" if args.errorbar == "sd" else "Mean and 95% CI"
        test_note = "; paired Wilcoxon, Holm-adjusted" if args.tests == "holm" else ("; paired Wilcoxon, raw P" if args.tests == "raw" else "")
        if len(args.methods) < 2:
            test_note = ""
        clipped = any(r["clipped"] for r in summaries if r["track"] == track)
        note = interval + test_note + "."
        if clipped:
            note += "\nWhiskers truncated at 0–100% where necessary."
        fig.text(.02, .025, note, fontsize=args.font_size - 2, ha="left", va="bottom")
        prefix = args.outdir / (kind + "." + args.mode + "." + track)
        for extension in ("pdf", "svg", "png"):
            fig.savefig(str(prefix) + "." + extension, dpi=300)
        plt.close(fig)
        print("Saved " + str(prefix) + ".{pdf,svg,png}")
    prefix = args.outdir / (kind + "." + args.mode)
    write_tsv(str(prefix) + ".plot_summary.tsv",
              ["track", "reference_mode", "panel", "category", "method", "n", "mean_pct", "sd_pct", "median_pct", "errorbar",
               "interval_low_raw_pct", "interval_high_raw_pct", "interval_low_plot_pct", "interval_high_plot_pct", "clipped"], summaries)
    write_tsv(str(prefix) + ".paired_tests.tsv",
              ["track", "reference_mode", "panel", "category", "reference_method", "method", "n_paired", "n_nonzero", "statistic", "p_raw", "p_adjusted", "adjustment", "test"],
              [{k: ("NA" if v is None else v) for k, v in r.items()} for r in tests])
    write_tsv(str(prefix) + ".individuals_used.tsv",
              ["track", "reference_mode", "panel", "category", "sample", "method", "numerator", "denominator", "rate_fraction", "rate_pct", "n_chromosomes", "chromosomes"], used)
    write_tsv(str(prefix) + ".sample_audit.tsv", ["track", "panel", "category", "sample", "status", "reason"], audit)
