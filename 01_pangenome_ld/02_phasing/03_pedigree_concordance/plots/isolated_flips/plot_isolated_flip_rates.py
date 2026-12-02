#!/usr/bin/env python3
"""Plot per-individual isolated-flip rates by marker set and variant class."""
import argparse
import csv
import json
import sys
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
TRACKS = ("IN_PANEL", "ALL")
TITLES = {"IN_PANEL": "In-panel", "ALL": "All shared sites", "OUT_OF_PANEL": "Out-of-1KGP"}

def options(parser):
    parser.add_argument("--methods", nargs="+", choices=METHODS, default=list(METHODS),
                        help="Choose 2 or 3 methods, with assembly first; e.g. assembly panel_scaffold")
    parser.add_argument("--mode", choices=("strict", "joint"), default="strict")
    parser.add_argument("-o", "--outdir", type=Path, default=Path("phasing_plots"))
    parser.add_argument("--errorbar", choices=("sd", "ci95"), default="sd",
                        help="Mean +/- sample SD (default) or t-based 95%% CI of the individual mean")
    parser.add_argument("--tests", choices=("holm", "raw", "none"), default="holm",
                        help="Paired two-sided Wilcoxon: each statistical method vs assembly; Holm per figure")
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

def write_tsv(path, fields, rows):
    with Path(path).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

def prepare(records, definitions, minimum, methods=METHODS, tracks=TRACKS):
    """Match individuals across selected methods within each category."""
    if minimum < 1:
        raise ValueError("--min-chromosomes must be >=1")
    data, used, audit = {}, [], []
    for track in tracks:
        for panel, category, label in definitions:
            by_sample = {}
            for record in records:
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
                    problem = "; ".join(m + ": " + bucket[m].get("rate_problem", "missing/invalid rate") for m in methods if bucket[m]["rate"] is None or not 0 <= bucket[m]["rate"] <= 1)
                elif len({bucket[m].get("chromosomes", "") for m in methods}) != 1:
                    problem = "chromosome identities differ across methods"
                audit.append(dict(track=track, panel=panel, category=category, sample=sample, metric=next(iter(bucket.values()))["metric"],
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
    for track in args.tracks:
        for panel, category, label in definitions:
            block = data[(track, panel, category)]
            matrix = block["values"]
            for j, method in enumerate(args.methods):
                row = dict(track=track, reference_mode=args.mode, metric=args.metric, panel=panel, category=category, method=method,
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
                tests.append(dict(track=track, reference_mode=args.mode, metric=args.metric, panel=panel, category=category,
                                  reference_method="assembly", method=method, n_paired=n, n_nonzero=nonzero,
                                  statistic=statistic, p_raw=p, p_adjusted=p,
                                  adjustment="Holm within this track/figure" if args.tests == "holm" else "none",
                                  test="two-sided paired Wilcoxon signed-rank"))
    if args.tests == "holm":
        for track in args.tracks:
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
    offsets = np.linspace(-.25, .25, len(args.methods))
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
                  ["track", "metric", "panel", "category", "sample", "status", "reason"], audit)
        raise ValueError("No paired evaluable individuals after filtering. Check sample_audit.tsv; for a subset of chromosomes use --min-chromosomes 1.")
    default_size = (4.3, 4.5) if len(panels) == 1 else (5.5, 7.0)
    for track in args.tracks:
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
        clipped = any(r["clipped"] for r in summaries if r["track"] == track)
        note = args.metric_note + "\n" + interval + test_note + "."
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
              ["track", "reference_mode", "metric", "panel", "category", "method", "n", "mean_pct", "sd_pct", "median_pct", "errorbar",
               "interval_low_raw_pct", "interval_high_raw_pct", "interval_low_plot_pct", "interval_high_plot_pct", "clipped"], summaries)
    write_tsv(str(prefix) + ".paired_tests.tsv",
              ["track", "reference_mode", "metric", "panel", "category", "reference_method", "method", "n_paired", "n_nonzero", "statistic", "p_raw", "p_adjusted", "adjustment", "test"],
              [{k: ("NA" if v is None else v) for k, v in r.items()} for r in tests])
    write_tsv(str(prefix) + ".individuals_used.tsv",
              ["track", "reference_mode", "metric", "panel", "category", "sample", "method", "numerator", "denominator", "rate_fraction", "rate_pct", "n_chromosomes", "chromosomes", "F_isolated", "F_unique", "F_lower", "F_upper", "N_interior"], used)
    write_tsv(str(prefix) + ".sample_audit.tsv", ["track", "metric", "panel", "category", "sample", "status", "reason"], audit)

METRICS = {
    "isolated_FER": ("F_isolated", "Isolated flip discordance (%)",
                     "Isolated flips / assessed variants."),
    "unique_FER": ("F_unique", "Uniquely localized flip\ndiscordance (%)",
                   "Uniquely localized flips / assessed variants."),
    "FER": ("F_lower", "Flip discordance (%)",
            "Exact category FER; ambiguous individual-category comparisons excluded."),
}
COUNT_FIELDS = ("N_variants", "N_interior", "F_isolated", "F_unique", "F_lower", "F_upper")

def chromosome_ids(value):
    if str(value).strip() in {"", ".", "NA"}:
        return []
    values = str(value).split(",")
    if any(not v.strip() for v in values) or len(set(values)) != len(values):
        raise ValueError("Invalid or duplicate chromosome IDs: " + str(value))
    return sorted(values)

def parse_row(row, track, metric, mode, path):
    if track_name(row["track"]) != track:
        raise ValueError("Track mismatch in " + str(path))
    values = {k: count(row[k], k) for k in COUNT_FIELDS}
    n, interior, isolated, unique, low, high = (values[k] for k in COUNT_FIELDS)
    if not 0 <= isolated <= unique <= low <= high <= interior <= n:
        raise ValueError("Invalid flip counts/bounds in " + str(path))
    chromosomes = chromosome_ids(row["chromosomes"])
    missing = chromosome_ids(row["missing_chromosomes"])
    nc = count(row["n_chromosomes"], "n_chromosomes")
    expected = count(row["n_expected_chromosomes"], "n_expected_chromosomes")
    if (len(chromosomes) != nc or len(missing) != expected - nc
            or not 0 <= nc <= expected or set(chromosomes) & set(missing)):
        raise ValueError("Chromosome identities/counts are inconsistent in " + str(path))
    numerator = values[METRICS[metric][0]]
    ambiguous = metric == "FER" and low != high
    calculated = numerator / n if n and not ambiguous else None
    supplied_raw = row.get(metric)
    if supplied_raw is None:
        raise ValueError("Missing rate column " + metric + " in " + str(path))
    supplied = number(supplied_raw)
    if calculated is None:
        if str(supplied_raw).strip().upper() not in {"", ".", "NA", "NAN", "NONE"}:
            raise ValueError("Expected NA for an undefined/ambiguous rate in " + str(path))
    elif supplied is None or abs(calculated - supplied) > 1e-9:
        raise ValueError(metric + "/count mismatch in " + str(path))
    return dict(sample=row["sample"], reference_mode=mode, track=track, method=row["method"],
                metric=metric, panel=row["level"], category=row["variant_class"],
                numerator=numerator, denominator=n, rate=calculated,
                n_chromosomes=nc, n_expected_chromosomes=expected,
                chromosomes=",".join(chromosomes) or ".",
                missing_chromosomes=",".join(missing) or ".",
                rate_problem="ambiguous flip location (F_lower != F_upper)" if ambiguous else "no evaluable variants",
                **{k: values[k] for k in COUNT_FIELDS if k != "N_variants"})

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary-dir", type=Path, required=True,
                        help="08 merge output containing ALL/IN_PANEL.individual.flip.tsv")
    parser.add_argument("--metric", choices=tuple(METRICS), default="isolated_FER",
                        help="Default isolated_FER; FER uses exact category rates and excludes ambiguous paired cases")
    parser.add_argument("--classes", nargs="+", type=str.upper, choices=("SNP", "INDEL", "SV"),
                        default=["SNP", "INDEL", "SV"],
                        help="Broad categories to display; omitting SV also removes the SV subclass panel")
    options(parser)
    parser.add_argument("--tracks", nargs="+", choices=("ALL", "IN_PANEL", "OUT_OF_PANEL"), default=list(TRACKS))
    args = parser.parse_args()
    args.tracks = list(dict.fromkeys(args.tracks))
    if len(args.methods) not in (2, 3) or len(set(args.methods)) != len(args.methods) or args.methods[0] != "assembly":
        parser.error("--methods requires 2 or 3 unique methods, with assembly first")
    if len(set(args.classes)) != len(args.classes):
        parser.error("--classes must not contain duplicates")
    if args.width is not None and args.width <= 0 or args.height is not None and args.height <= 0 or args.font_size <= 0:
        parser.error("Figure dimensions and font size must be positive")
    definitions = [("broad", c, c) for c in args.classes]
    if "SV" in args.classes:
        definitions += [("sv_class", c, c) for c in ("INS", "DEL", "OTHER")]
    selected = {(p, c) for p, c, _ in definitions}
    records = []
    inputs = []
    for track in args.tracks:
        path = args.summary_dir / (track + ".individual.flip.tsv")
        inputs.append(str(path.resolve()))
        for row in read_tsv(path):
            if row["reference_mode"] != args.mode or row["method"] not in args.methods:
                continue
            if (row["level"], row["variant_class"]) not in selected:
                continue
            records.append(parse_row(row, track, args.metric, args.mode, path))
    data, used, audit = prepare(records, definitions, args.min_chromosomes, args.methods, args.tracks)
    kind = "flip_discordance." + args.metric
    args.metric_note = METRICS[args.metric][2]
    args.outdir.mkdir(parents=True, exist_ok=True)
    prefix = args.outdir / (kind + "." + args.mode)
    with Path(str(prefix) + ".config.json").open("w") as handle:
        json.dump(dict(metric=args.metric, numerator=METRICS[args.metric][0], denominator="N_variants",
                       reference_mode=args.mode, methods=args.methods, tracks=args.tracks, colors={m:COLORS[m] for m in args.methods},
                       classes=args.classes, sv_subclass_panel="SV" in args.classes,
                       mean="Arithmetic mean of individual percentages; not pooled counts",
                       errorbar=args.errorbar, tests=args.tests, min_chromosomes=args.min_chromosomes,
                       paired_within="track and variant category; selected methods only",
                       undefined_category_rate="Excluded with all selected paired methods; never filled with zero",
                       inputs=inputs), handle, indent=2)
    write_tsv(str(prefix) + ".input_audit.tsv",
              ["sample", "reference_mode", "track", "method", "metric", "panel", "category", "numerator",
               "denominator", "rate", "rate_problem", "F_isolated", "F_unique", "F_lower", "F_upper", "N_interior",
               "n_chromosomes", "n_expected_chromosomes", "chromosomes", "missing_chromosomes"],
              [dict(r, rate="NA" if r["rate"] is None else r["rate"],
                    rate_problem=r["rate_problem"] if r["rate"] is None else "") for r in records])
    label = METRICS[args.metric][1]
    panels = [("broad", label)]
    if "SV" in args.classes:
        panels.append(("sv_class", label))
    render(kind, panels, definitions, data, used, audit, args)
    print("Metric: " + args.metric + "; denominator: N_variants; values plotted as percentages.")
    if args.metric == "FER":
        excluded = sum(r["status"] == "EXCLUDED" and "ambiguous flip" in r["reason"] for r in audit)
        print("Paired individual/category comparisons excluded for ambiguous flip location: " + str(excluded))

if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError) as exc:
        print("ERROR: " + str(exc), file=sys.stderr)
        sys.exit(1)
