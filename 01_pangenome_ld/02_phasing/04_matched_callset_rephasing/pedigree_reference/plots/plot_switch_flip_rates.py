#!/usr/bin/env python3
"""Plot pedigree-relative non-flip switch rates and flips per covered marker.

Each observation is one individual. Paired tests use the original six-test
family across three marker sets and two metrics."""
import argparse
import csv
import hashlib
import json
import math
import os
import sys
import tempfile
import warnings
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, ScalarFormatter
import numpy as np

VERSION = "1.1.0"
SCOPES = ("ALL_NON_SCAFFOLD", "OUT_OF_PANEL", "IN_PANEL_NON_SCAFFOLD")
DISPLAY_SCOPES = ("ALL_NON_SCAFFOLD", "IN_PANEL_NON_SCAFFOLD", "OUT_OF_PANEL")
METHODS = ("assembly_native", "assembly_statistical")
METRICS = {
    "nonflip_SER": ("nonflip_switches", "P_pairs", "Non-flip SER"),
    "FER_per_variant": ("F_flips", "N_variants", "FER"),
}
SCOPE_LABELS = {
    "ALL_NON_SCAFFOLD": "All non-scaffold sites",
    "OUT_OF_PANEL": "Out-of-1KGP",
    "IN_PANEL_NON_SCAFFOLD": "In-1KGP (non-scaffold)",
}
LABELS = {"assembly_native": "Assembly (native phasing)",
          "assembly_statistical": "Assembly (1KGP-scaffold statistical phasing)"}
COLORS = {"assembly_native": "#66C5CF", "assembly_statistical": "#9B9896"}
COUNTS = ("N_variants", "P_pairs", "S_switches", "nonflip_switches", "F_flips")
REQUIRED = {
    "sample", "scope", "method", "chromosome_coverage", "n_chromosomes",
    "n_expected_chromosomes", "chromosomes", "missing_chromosomes", *COUNTS, *METRICS,
}
STEM = "pedigree_comparison_nonflip_SER_FER"

def canonical_scope(value):
    return value.strip().upper().replace("-", "_")

def write_table(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: "NA" if v is None else v for k, v in row.items()})

def integer(value, label):
    try:
        answer = int(value)
    except (ValueError, TypeError) as exc:
        raise ValueError(f"{label}: expected a nonnegative integer, got {value!r}") from exc
    if answer < 0:
        raise ValueError(f"{label}: negative count")
    return answer

def chrom_list(value, label):
    values = [] if value.strip().upper() in {"", ".", "NA"} else value.split(",")
    if len(values) != len(set(values)) or any(c not in {f"chr{i}" for i in range(1, 23)} for c in values):
        raise ValueError(f"{label}: invalid/duplicate autosomal chromosome IDs")
    return frozenset(values)

def check_rate(value, numerator, denominator, label):
    if not denominator:
        if str(value).strip().upper() not in {"", ".", "NA", "NAN", "NONE"}:
            raise ValueError(f"{label}: zero denominator must have an NA rate")
        return
    try:
        supplied = float(value)
    except (ValueError, TypeError) as exc:
        raise ValueError(f"{label}: missing/invalid rate with a positive denominator") from exc
    expected = numerator / denominator
    if not math.isfinite(supplied) or not math.isclose(supplied, expected, rel_tol=1e-9, abs_tol=1e-12):
        raise ValueError(f"{label}: supplied rate disagrees with numerator/denominator")

def read_summary(path):
    report_path = path.parent / "report.json"
    report = json.loads(report_path.read_text()) if report_path.is_file() else None
    if report is not None and report.get("status") != "COMPLETE":
        raise ValueError("The source report is INCOMPLETE. Complete the pedigree-comparison report before plotting.")
    expected_chroms = None
    if report is not None:
        expected_chroms = frozenset(report["expected_chromosomes"])
    rows, seen = [], set()
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)):
            raise ValueError("Repeated input column")
        missing = REQUIRED - set(fields)
        if missing:
            raise ValueError("Missing pedigree-comparison summary columns: " + ", ".join(sorted(missing)))
        for line, raw in enumerate(reader, 2):
            if None in raw or any(v is None for v in raw.values()):
                raise ValueError(f"Malformed/truncated input at line {line}")
            scope, method = raw["scope"], raw["method"]
            if scope not in SCOPES or method not in METHODS:
                raise ValueError(f"Unexpected scope/method at line {line}; use ser_fer.individual.tsv from the pedigree-relative comparison")
            if not raw["sample"].strip():
                raise ValueError(f"Empty sample ID at line {line}")
            key = (raw["sample"], scope, method)
            if key in seen:
                raise ValueError("Repeated sample/scope/method row: " + repr(key))
            seen.add(key)
            r = dict(raw)
            for field in (*COUNTS, "n_chromosomes", "n_expected_chromosomes"):
                r[field] = integer(raw[field], f"line {line}, {field}")
            n, p, total, nonflip, flips = (r[k] for k in COUNTS)
            if total != nonflip + 2 * flips or total > p or p > n or flips > n:
                raise ValueError(f"Invalid S=s+2F, S<=P<=N, or F<=N at line {line}")
            r["chromosome_ids"] = chrom_list(raw["chromosomes"], f"line {line}, chromosomes")
            missing_ids = chrom_list(raw["missing_chromosomes"], f"line {line}, missing_chromosomes")
            nc, ne = r["n_chromosomes"], r["n_expected_chromosomes"]
            if not ne or nc > ne or len(r["chromosome_ids"]) != nc or len(missing_ids) != ne - nc or r["chromosome_ids"] & missing_ids:
                raise ValueError(f"Inconsistent chromosome coverage counts/IDs at line {line}")
            status = raw["chromosome_coverage"]
            if status not in {"COMPLETE", "PARTIAL", "NO_DATA"} or (
                status == "COMPLETE" and nc != ne
            ) or (status == "PARTIAL" and not 0 < nc < ne) or (status == "NO_DATA" and nc != 0):
                raise ValueError(f"Inconsistent chromosome_coverage at line {line}")
            if expected_chroms is not None and r["chromosome_ids"] | missing_ids != expected_chroms:
                raise ValueError(f"Row/report chromosome set mismatch at line {line}")
            for metric, (num, den, _) in METRICS.items():
                check_rate(raw[metric], r[num], r[den], f"line {line}, {metric}")
            rows.append(r)
    if not rows:
        raise ValueError("No pedigree-comparison summary rows found")
    if set(r["scope"] for r in rows) != set(SCOPES):
        raise ValueError("The input must contain all three pedigree-comparison marker sets; the fixed Holm family is 3 scopes x 2 metrics.")
    if report is not None and len({r["sample"] for r in rows}) != report["expected_individuals"]:
        raise ValueError("Input/report individual count mismatch")
    return rows, report

def pair_individuals(rows, minimum, shown):
    data, used, audit = {}, [], []
    for scope in SCOPES:
        by_sample = defaultdict(dict)
        for r in rows:
            if r["scope"] == scope:
                by_sample[r["sample"]][r["method"]] = r
        for metric, (num, den, _) in METRICS.items():
            pairs = []
            for sample, bucket in sorted(by_sample.items()):
                problem = None
                if set(bucket) != set(METHODS):
                    problem = "MISSING_METHOD"
                elif any(bucket[m]["chromosome_coverage"] != "COMPLETE" for m in METHODS):
                    problem = "INCOMPLETE_CHROMOSOME_COVERAGE"
                elif any(bucket[m]["n_chromosomes"] < minimum for m in METHODS):
                    problem = "FEWER_THAN_MINIMUM_CHROMOSOMES"
                elif len({(bucket[m]["chromosome_ids"], bucket[m]["n_expected_chromosomes"]) for m in METHODS}) != 1:
                    problem = "UNEQUAL_CHROMOSOME_SETS"
                elif len({bucket[m]["N_variants"] for m in METHODS}) != 1 or len({bucket[m]["P_pairs"] for m in METHODS}) != 1:
                    raise ValueError(f"Different matched denominators: {sample}, {scope}")
                elif not bucket[METHODS[0]][den]:
                    problem = "ZERO_DENOMINATOR"
                audit.append(dict(sample=sample, scope=scope, metric=metric,
                    status="EXCLUDED" if problem else "INCLUDED", reason=problem or "paired complete cases",
                    plotted=scope in shown))
                if problem:
                    continue
                a, b = (bucket[m] for m in METHODS)
                denominator = a[den]
                pair = dict(sample=sample, scope=scope, metric=metric, denominator=denominator,
                    native_numerator=a[num], statistical_numerator=b[num],
                    assembly_native=a[num] / denominator, assembly_statistical=b[num] / denominator,
                    delta_statistical_minus_native=(b[num] - a[num]) / denominator,
                    n_chromosomes=a["n_chromosomes"], chromosomes=a["chromosomes"], plotted=scope in shown)
                pairs.append(pair)
                used.append(pair)
            data[(scope, metric)] = pairs
    return data, used, audit

def holm_adjust(tests):
    ordered = sorted((r for r in tests if r["p_raw"] is not None), key=lambda r: r["p_raw"])
    previous = 0.0
    for rank, row in enumerate(ordered):
        previous = max(previous, (len(ordered) - rank) * row["p_raw"])
        row["p_holm"] = min(1.0, previous)
    return len(ordered)

def statistics(data, mode, shown):
    tests, summary = [], []
    if mode != "none":
        from scipy.stats import wilcoxon
    for scope in SCOPES:
        for metric, (num, den, _) in METRICS.items():
            pairs = data[(scope, metric)]
            delta = np.asarray([r["delta_statistical_minus_native"] for r in pairs], dtype=float)
            n = len(pairs)
            result = dict(scope=scope, metric=metric, n_pairs=n,
                n_nonzero_differences=int(np.count_nonzero(delta)), W=None, p_raw=None, p_holm=None,
                p_display=None, n_tests_in_family=0, plotted=scope in shown,
                mean_delta_fraction=float(delta.mean()) if n else None,
                median_delta_fraction=float(np.median(delta)) if n else None,
                mean_delta_percentage_points=float(delta.mean() * 100) if n else None,
                test="two-sided paired Wilcoxon signed-rank; zero_method=wilcox; method=approx; correction=False" if mode != "none" else "not performed",
                adjustment="Holm across all three scopes and both plotted metrics" if mode == "holm" else "none",
                status="TESTS_DISABLED" if mode == "none" else "TOO_FEW_PAIRS" if n < 2 else "TESTED")
            if mode != "none" and n >= 2:
                if not np.any(delta):
                    result.update(W=0.0, p_raw=1.0, status="ALL_DIFFERENCES_ZERO")
                else:
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore", UserWarning)
                        w = wilcoxon(delta, alternative="two-sided", zero_method="wilcox", correction=False, method="approx")
                    result.update(W=float(w.statistic), p_raw=float(w.pvalue))
            tests.append(result)
            for method in METHODS:
                values = np.asarray([100 * p[method] for p in pairs], dtype=float)
                mean = float(values.mean()) if n else None
                sd = float(values.std(ddof=1)) if n > 1 else None
                low = mean - sd if sd is not None else mean
                high = mean + sd if sd is not None else mean
                summary.append(dict(scope=scope, metric=metric, method=method, numerator_field=num,
                    denominator_field=den, n_pairs=n, mean_pct=mean, sd_pct=sd,
                    median_pct=float(np.median(values)) if n else None,
                    interval_low_raw_pct=low, interval_high_raw_pct=high,
                    interval_low_plot_pct=max(0.0, low) if n else None,
                    interval_high_plot_pct=min(100.0, high) if n else None,
                    errorbar="sample SD; ddof=1", plotted=scope in shown))
    ntests = holm_adjust(tests) if mode == "holm" else sum(r["p_raw"] is not None for r in tests)
    for row in tests:
        row["n_tests_in_family"] = ntests
        row["p_display"] = row["p_holm"] if mode == "holm" else row["p_raw"] if mode == "raw" else None
    return tests, summary

def set_style(requested, font_size):
    try:
        path = font_manager.findfont(font_manager.FontProperties(family=requested), fallback_to_default=False)
    except ValueError:
        path = font_manager.findfont(font_manager.FontProperties(family="Liberation Sans"), fallback_to_default=True)
        print(f"Font {requested!r} unavailable; using {font_manager.FontProperties(fname=path).get_name()!r}.", file=sys.stderr)
    resolved = font_manager.FontProperties(fname=path).get_name()
    plt.rcParams.update({"font.family": resolved, "font.size": font_size, "axes.linewidth": .8,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "axes.spines.top": False, "axes.spines.right": False,
        "mathtext.fontset": "custom", "mathtext.rm": resolved,
        "mathtext.it": resolved + ":italic", "mathtext.bf": resolved + ":bold",
        "mathtext.sf": resolved, "mathtext.cal": resolved,
        "mathtext.tt": resolved, "mathtext.fallback": None})
    return resolved

def p_text(value, adjusted):
    label = r"P_{\mathrm{Holm}}" if adjusted else "P"
    if value is None:
        number = r"\mathrm{NA}"
    elif value and value < .001:
        mantissa, exponent = f"{value:.2e}".split("e")
        number = mantissa.rstrip("0").rstrip(".") + r"\times10^{" + str(int(exponent)) + "}"
    else:
        number = f"{value:.3g}"
    return "$" + label + "=" + number + "$"

def draw_axis(ax, scope, data, tests, summary, args):
    rng = np.random.default_rng(args.seed + SCOPES.index(scope))
    entries = [r for r in summary if r["scope"] == scope]
    upper = max([r["interval_high_plot_pct"] for r in entries if r["n_pairs"]] or [0.01])
    if not args.hide_individuals:
        upper = max([upper, *[100 * r[m] for metric in METRICS for r in data[(scope, metric)] for m in METHODS]])
    scale = max(upper, 0.01)
    highest, labels = scale, []
    centers = (0.0, 1.6)
    offsets = (-.19, .19)
    for center, (metric, (_, _, label)) in zip(centers, METRICS.items()):
        pairs = data[(scope, metric)]
        n = len(pairs)
        labels.append(label + "\n" + r"$(n=" + str(n) + ")$")
        jitter = rng.uniform(-.045, .045, n)
        if not args.hide_individuals:
            for i, pair in enumerate(pairs):
                ax.plot([center + offsets[j] + jitter[i] for j in range(2)],
                    [100 * pair[m] for m in METHODS], color="#D0D0D0", alpha=.35, lw=.45, zorder=1)
        local_top = 0.0
        for j, method in enumerate(METHODS):
            row = next(r for r in entries if r["metric"] == metric and r["method"] == method)
            if not n:
                continue
            values = np.asarray([100 * r[method] for r in pairs])
            if not args.hide_individuals:
                ax.scatter(center + offsets[j] + jitter, values, s=8, alpha=.36,
                    color=COLORS[method], linewidths=0, zorder=2)
            mean, low, high = (row[k] for k in ("mean_pct", "interval_low_plot_pct", "interval_high_plot_pct"))
            ax.errorbar(center + offsets[j], mean, yerr=np.array([[mean - low], [high - mean]]),
                fmt="o", markersize=4.2, color=COLORS[method], markeredgewidth=.8,
                elinewidth=.85, capsize=3.2, zorder=4, clip_on=False)
            local_top = max(local_top, high, float(values.max()) if not args.hide_individuals else 0)
        if not n:
            ax.text(center, scale * .05, "No evaluable pairs", ha="center", fontsize=args.font_size - 1)
        if args.tests != "none":
            result = next(r for r in tests if r["scope"] == scope and r["metric"] == metric)
            y, h = local_top + scale * .14, scale * .025
            ax.plot([center + offsets[0], center + offsets[0], center + offsets[1], center + offsets[1]],
                [y, y + h, y + h, y], color="black", lw=.7, clip_on=False)
            ax.text(center, y + h + scale * .025, p_text(result["p_display"], args.tests == "holm"),
                ha="center", va="bottom", fontsize=args.font_size - .4)
            highest = max(highest, y + h + scale * .16)
        ax.plot([center + offsets[0], center + offsets[0], center + offsets[1], center + offsets[1]],
            [-.012, -.044, -.044, -.012], transform=ax.get_xaxis_transform(),
            color="black", lw=.7, clip_on=False)
    ax.set_xticks(centers, labels)
    ax.tick_params(axis="x", length=0, pad=11)
    ax.set_xlim(-.65, 2.25)
    ax.set_ylim(0, highest * 1.05)
    ax.set_ylabel("Discordance rate (%)")
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=3))
    fmt = ScalarFormatter(useOffset=False)
    fmt.set_powerlimits((-3, 4))
    ax.yaxis.set_major_formatter(fmt)
    ax.set_title(SCOPE_LABELS[scope], fontsize=args.font_size + .5, pad=7)

def plot_figure(scopes, data, tests, summary, args, destination, stem):
    n_panels = len(scopes)
    size = tuple(args.size) if args.size else ((12.8, 4.25) if n_panels == 3 else (8.6, 4.25) if n_panels == 2 else (4.8, 4.25))
    fig, axes = plt.subplots(1, n_panels, figsize=size, squeeze=False)
    fig.subplots_adjust(left=.065 if n_panels == 3 else .085 if n_panels == 2 else .16,
        right=.985 if n_panels > 1 else .97, bottom=.19, top=.74, wspace=.35)
    for ax, scope in zip(axes[0], scopes):
        draw_axis(ax, scope, data, tests, summary, args)
    legend = fig.legend(handles=[Line2D([], [], marker="o", linestyle="none", color=COLORS[m],
        markersize=4.5, label=LABELS[m]) for m in METHODS],
        title="Phasing strategy (assembly-derived callset)", loc="upper center",
        bbox_to_anchor=(.52 if n_panels > 1 else .56, .985), ncol=2 if n_panels > 1 else 1,
        frameon=False, fontsize=args.font_size - .5, title_fontsize=args.font_size,
        handlelength=.6, handletextpad=.35, columnspacing=2)
    legend.get_title().set_fontweight("bold")
    if args.show_note:
        note = "Mean ± s.d.; "
        if args.tests == "holm":
            note += "two-sided Wilcoxon signed-rank tests; Holm correction across " + str(tests[0]["n_tests_in_family"]) + " comparisons."
        elif args.tests == "raw":
            note += "two-sided Wilcoxon signed-rank tests; raw P values."
        else:
            note += "no hypothesis tests."
        fig.text(.04, .015, note, ha="left", va="bottom", fontsize=args.font_size - 2)
    for extension in ("pdf", "svg", "png"):
        fig.savefig(destination / f"{stem}.{extension}", dpi=300)
    plt.close(fig)

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--summary", type=Path, help="ser_fer.individual.tsv from the pedigree-relative comparison")
    source.add_argument("--summary-dir", type=Path, help="Pedigree-comparison report directory containing ser_fer.individual.tsv")
    parser.add_argument("-o", "--outdir", type=Path, required=True)
    parser.add_argument("--scope", "--scopes", nargs="+", type=canonical_scope, choices=SCOPES, default=list(DISPLAY_SCOPES))
    parser.add_argument("--tests", choices=("holm", "raw", "none"), default="holm")
    parser.add_argument("--min-chromosomes", type=int, default=22, help="Default 22; explicitly set 1 for complete chromosome-subset pilot reports")
    individuals = parser.add_mutually_exclusive_group()
    individuals.add_argument("--show-individuals", dest="hide_individuals", action="store_false", help="Optionally add individual points and paired lines")
    individuals.add_argument("--hide-individuals", dest="hide_individuals", action="store_true", help="Means and SD only; this is the default")
    parser.set_defaults(hide_individuals=True)
    parser.add_argument("--layout", choices=("combined", "separate", "both"), default="combined",
        help="Default: selected scopes side by side in one figure")
    parser.add_argument("--show-note", action="store_true", help="Add an optional statistical note below the figure")
    parser.add_argument("--font-family", default="Arial")
    parser.add_argument("--font-size", type=float, default=9)
    parser.add_argument("--size", type=float, nargs=2, metavar=("WIDTH", "HEIGHT"), help="Whole-figure inches; default 12.8 x 4.25 for three panels")
    parser.add_argument("--seed", type=int, default=20261031, help="Plot jitter seed; has no effect on statistics")
    args = parser.parse_args(argv)
    if args.min_chromosomes < 1 or args.min_chromosomes > 22:
        parser.error("--min-chromosomes must be between 1 and 22")
    if not math.isfinite(args.font_size) or args.font_size < 6 or (args.size and any(not math.isfinite(v) or v < 3 for v in args.size)):
        parser.error("Use font size >=6 and figure width/height >=3 inches")
    args.scope = list(dict.fromkeys(args.scope))
    path = (args.summary_dir / "ser_fer.individual.tsv" if args.summary_dir else args.summary).resolve()
    raw_bytes = path.read_bytes()
    source_hash = hashlib.sha256(raw_bytes).hexdigest()
    rows, report = read_summary(path)
    data, used, audit = pair_individuals(rows, args.min_chromosomes, set(args.scope))
    if not any(data[(scope, metric)] for scope in args.scope for metric in METRICS):
        raise ValueError("No complete evaluable pairs in the selected scopes. For a complete pilot report use --min-chromosomes 1.")
    tests, summary = statistics(data, args.tests, set(args.scope))
    family = set_style(args.font_family, args.font_size)
    args.outdir.mkdir(parents=True, exist_ok=True)
    target = args.outdir
    figures = []
    if args.layout in {"combined", "both"}:
        name = STEM + (".combined" if len(args.scope) > 1 else "." + args.scope[0])
        plot_figure(args.scope, data, tests, summary, args, target, name)
        figures.append(name)
    if args.layout == "separate" or (args.layout == "both" and len(args.scope) > 1):
        for scope in args.scope:
            name = STEM + "." + scope
            plot_figure([scope], data, tests, summary, args, target, name)
            figures.append(name)
    write_table(target / f"{STEM}.paired_tests.tsv", list(tests[0]), tests)
    write_table(target / f"{STEM}.plot_summary.tsv", list(summary[0]), summary)
    write_table(target / f"{STEM}.individuals_used.tsv", ["sample", "scope", "metric", "native_numerator", "statistical_numerator", "denominator",
        "assembly_native", "assembly_statistical", "delta_statistical_minus_native", "n_chromosomes", "chromosomes", "plotted"], used)
    write_table(target / f"{STEM}.sample_audit.tsv", ["sample", "scope", "metric", "status", "reason", "plotted"], audit)
    settings = dict(version=VERSION, source_summary=str(path), source_sha256=source_hash,
        metrics={m: {"numerator": x[0], "denominator": x[1]} for m, x in METRICS.items()},
        displayed_scopes=args.scope, test_family_scopes=list(SCOPES), planned_family_size=6,
        actual_evaluable_tests=tests[0]["n_tests_in_family"], tests=args.tests,
        min_chromosomes=args.min_chromosomes, font_requested=args.font_family, font_resolved=family,
        errorbar="mean ± sample SD; no confidence intervals or bootstrap in this plotting script",
        rates_in_tables="fractions unless a column ends in pct or percentage_points",
        interpretation="Concordance with pedigree-informed phase; native assemblies and the reference share parental information.",
        input_report_status=report["status"] if report else "no adjacent report.json", numpy_version=np.__version__,
        matplotlib_version=matplotlib.__version__, individual_points=not args.hide_individuals,
        svg_text="editable", pdf_fonttype=42, jitter_seed=args.seed,
        layout=args.layout, figure_stems=figures, figure_size_override_inches=args.size,
        show_note=args.show_note, method_labels=LABELS, colors=COLORS,
        default_panel_order=list(DISPLAY_SCOPES), p_annotation="scientific notation; P_Holm when adjusted")
    if args.tests != "none":
        import scipy
        settings["scipy_version"] = scipy.__version__
    (target / f"{STEM}.settings.json").write_text(json.dumps(settings, ensure_ascii=False, indent=2) + "\n")
    print("COMPLETE: " + str(args.outdir.resolve()))
    print("Metrics: nonflip_SER=s/P; FER=F/N. Paired unit: individual.")
    print("Tests=" + args.tests + "; fixed family: all three scopes x both metrics; evaluable=" + str(tests[0]["n_tests_in_family"]))
    for r in tests:
        if r["plotted"]:
            print(f"{r['scope']}\t{r['metric']}\tn={r['n_pairs']}\tP_raw={r['p_raw']}\tP_Holm={r['p_holm']}")

if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, csv.Error, ImportError) as exc:
        print("ERROR: " + str(exc), file=sys.stderr)
        sys.exit(1)
