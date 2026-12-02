#!/usr/bin/env python3
"""Plot assembly-relative phasing counts and rates from per-individual summaries."""
import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import is_color_like, to_hex
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, ScalarFormatter
import numpy as np

VERSION = "assembly-scaffold-plots-2.0.0"
SCOPES = ("ALL_NON_SCAFFOLD", "OUT_OF_PANEL", "IN_PANEL_NON_SCAFFOLD")
TITLES = {"ALL_NON_SCAFFOLD": "All non-scaffold sites", "OUT_OF_PANEL": "Out-of-panel",
          "IN_PANEL_NON_SCAFFOLD": "In-panel, non-scaffold sites"}
PALETTE = {"assembly": "#66C5CF", "panel_scaffold": "#DDA85C", "plain": "#9B9896"}
METRICS = {
    "SER": ("SER\n(S/P)", "S_switches", "P_pairs"),
    "nonflip_SER": ("Non-flip SER\n(s/P)", "nonflip_switches", "P_pairs"),
    "FER_per_variant": ("FER\n(F/N)", "F_flips", "N_variants"),
    "switchflip_event_rate": ("Switch/flip events\n((s+F)/P)", None, "P_pairs"),
    "Hamming_rate": ("Hamming\n(H/N)", "H_hamming", "N_variants"),
}
SUMMARY_FIELDS = ["plot_kind", "scope", "row_panel", "metric", "level", "variant_class", "method",
    "label", "color", "n_samples", "mean_pct", "sd_pct", "median_pct", "q25_pct", "q75_pct", "errorbar",
    "interval_low_raw_pct", "interval_high_raw_pct", "interval_low_plot_pct", "interval_high_plot_pct",
    "interval_clipped", "pooled_numerator", "pooled_denominator", "pooled_fraction"]
USED_FIELDS = ["sample", "scope", "row_panel", "metric", "level", "variant_class", "method", "numerator",
    "denominator", "rate_fraction", "rate_pct", "n_chromosomes", "n_expected_chromosomes", "chromosomes",
    "chromosome_coverage"]
AUDIT_FIELDS = ["source_file", "sample", "scope", "row_panel", "metric", "level", "variant_class", "status", "reason"]

def canonical_scope(value):
    return str(value).strip().upper().replace("-", "_")

def read_table(path, required):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        missing = sorted(set(required) - set(fields))
        if missing:
            raise ValueError("Missing columns in {}: {}".format(path, ", ".join(missing)))
        return fields, list(reader)

def write_table(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: ("NA" if v is None else v) for k, v in row.items()})

def number(value):
    try:
        result = float(value)
        return result if math.isfinite(result) else None
    except (TypeError, ValueError):
        return None

def count(row, field):
    value = number(row.get(field))
    if value is None or value < 0 or not value.is_integer():
        raise ValueError("Invalid {}={} for sample {}".format(field, row.get(field), row.get("sample")))
    return int(value)

def checked_rate(row, field, numerator, denominator):
    supplied = number(row.get(field))
    if numerator > denominator:
        raise ValueError("Numerator exceeds denominator for {} {}".format(row["sample"], field))
    if not denominator:
        if supplied is not None:
            raise ValueError("Zero-denominator rate must be NA: {} {}".format(row["sample"], field))
        return None
    rate = numerator / denominator
    if supplied is not None and abs(supplied - rate) > 1e-9:
        raise ValueError("Rate/count mismatch: {} {}".format(row["sample"], field))
    return rate

def filter_rows(rows, source, scope_field, args, excluded):
    result, seen = [], set()
    for row in rows:
        scope = canonical_scope(row[scope_field])
        if scope not in args.scopes:
            continue
        if row["reference_mode"] != "assembly" or row["method"] != "statistical":
            raise ValueError("Expected reference_mode=assembly and method=statistical in " + str(source))
        key = (row["sample"], scope, row.get("level", "overall"), row.get("variant_class", "ALL"))
        if key in seen:
            raise ValueError("Duplicate individual/category row: " + repr(key))
        seen.add(key)
        nchr, expected = count(row, "n_chromosomes"), count(row, "n_expected_chromosomes")
        coverage = row["chromosome_coverage"]
        if expected < 1 or nchr > expected or coverage not in {"COMPLETE", "PARTIAL", "NO_DATA"}:
            raise ValueError("Invalid chromosome coverage for " + row["sample"])
        if ((coverage == "COMPLETE" and nchr != expected) or (coverage == "PARTIAL" and not 0 < nchr < expected)
                or (coverage == "NO_DATA" and nchr != 0)):
            raise ValueError("Inconsistent chromosome coverage for " + row["sample"])
        reason = None
        if coverage != "COMPLETE" and not args.include_partial:
            reason = coverage
        elif nchr < args.min_chromosomes:
            reason = "fewer than {} completed chromosomes".format(args.min_chromosomes)
        if reason:
            excluded.append(dict(source_file=source.name, sample=row["sample"], scope=scope,
                row_panel=row.get("level", "overall"), metric=".", level=row.get("level", "overall"),
                variant_class=row.get("variant_class", "ALL"), status="EXCLUDED", reason=reason))
            continue
        result.append(row)
    return result

def point_record(row, scope, panel, metric, level, category, numerator, denominator, source):
    rate = checked_rate(row, metric, numerator, denominator)
    return dict(sample=row["sample"], scope=scope, row_panel=panel, metric=metric, level=level,
        variant_class=category, method=row["method"], numerator=numerator, denominator=denominator,
        rate_fraction=rate, rate_pct=rate*100 if rate is not None else None,
        n_chromosomes=count(row, "n_chromosomes"), n_expected_chromosomes=count(row, "n_expected_chromosomes"),
        chromosomes=row.get("chromosomes", ""), chromosome_coverage=row["chromosome_coverage"], source_file=source.name)

def describe(records, args):
    valid = [r for r in records if r["rate_fraction"] is not None]
    values = np.asarray([r["rate_pct"] for r in valid], dtype=float)
    n = len(values)
    num = sum(r["numerator"] for r in valid)
    den = sum(r["denominator"] for r in valid)
    result = dict(n_samples=n, errorbar=args.errorbar, pooled_numerator=num, pooled_denominator=den,
                  pooled_fraction=num/den if den else None, interval_clipped=False)
    if not n:
        result.update({k: None for k in ("mean_pct", "sd_pct", "median_pct", "q25_pct", "q75_pct",
            "interval_low_raw_pct", "interval_high_raw_pct", "interval_low_plot_pct", "interval_high_plot_pct")})
        return result
    mean = float(values.mean())
    sd = float(values.std(ddof=1)) if n > 1 else None
    half = sd or 0.0
    if args.errorbar == "ci95" and n > 1:
        try:
            from scipy.stats import t
        except ImportError as exc:
            raise ValueError("--errorbar ci95 needs scipy; use --errorbar sd or install scipy") from exc
        half = float(t.ppf(.975, n-1)) * sd / math.sqrt(n)
    low, high = mean-half, mean+half
    result.update(mean_pct=mean, sd_pct=sd, median_pct=float(np.median(values)),
        q25_pct=float(np.quantile(values, .25)), q75_pct=float(np.quantile(values, .75)),
        interval_low_raw_pct=low, interval_high_raw_pct=high, interval_low_plot_pct=max(0., low),
        interval_high_plot_pct=min(100., high), interval_clipped=low < 0 or high > 100)
    return result

def set_style(font_size):
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": font_size, "axes.labelsize": font_size+1, "axes.titlesize": font_size+1,
        "axes.linewidth": .85, "xtick.major.width": .8, "ytick.major.width": .8,
        "xtick.direction": "out", "ytick.direction": "out", "axes.grid": False,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "savefig.facecolor": "white", "figure.facecolor": "white"})

def draw_axis(ax, entries, args, ylabel, ymax=None):
    centers = np.arange(len(entries), dtype=float)*1.3
    top = max([summary["interval_high_plot_pct"] for _, summary in entries if summary["n_samples"]] or [.01])
    if ymax is not None and ymax + 1e-10 < top:
        raise ValueError("Requested y maximum {}% would hide an error bar reaching {:.6g}%".format(ymax, top))
    for x, (label, summary) in zip(centers, entries):
        if summary["n_samples"]:
            mean = summary["mean_pct"]
            ax.errorbar(x, mean, yerr=np.asarray([[mean-summary["interval_low_plot_pct"]],
                [summary["interval_high_plot_pct"]-mean]]), fmt="o", markersize=4.3, color=args.color,
                elinewidth=1.15, capsize=3.5, capthick=1.15, zorder=3)
        else:
            ax.text(x, max(top, .01)*.06, "NA", ha="center", va="bottom", fontsize=args.font_size-1, color="0.45")
    ax.set_xlim(centers[0]-.65, centers[-1]+.65)
    ax.set_ylim(0, ymax if ymax is not None else max(top*1.12, .01))
    ax.set_xticks(centers, [label+"\n"+r"$n="+str(summary["n_samples"])+"$" for label, summary in entries])
    ax.tick_params(axis="x", length=0, pad=10)
    ax.tick_params(axis="y", length=3.5, pad=3)
    ax.set_ylabel(ylabel)
    ax.spines[["top", "right"]].set_visible(False)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=3))
    formatter = ScalarFormatter(useOffset=False, useMathText=True)
    formatter.set_powerlimits((-3, 4))
    ax.yaxis.set_major_formatter(formatter)

def decorate(fig, scope, args, two_rows, clipped):
    fig.suptitle(TITLES[scope], fontsize=args.font_size+2, y=.985)
    handle = Line2D([], [], color=args.color, marker="o", linestyle="none", markersize=5, label=args.label)
    legend = fig.legend(handles=[handle], title="Phasing method", loc="upper center",
        bbox_to_anchor=(.57, .945 if two_rows else .93), frameon=False, handlelength=.9,
        handletextpad=.4, fontsize=args.font_size-1, title_fontsize=args.font_size)
    legend.get_title().set_fontweight("bold")
    note = "Mean ± SD" if args.errorbar == "sd" else "Mean and 95% CI of the individual mean"
    note += "; each observation is one individual."
    if clipped:
        note += "\nError-bar endpoints truncated at 0–100%; raw endpoints are in the TSV."
    fig.text(.02, .025, note, fontsize=args.font_size-2, ha="left", va="bottom")

def save_figure(fig, outdir, stem, axis_roles, figures):
    for suffix in ("pdf", "svg", "png"):
        fig.savefig(outdir/(stem+"."+suffix), dpi=300)
    figures.append(dict(stem=stem, n_axes=len(fig.axes), axis_roles=axis_roles,
        y_limits_pct=[list(ax.get_ylim()) for ax in fig.axes], x_labels=[[t.get_text() for t in ax.get_xticklabels()] for ax in fig.axes]))
    plt.close(fig)
    print("Saved " + str(outdir/stem) + ".{pdf,svg,png}")

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary-dir", type=Path, required=True, help="Existing OUTPUT_ROOT/autosome directory")
    parser.add_argument("-o", "--outdir", type=Path, required=True)
    parser.add_argument("--scope", "--scopes", "--panel", "--panels", dest="scopes", nargs="+", type=canonical_scope,
                        choices=SCOPES, help="Select site sets; omitted: all available sets. Each set gets separate figures")
    parser.add_argument("--plots", nargs="+", choices=("serfer", "isolated"), default=["serfer", "isolated"])
    parser.add_argument("--metrics", "--ser-metrics", nargs="+", choices=tuple(METRICS), default=list(METRICS),
                        help="SER/FER figure: all selected rates on one linear percentage axis; default all five")
    parser.add_argument("--errorbar", choices=("sd", "ci95"), default="sd")
    parser.add_argument("--color", default=PALETTE["panel_scaffold"], help="Default #DDA85C, matching the previous statistical-phasing style")
    parser.add_argument("--label", default="Statistical phasing", help="Legend label for the one estimate method in these summaries")
    parser.add_argument("--font-size", type=float, default=9)
    parser.add_argument("--ser-size", type=float, nargs=2, metavar=("WIDTH", "HEIGHT"))
    parser.add_argument("--flip-size", type=float, nargs=2, default=[5.5, 7.0], metavar=("WIDTH", "HEIGHT"))
    parser.add_argument("--ser-ymax", type=float, help="Upper limit in percent; must contain every plotted interval")
    parser.add_argument("--flip-ymax", type=float, help="One upper limit in percent for both isolated-flip rows")
    parser.add_argument("--flip-share-y", action="store_true", help="Use the same automatic y limits for the two isolated-flip rows")
    parser.add_argument("--sv-level", choices=("sv_class", "sv_type"), default="sv_class")
    parser.add_argument("--sv-classes", nargs="+", help="Lower-row classes; default INS DEL OTHER for sv_class, observed classes for sv_type")
    parser.add_argument("--include-other-small", action="store_true")
    parser.add_argument("--include-partial", action="store_true", help="Exploratory: include incomplete chromosome coverage")
    parser.add_argument("--min-chromosomes", type=int, default=1, help="Additional completed-chromosome minimum; COMPLETE coverage is required by default")
    args = parser.parse_args(argv)
    if args.min_chromosomes < 1 or args.font_size <= 0:
        parser.error("--min-chromosomes and --font-size must be positive")
    for size in (args.ser_size, args.flip_size):
        if size and any(not math.isfinite(v) or v <= 0 for v in size):
            parser.error("Figure dimensions must be finite and positive")
    for value in (args.ser_ymax, args.flip_ymax):
        if value is not None and (not math.isfinite(value) or value <= 0):
            parser.error("Y maxima must be finite positive percentages")
    if not is_color_like(args.color):
        parser.error("Invalid --color")
    args.color = to_hex(args.color).upper()
    args.metrics = list(dict.fromkeys(args.metrics))
    args.plots = list(dict.fromkeys(args.plots))
    args.outdir.mkdir(parents=True, exist_ok=True)
    common = ["sample", "method", "reference_mode", "n_chromosomes", "n_expected_chromosomes", "chromosome_coverage"]
    sources, raw_ser, ser_fields = [], [], []
    ser_path = args.summary_dir/"ser_fer.individual.assembly.tsv"
    if "serfer" in args.plots:
        ser_fields, raw_ser = read_table(ser_path, common+["scope", "N_variants", "P_pairs", "S_switches", "nonflip_switches", "F_flips", "H_hamming"]+args.metrics)
        sources.append(ser_path)
        available = {canonical_scope(row["scope"]) for row in raw_ser}
    else:
        available = {scope for scope in SCOPES if (args.summary_dir/(scope+".individual.flip.tsv")).is_file()}
    args.scopes = list(dict.fromkeys(args.scopes)) if args.scopes else [scope for scope in SCOPES if scope in available]
    if not args.scopes:
        raise ValueError("No supported scope found in the selected input tables")
    if set(args.scopes)-available:
        raise ValueError("Requested scope(s) unavailable: " + ", ".join(sorted(set(args.scopes)-available)))
    excluded, records, wide_flip, flip_fields = [], [], [], []
    if "serfer" in args.plots:
        filtered = filter_rows(raw_ser, ser_path, "scope", args, excluded)
        write_table(args.outdir/"ser_fer.plot_data.tsv", ser_fields, filtered)
        for row in filtered:
            n, p = count(row, "N_variants"), count(row, "P_pairs")
            s, f, total = count(row, "nonflip_switches"), count(row, "F_flips"), count(row, "S_switches")
            if total != s+2*f or p > n:
                raise ValueError("Invalid WhatsHap count identity S=s+2F or P<=N for " + row["sample"])
            for metric in args.metrics:
                _, numerator_field, denominator_field = METRICS[metric]
                numerator = s+f if numerator_field is None else count(row, numerator_field)
                records.append(point_record(row, canonical_scope(row["scope"]), "rates", metric, "overall", "ALL",
                    numerator, count(row, denominator_field), ser_path))
    if "isolated" in args.plots:
        for scope in args.scopes:
            path = args.summary_dir/(scope+".individual.flip.tsv")
            fields, rows = read_table(path, common+["track", "level", "variant_class", "N_variants", "F_isolated", "isolated_FER"])
            if any(canonical_scope(row["track"]) != scope for row in rows):
                raise ValueError("Track/file mismatch in " + str(path))
            sources.append(path)
            flip_fields = list(dict.fromkeys(flip_fields+fields))
            wide_flip.extend(filter_rows(rows, path, "track", args, excluded))
        broad = ["SNP", "INDEL", "SV"]+(["OTHER_SMALL"] if args.include_other_small else [])
        observed = {r["variant_class"] for r in wide_flip if r["level"] == args.sv_level}
        sv_classes = list(dict.fromkeys(args.sv_classes)) if args.sv_classes else (["INS", "DEL", "OTHER"] if args.sv_level == "sv_class" else sorted(observed))
        if not sv_classes:
            raise ValueError("No classes found for --sv-level " + args.sv_level)
        if args.sv_classes and set(sv_classes)-observed:
            raise ValueError("Requested SV class(es) unavailable: " + ", ".join(sorted(set(sv_classes)-observed)))
        definitions = [("broad", "broad", c) for c in broad]+[("SV_classes", args.sv_level, c) for c in sv_classes]
        selected = {(level, category): panel for panel, level, category in definitions}
        for row in wide_flip:
            key = row["level"], row["variant_class"]
            if key in selected:
                records.append(point_record(row, canonical_scope(row["track"]), selected[key], "isolated_FER", *key,
                    count(row, "F_isolated"), count(row, "N_variants"), args.summary_dir/(row["track"]+".individual.flip.tsv")))
        write_table(args.outdir/"isolated_FER.plot_data.tsv", flip_fields, wide_flip)
    else:
        definitions = []

    audit = list(excluded)
    for record in records:
        audit.append(dict(record, status="INCLUDED" if record["rate_fraction"] is not None else "EXCLUDED",
                          reason="evaluable individual" if record["rate_fraction"] is not None else "ZERO_DENOMINATOR"))
    write_table(args.outdir/"plot_excluded_coverage.tsv", AUDIT_FIELDS, excluded)
    write_table(args.outdir/"plot_audit.tsv", AUDIT_FIELDS, audit)
    summaries, summary_map = [], {}
    for scope in args.scopes:
        categories = [("rates", metric, "overall", "ALL") for metric in args.metrics] if "serfer" in args.plots else []
        categories += [(panel, "isolated_FER", level, category) for panel, level, category in definitions]
        for panel, metric, level, category in categories:
            subset = [r for r in records if (r["scope"], r["row_panel"], r["metric"], r["level"], r["variant_class"]) == (scope, panel, metric, level, category)]
            item = dict(plot_kind="serfer" if panel == "rates" else "isolated", scope=scope, row_panel=panel,
                metric=metric, level=level, variant_class=category, method="statistical", label=args.label,
                color=args.color, **describe(subset, args))
            summaries.append(item)
            summary_map[(scope, panel, metric, category)] = item
    write_table(args.outdir/"plot_summary.tsv", SUMMARY_FIELDS, summaries)
    for kind, metric_names in (("ser_fer", set(args.metrics)), ("isolated_FER", {"isolated_FER"})):
        if (kind == "ser_fer" and "serfer" in args.plots) or (kind == "isolated_FER" and "isolated" in args.plots):
            write_table(args.outdir/(kind+".individuals_used.tsv"), USED_FIELDS,
                        [r for r in records if r["metric"] in metric_names and r["rate_fraction"] is not None])
    if not any(s["n_samples"] for s in summaries):
        raise ValueError("No evaluable individuals; inspect plot_audit.tsv and chromosome coverage")

    set_style(args.font_size)
    figures = []
    for scope in args.scopes:
        if "serfer" in args.plots:
            size = args.ser_size or [max(4.3, len(args.metrics)*1.35+1.0), 4.5]
            fig, ax = plt.subplots(figsize=size)
            fig.subplots_adjust(left=.15 if len(args.metrics) > 2 else .20, right=.98, bottom=.25, top=.76)
            entries = [(METRICS[m][0], summary_map[(scope, "rates", m, "ALL")]) for m in args.metrics]
            draw_axis(ax, entries, args, "Phasing disagreement rate (%)", args.ser_ymax)
            decorate(fig, scope, args, False, any(s["interval_clipped"] for _, s in entries))
            save_figure(fig, args.outdir, "ser_fer.assembly."+scope, ["all selected rates on one axis"], figures)
        if "isolated" in args.plots:
            fig, axes = plt.subplots(2, 1, figsize=args.flip_size, squeeze=False)
            fig.subplots_adjust(left=.18, right=.98, bottom=.14, top=.84, hspace=.68)
            entries_by_row = [[("Indel" if c == "INDEL" else c, summary_map[(scope, panel, "isolated_FER", c)])
                for p, _, c in definitions if p == panel] for panel in ("broad", "SV_classes")]
            ymax = args.flip_ymax
            if args.flip_share_y and ymax is None:
                ymax = max([s["interval_high_plot_pct"] for entries in entries_by_row for _, s in entries if s["n_samples"]] or [.01])*1.12
            for i, entries in enumerate(entries_by_row):
                draw_axis(axes[i, 0], entries, args, "Isolated flip rate (%)", ymax)
                axes[i, 0].text(-.16, 1.03, chr(ord("a")+i), transform=axes[i, 0].transAxes,
                    fontsize=args.font_size+2, fontweight="bold", ha="left", va="bottom")
            decorate(fig, scope, args, True, any(s["interval_clipped"] for entries in entries_by_row for _, s in entries))
            save_figure(fig, args.outdir, "isolated_FER.assembly."+scope,
                ["broad: "+", ".join(broad), args.sv_level+": "+", ".join(sv_classes)], figures)

    manifest = dict(version=VERSION, scopes=args.scopes, metrics=args.metrics if "serfer" in args.plots else [],
        plots=args.plots, reference_mode="assembly", method="statistical", label=args.label, color=args.color,
        palette=PALETTE, errorbar=args.errorbar, include_partial=args.include_partial,
        min_chromosomes=args.min_chromosomes, sv_level=args.sv_level, figures=figures,
        sources=[dict(path=str(path.resolve()), sha256=hashlib.sha256(path.read_bytes()).hexdigest()) for path in sources])
    (args.outdir/"plot_manifest.json").write_text(json.dumps(manifest, indent=2)+"\n", encoding="utf-8")
    (args.outdir/"FIGURE_NOTES.txt").write_text(
        "Each observation is one individual's existing cross-chromosome rate, recomputed from the supplied counts.\n"
        "Dots show the unweighted mean of individual rates; error bars are sample SD or the t-based CI of that mean.\n"
        "Pooled-count rates are reported separately in plot_summary.tsv; they are not the plotted means.\n"
        "S=all switches, s=nonflip switches, F=WhatsHap flips, N=covered variants, P=assessed pairs, H=blockwise Hamming.\n"
        "SER=S/P; nonflip_SER=s/P; FER=F/N; switchflip_event_rate=(s+F)/P; Hamming_rate=H/N. S=s+2F.\n"
        "isolated_FER=F_isolated/N_variants within each variant category; N_interior is not its denominator.\n"
        "Upper row: broad SNP/Indel/SV; lower row: SV classes from exactly one selected classification level.\n"
        "Axes show percentages and remain linear; rate_fraction columns remain fractions.\n"
        "Default requires COMPLETE coverage of the chromosomes requested upstream; zero denominators stay NA.\n"
        "Each selected site set is drawn separately; no subtraction, pooling or event reassignment across sets occurs.\n"
        "These are assembly-relative comparisons conditional on the assembly scaffold. Assembly is the reference.\n"
        "Only the statistical estimate method is present; no between-method tests are performed.\n"
        "The same study color palette is used across the phasing comparisons.\n", encoding="utf-8")
    print("Plots and source tables: " + str(args.outdir))
    return 0

if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, KeyError) as exc:
        print("ERROR: " + str(exc), file=sys.stderr)
        sys.exit(1)
