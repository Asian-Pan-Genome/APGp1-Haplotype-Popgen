#!/usr/bin/env python3
"""Plot three-replicate PanGenie controlled-panel summaries from tar.gz.

Only unfiltered results are accepted.  The main figure is a 2 x 3 grid whose
rows are panel-size and ancestry-composition effects and whose columns are the
three primary metrics.  Each stratified PDF contains three vertically stacked
large subfigures (one per metric), and each large subfigure contains the same
2 x 3 effect-by-stratum grid.

Each trajectory represents one held-out individual.  Its point is the mean
across panel replicates and its vertical bar spans the replicate minimum and
maximum.  Color and marker shape jointly encode ancestry (orange circles for
EAS, blue x markers for non-EAS); no ancestry-group mean line is drawn.
"""

from __future__ import annotations

import argparse
import csv
import io
import math
import re
import statistics
import tarfile
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, PercentFormatter


plt.rcParams["font.family"] = "Arial"
plt.rcParams["font.weight"] = "normal"
plt.rcParams["axes.titleweight"] = "normal"
plt.rcParams["axes.labelweight"] = "normal"
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["mathtext.fontset"] = "custom"
plt.rcParams["mathtext.rm"] = "Arial"
plt.rcParams["mathtext.it"] = "Arial:italic"
plt.rcParams["mathtext.bf"] = "Arial:bold"
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["text.color"] = "#000000"
plt.rcParams["axes.labelcolor"] = "#000000"
plt.rcParams["axes.titlecolor"] = "#000000"
plt.rcParams["xtick.color"] = "#000000"
plt.rcParams["ytick.color"] = "#000000"
plt.rcParams["figure.facecolor"] = "#FFFFFF"
plt.rcParams["axes.facecolor"] = "#FFFFFF"
plt.rcParams["lines.linewidth"] = 0.5
plt.rcParams["axes.linewidth"] = 0.5
plt.rcParams["xtick.major.width"] = 0.5
plt.rcParams["ytick.major.width"] = 0.5
plt.rcParams["patch.linewidth"] = 0.5


PANELS_BY_EFFECT = {
    "Panel-size effect": ("BAL40", "BAL100", "BAL160"),
    "Ancestry-composition effect": ("EAS20", "BAL100", "EAS80"),
}
EXPECTED_PANELS = {panel for panels in PANELS_BY_EFFECT.values() for panel in panels}
METRICS = {
    "representation_rate": "Representation rate",
    "exact_recovery": "Exact recovery",
    "nonref_f1": "Non-reference F1",
}
ANCESTRY_STYLE = {
    "EAS": {"color": "#D55E00", "marker": "o", "label": "EAS held-outs"},
    "non-EAS": {
        "color": "#0072B2",
        "marker": "x",
        "label": "non-EAS held-outs",
    },
}
STRATIFICATIONS = {
    "sv_class": (
        ("DEL", "DEL"),
        ("INS", "INS"),
        ("COMPLEX", "COMPLEX"),
    ),
    "af_bin": (
        ("rare_<1%", "Rare (<1%)"),
        ("low_frequency_1-<5%", "Low frequency (1–<5%)"),
        ("common_>=5%", "Common (≥5%)"),
    ),
    "genomic_context": (
        ("Easy", "Easy"),
        ("Low_mappability_and_SegDup", "Low mappability +\nsegmental duplication"),
        ("Other_difficult", "Other difficult"),
    ),
}
FILENAME_RE = re.compile(
    r"^(?P<sample>.*?)\.(?P<panel>BAL40|BAL100|BAL160|EAS20|EAS80)\."
    r"rep(?P<replicate>\d+)\.summary\.tsv$"
)


class PlotInputError(RuntimeError):
    """Raised when the input cannot support the requested figures."""


@dataclass(frozen=True)
class SummaryRow:
    sample: str
    ancestry: str
    panel: str
    replicate: str
    stratum_type: str
    stratum_value: str
    values: dict[str, float]


LookupKey = tuple[str, str, str, str, str]


def require_arial() -> Path:
    try:
        path = Path(font_manager.findfont("Arial", fallback_to_default=False))
    except ValueError as exc:
        raise PlotInputError("Arial is unavailable; refusing to substitute another font") from exc
    if not path.is_file():
        raise PlotInputError(f"Arial font path does not exist: {path}")
    return path


def parse_metric(raw: str, field: str, member: str, line_number: int) -> float:
    if raw == "NA":
        raise PlotInputError(f"{field} is NA at {member}:{line_number}")
    try:
        value = float(raw)
    except ValueError as exc:
        raise PlotInputError(f"Invalid {field} at {member}:{line_number}: {raw!r}") from exc
    if not math.isfinite(value) or not 0.0 <= value <= 1.0:
        raise PlotInputError(f"{field} outside [0,1] at {member}:{line_number}: {value}")
    return value


def load_rows(
    archive: Path, replicates: Sequence[str], filter_name: str
) -> list[SummaryRow]:
    required_columns = {
        "sample",
        "ancestry",
        "panel",
        "replicate",
        "filter",
        "stratum_type",
        "stratum_value",
        *METRICS,
    }
    rows: list[SummaryRow] = []
    file_combinations: Counter[tuple[str, str, str]] = Counter()
    requested_replicates = set(replicates)

    with tarfile.open(archive, "r:gz") as handle:
        members = [member for member in handle.getmembers() if member.isfile()]
        if not members:
            raise PlotInputError(f"Archive contains no files: {archive}")
        for member in members:
            match = FILENAME_RE.match(Path(member.name).name)
            if match is None:
                raise PlotInputError(f"Unexpected archive member name: {member.name}")
            content = handle.extractfile(member)
            if content is None:
                raise PlotInputError(f"Cannot read archive member: {member.name}")
            reader = csv.DictReader(
                io.StringIO(content.read().decode("utf-8-sig")), delimiter="\t"
            )
            if reader.fieldnames is None or not required_columns.issubset(reader.fieldnames):
                missing = sorted(required_columns - set(reader.fieldnames or []))
                raise PlotInputError(f"Missing columns in {member.name}: {missing}")
            member_rows = list(reader)
            if len(member_rows) != 20:
                raise PlotInputError(
                    f"Expected 20 rows in {member.name}; observed {len(member_rows)}"
                )
            file_key = (match["sample"], match["panel"], match["replicate"])
            file_combinations[file_key] += 1
            for line_number, raw in enumerate(member_rows, start=2):
                if (
                    raw["sample"] != match["sample"]
                    or raw["panel"] != match["panel"]
                    or raw["replicate"] != match["replicate"]
                ):
                    raise PlotInputError(
                        f"Filename/content mismatch at {member.name}:{line_number}"
                    )
                if raw["replicate"] not in requested_replicates or raw["filter"] != filter_name:
                    continue
                rows.append(
                    SummaryRow(
                        sample=raw["sample"],
                        ancestry=raw["ancestry"],
                        panel=raw["panel"],
                        replicate=raw["replicate"],
                        stratum_type=raw["stratum_type"],
                        stratum_value=raw["stratum_value"],
                        values={
                            metric: parse_metric(
                                raw[metric], metric, member.name, line_number
                            )
                            for metric in METRICS
                        },
                    )
                )

    duplicates = [key for key, count in file_combinations.items() if count != 1]
    if duplicates:
        raise PlotInputError(f"Duplicate archive files: {sorted(duplicates)}")
    selected_files = {
        key for key in file_combinations if key[2] in requested_replicates
    }
    samples = sorted({sample for sample, _, _ in selected_files})
    expected = {
        (sample, panel, replicate)
        for sample in samples
        for panel in EXPECTED_PANELS
        for replicate in replicates
    }
    if selected_files != expected:
        missing = sorted(expected - selected_files)
        extra = sorted(selected_files - expected)
        raise PlotInputError(
            f"Incomplete sample×panel×replicate design; missing={missing}, extra={extra}"
        )
    if len(samples) != 20:
        raise PlotInputError(f"Expected 20 held-out samples; observed {len(samples)}")

    ancestry_by_sample: dict[str, set[str]] = {}
    for row in rows:
        ancestry_by_sample.setdefault(row.sample, set()).add(row.ancestry)
    if any(len(values) != 1 for values in ancestry_by_sample.values()):
        raise PlotInputError("A sample has inconsistent ancestry labels")
    ancestry_counts = Counter(next(iter(values)) for values in ancestry_by_sample.values())
    if ancestry_counts != Counter({"EAS": 10, "non-EAS": 10}):
        raise PlotInputError(
            f"Expected 10 EAS and 10 non-EAS samples; observed {ancestry_counts}"
        )
    return rows


def make_lookup(
    rows: Iterable[SummaryRow],
) -> tuple[dict[LookupKey, SummaryRow], dict[str, str]]:
    lookup: dict[LookupKey, SummaryRow] = {}
    ancestry_by_sample: dict[str, str] = {}
    for row in rows:
        key = (
            row.sample,
            row.panel,
            row.replicate,
            row.stratum_type,
            row.stratum_value,
        )
        if key in lookup:
            raise PlotInputError(f"Duplicate summary row: {key}")
        lookup[key] = row
        ancestry_by_sample[row.sample] = row.ancestry
    return lookup, ancestry_by_sample


def raw_values_for(
    lookup: dict[LookupKey, SummaryRow],
    panels: Iterable[str],
    stratum_type: str,
    stratum_value: str,
    metrics: Iterable[str],
) -> list[float]:
    panel_set = set(panels)
    metric_list = list(metrics)
    return [
        row.values[metric]
        for (_, panel, _, current_type, current_value), row in lookup.items()
        if panel in panel_set
        and current_type == stratum_type
        and current_value == stratum_value
        for metric in metric_list
    ]


def sample_replicate_summary(
    lookup: dict[LookupKey, SummaryRow],
    sample: str,
    panel: str,
    replicates: Sequence[str],
    stratum_type: str,
    stratum_value: str,
    metric: str,
) -> tuple[float, float, float]:
    values = [
        lookup[(sample, panel, replicate, stratum_type, stratum_value)].values[metric]
        for replicate in replicates
    ]
    return statistics.fmean(values), min(values), max(values)


def padded_limits(values: Sequence[float]) -> tuple[float, float]:
    if not values:
        raise PlotInputError("Cannot determine y limits from an empty value set")
    minimum = min(values)
    maximum = max(values)
    padding = max((maximum - minimum) * 0.08, 0.005)
    lower = max(0.0, math.floor((minimum - padding) * 100) / 100)
    upper = min(1.0, math.ceil((maximum + padding) * 100) / 100)
    if upper <= lower:
        lower = max(0.0, lower - 0.01)
        upper = min(1.0, upper + 0.01)
    return lower, upper


def style_axis(axis: plt.Axes) -> None:
    axis.grid(False)
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)
    axis.spines["left"].set_color("#000000")
    axis.spines["bottom"].set_color("#000000")
    axis.spines["left"].set_linewidth(0.5)
    axis.spines["bottom"].set_linewidth(0.5)
    axis.tick_params(
        axis="both", colors="#000000", width=0.5, length=3, labelsize=7.5
    )
    axis.yaxis.set_major_locator(MaxNLocator(nbins=5))
    axis.yaxis.set_major_formatter(PercentFormatter(xmax=1.0, decimals=0))


def plot_individual_trajectories(
    axis: plt.Axes,
    lookup: dict[LookupKey, SummaryRow],
    ancestry_by_sample: dict[str, str],
    panels: Sequence[str],
    replicates: Sequence[str],
    stratum_type: str,
    stratum_value: str,
    metric: str,
) -> None:
    x = list(range(len(panels)))
    for ancestry in ANCESTRY_STYLE:
        color = ANCESTRY_STYLE[ancestry]["color"]
        marker = ANCESTRY_STYLE[ancestry]["marker"]
        samples = sorted(
            sample for sample, current in ancestry_by_sample.items() if current == ancestry
        )
        for sample in samples:
            summaries = [
                sample_replicate_summary(
                    lookup,
                    sample,
                    panel,
                    replicates,
                    stratum_type,
                    stratum_value,
                    metric,
                )
                for panel in panels
            ]
            means = [value[0] for value in summaries]
            lower = [max(0.0, value[0] - value[1]) for value in summaries]
            upper = [max(0.0, value[2] - value[0]) for value in summaries]
            axis.errorbar(
                x,
                means,
                yerr=[lower, upper],
                fmt="none",
                ecolor=color,
                elinewidth=0.5,
                capsize=1.3,
                capthick=0.5,
                zorder=1,
            )
            if marker == "o":
                axis.plot(
                    x,
                    means,
                    color=color,
                    linewidth=0.5,
                    marker="o",
                    markersize=2.7,
                    markerfacecolor=color,
                    markeredgecolor="none",
                    markeredgewidth=0,
                    zorder=2,
                )
            else:
                axis.plot(
                    x,
                    means,
                    color=color,
                    linewidth=0.5,
                    marker="x",
                    markersize=3.2,
                    markeredgecolor=color,
                    markeredgewidth=0.5,
                    zorder=2,
                )
    axis.set_xticks(x, panels)
    style_axis(axis)


def ancestry_handles() -> list[Line2D]:
    return [
        Line2D(
            [0],
            [0],
            linestyle="none",
            marker="o",
            markersize=4.0,
            markerfacecolor=ANCESTRY_STYLE["EAS"]["color"],
            markeredgecolor="none",
            markeredgewidth=0,
            label=ANCESTRY_STYLE["EAS"]["label"],
        ),
        Line2D(
            [0],
            [0],
            linestyle="none",
            marker="x",
            markersize=4.3,
            markeredgecolor=ANCESTRY_STYLE["non-EAS"]["color"],
            markeredgewidth=0.5,
            label=ANCESTRY_STYLE["non-EAS"]["label"],
        ),
    ]


def add_panel_labels_and_row_titles(
    figure: plt.Figure, axes: Sequence[Sequence[plt.Axes]]
) -> None:
    for label, axis in zip("abcdef", (axis for row in axes for axis in row)):
        axis.text(
            -0.16,
            1.07,
            label,
            transform=axis.transAxes,
            fontsize=10,
            fontweight="bold",
            color="#000000",
            ha="left",
            va="bottom",
        )
    figure.text(
        0.012,
        0.715,
        "Panel-size effect",
        rotation=90,
        ha="center",
        va="center",
        fontsize=8.5,
        fontweight="normal",
        color="#000000",
    )
    figure.text(
        0.012,
        0.285,
        "Ancestry-composition effect",
        rotation=90,
        ha="center",
        va="center",
        fontsize=8.5,
        fontweight="normal",
        color="#000000",
    )


def add_ancestry_legend(
    axis: plt.Axes,
    loc: str = "upper left",
    bbox_to_anchor: tuple[float, float] = (0.015, 0.985),
) -> plt.Legend:
    legend = axis.legend(
        handles=ancestry_handles(),
        loc=loc,
        bbox_to_anchor=bbox_to_anchor,
        borderaxespad=0,
        frameon=False,
        fontsize=6.3,
        labelcolor="#000000",
        handlelength=1.0,
        handletextpad=0.4,
    )
    legend.set_zorder(10)
    return legend


def save_pdf(figure: plt.Figure, output_path: Path) -> Path:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, bbox_inches="tight")
    plt.close(figure)
    return output_path


def plot_main(
    lookup: dict[LookupKey, SummaryRow],
    ancestry_by_sample: dict[str, str],
    output_dir: Path,
    replicates: Sequence[str],
) -> Path:
    figure, axes_array = plt.subplots(2, 3, figsize=(7.3, 5.0), squeeze=False)
    axes = axes_array.tolist()
    all_panels = [panel for panels in PANELS_BY_EFFECT.values() for panel in panels]
    for column, (metric, metric_label) in enumerate(METRICS.items()):
        limits = padded_limits(
            raw_values_for(lookup, all_panels, "overall", "all", [metric])
        )
        axes[0][column].set_title(
            metric_label, fontsize=9.2, fontweight="normal", pad=9
        )
        for row, panels in enumerate(PANELS_BY_EFFECT.values()):
            axis = axes[row][column]
            plot_individual_trajectories(
                axis,
                lookup,
                ancestry_by_sample,
                panels,
                replicates,
                "overall",
                "all",
                metric,
            )
            axis.set_ylim(limits)
    add_panel_labels_and_row_titles(figure, axes)
    add_ancestry_legend(axes[0][0])
    figure.subplots_adjust(
        left=0.095,
        right=0.99,
        bottom=0.10,
        top=0.91,
        wspace=0.32,
        hspace=0.49,
    )
    replicate_label = "-".join(replicates)
    return save_pdf(
        figure,
        output_dir / f"pangenie_rep{replicate_label}_main_unfiltered.pdf",
    )


def plot_stratification(
    lookup: dict[LookupKey, SummaryRow],
    ancestry_by_sample: dict[str, str],
    output_dir: Path,
    replicates: Sequence[str],
    stratum_type: str,
) -> Path:
    strata = STRATIFICATIONS[stratum_type]
    figure = plt.figure(figsize=(7.3, 12.2))
    grid = figure.add_gridspec(
        8,
        3,
        left=0.12,
        right=0.99,
        bottom=0.035,
        top=0.985,
        wspace=0.20,
        hspace=0.48,
        height_ratios=(1, 1, 0.18, 1, 1, 0.18, 1, 1),
    )
    grid_rows = ((0, 1), (3, 4), (6, 7))
    all_panels = [panel for panels in PANELS_BY_EFFECT.values() for panel in panels]
    axes_by_metric: dict[str, list[list[plt.Axes]]] = {}

    for metric_index, (metric, metric_label) in enumerate(METRICS.items()):
        metric_axes = [
            [figure.add_subplot(grid[grid_row, column]) for column in range(3)]
            for grid_row in grid_rows[metric_index]
        ]
        axes_by_metric[metric] = metric_axes
        all_values: list[float] = []
        for stratum_value, _ in strata:
            all_values.extend(
                raw_values_for(
                    lookup,
                    all_panels,
                    stratum_type,
                    stratum_value,
                    [metric],
                )
            )
        limits = padded_limits(all_values)

        for column, (stratum_value, display_label) in enumerate(strata):
            metric_axes[0][column].set_title(
                display_label, fontsize=9.2, fontweight="normal", pad=8
            )
            for row, panels in enumerate(PANELS_BY_EFFECT.values()):
                axis = metric_axes[row][column]
                plot_individual_trajectories(
                    axis,
                    lookup,
                    ancestry_by_sample,
                    panels,
                    replicates,
                    stratum_type,
                    stratum_value,
                    metric,
                )
                axis.set_ylim(limits)
                axis.tick_params(labelleft=column == 0)

        top_position = metric_axes[0][0].get_position()
        bottom_position = metric_axes[1][0].get_position()
        block_center = (top_position.y1 + bottom_position.y0) / 2
        figure.text(
            0.012,
            block_center,
            metric_label,
            rotation=90,
            ha="center",
            va="center",
            fontsize=8.3,
            fontweight="normal",
            color="#000000",
        )
        for row, effect_label in enumerate(PANELS_BY_EFFECT):
            position = metric_axes[row][0].get_position()
            figure.text(
                0.052,
                (position.y0 + position.y1) / 2,
                effect_label,
                rotation=90,
                ha="center",
                va="center",
                fontsize=7.6,
                fontweight="normal",
                color="#000000",
            )
        figure.text(
            top_position.x0 - 0.055,
            top_position.y1 + 0.014,
            "abc"[metric_index],
            ha="left",
            va="bottom",
            fontsize=10,
            fontweight="bold",
            color="#000000",
        )

    add_ancestry_legend(
        axes_by_metric["representation_rate"][0][0],
        loc="lower right",
        bbox_to_anchor=(0.985, 0.015),
    )
    replicate_label = "-".join(replicates)
    return save_pdf(
        figure,
        output_dir
        / f"pangenie_rep{replicate_label}_{stratum_type}_unfiltered.pdf",
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path, help="summary.tar.gz")
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--replicates", nargs="+", default=["1", "2", "3"])
    parser.add_argument("--filter", default="unfiltered", choices=["unfiltered"])
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        arial = require_arial()
        rows = load_rows(args.input, args.replicates, args.filter)
        lookup, ancestry_by_sample = make_lookup(rows)
        outputs = [
            plot_main(
                lookup,
                ancestry_by_sample,
                args.output_dir,
                args.replicates,
            )
        ]
        outputs.extend(
            plot_stratification(
                lookup,
                ancestry_by_sample,
                args.output_dir,
                args.replicates,
                stratum_type,
            )
            for stratum_type in STRATIFICATIONS
        )
    except (KeyError, OSError, tarfile.TarError, PlotInputError) as exc:
        print(f"ERROR: {exc}", file=__import__("sys").stderr)
        return 2
    print(f"Arial: {arial}")
    print(f"Loaded unfiltered rows: {len(rows)}")
    print(f"Replicates: {','.join(args.replicates)}")
    print(f"Figures: {len(outputs)}; files: {len(outputs)} (PDF only)")
    for path in outputs:
        print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
