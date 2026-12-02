#!/usr/bin/env python3
"""Sum chromosome-level blockwise phase disagreements within each individual.

Reads completed classification tables and QC summaries. Rates use summed
counts and denominators; incomplete chromosome coverage is reported."""

import argparse
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

METHODS = {
    "ALL": ("assembly", "plain", "panel_scaffold"),
    "IN_PANEL": ("assembly", "plain", "panel_scaffold", "panel_only"),
}
COUNTS = ("n_target_rows", "n_concordant", "n_discordant", "n_scored", "n_excluded")
BASE_CLASSES = (("overall", "ALL"), ("broad", "SNP"), ("broad", "INDEL"),
                ("broad", "SV"), ("broad", "OTHER_SMALL"),
                ("sv_class", "DEL"), ("sv_class", "INS"), ("sv_class", "OTHER"))
METRIC = "reference_relative_block_hamming_concordance"
SCOPE = "all_common_blocks"
FIELDS = ["sample", "reference_mode", "track", "method", "metric", "scope", "level", "variant_class",
          "n_chromosomes", "n_expected_chromosomes", "chromosomes", "missing_chromosomes", "chromosome_coverage",
          *COUNTS, "concordance", "discordance", "discordance_pct"]
AUDIT_FIELDS = ["sample", "reference_mode", "chrom", "track", "method", "status", "detail", "source"]

def write_tsv(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

def read_classification(path, sample, chrom):
    qc_path = path.with_name(path.name.replace("whatshap_classes.tsv", "whatshap_qc.json"))
    if not path.is_file():
        raise ValueError("classification table missing")
    if not qc_path.is_file():
        raise ValueError("QC JSON missing")
    with qc_path.open() as handle:
        qc = json.load(handle)
    if qc.get("qc_status") != "PASS":
        raise ValueError("QC is not PASS: " + "; ".join(map(str, qc.get("problems", []))))
    if (qc.get("sample"), qc.get("chrom"), qc.get("metric"), qc.get("scope")) != (sample, chrom, METRIC, SCOPE):
        raise ValueError("QC metadata does not match the sample/chromosome/full matched benchmark")
    result = {}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"sample", "chrom", "metric", "scope", "level", "variant_class", *COUNTS}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("classification table is missing required columns")
        for row in reader:
            if (row["sample"], row["chrom"], row["metric"], row["scope"]) != (sample, chrom, METRIC, SCOPE):
                raise ValueError("classification row metadata mismatch")
            key = (row["level"], row["variant_class"])
            if key in result:
                raise ValueError("duplicate classification row: " + repr(key))
            counts = tuple(int(row[name]) for name in COUNTS)
            target, concordant, discordant, scored, excluded = counts
            if min(counts) < 0 or scored != concordant + discordant or target != scored + excluded:
                raise ValueError("invalid classification count accounting: " + repr(key))
            result[key] = counts
    if ("overall", "ALL") not in result or result[("overall", "ALL")][3] == 0:
        raise ValueError("no scored overall row")
    return result

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("root", type=Path, help="Results root, mode directory, chromosome directory or sample directory")
    parser.add_argument("-o", "--outdir", type=Path, default=Path("discordance_summary"))
    parser.add_argument("--chromosomes", nargs="+", default=["chr" + str(i) for i in range(1, 23)],
                        help="Expected chromosomes, space-separated; default chr1..chr22")
    args = parser.parse_args()
    if not args.root.is_dir():
        parser.error("input root is not a directory")
    expected = list(dict.fromkeys(args.chromosomes))
    wanted = set(expected)
    runs = {}
    for info in sorted(args.root.rglob("run_info.tsv")):
        with info.open(newline="") as handle:
            meta = {row[0]: row[1] for row in csv.reader(handle, delimiter="\t") if len(row) >= 2}
        sample, mode, chrom = (meta.get(k, "") for k in ("sample", "reference_mode", "chromosome"))
        if not sample or mode not in {"strict", "joint"} or not chrom:
            parser.error("invalid run_info.tsv: " + str(info))
        if chrom not in wanted:
            continue
        key = (mode, sample, chrom)
        if key in runs:
            parser.error("duplicate sample/mode/chromosome inputs; use a narrower root: " + str(info))
        runs[key] = info.parent
    if not runs:
        parser.error("no run_info.tsv for the requested chromosomes under " + str(args.root))

    totals = defaultdict(lambda: [0] * len(COUNTS))
    accepted = defaultdict(set)
    classes = defaultdict(lambda: set(BASE_CLASSES))
    individuals = sorted({(mode, sample) for mode, sample, chrom in runs})
    audit = []
    included_groups = 0
    for (mode, sample, chrom), directory in sorted(runs.items()):
        for track, methods in METHODS.items():
            # Track names in the shipped workflow are ALL and IN_PANEL.
            group = directory / track
            paths = {method: group / (method + ".classification.whatshap_classes.tsv") for method in methods}
            error = None
            if not (directory / "DISCORDANCE.complete").is_file():
                error = "INCOMPLETE_STAGE: DISCORDANCE.complete missing"
            elif (group / "NO_ASSESSABLE_PAIRS.txt").is_file():
                error = "NO_ASSESSABLE_PAIRS"
            tables = {}
            if error is None:
                for method in methods:
                    try:
                        tables[method] = read_classification(paths[method], sample, chrom)
                    except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
                        error = method + ": " + str(exc)
                        break
            if error is None:
                denominators = [
                    {key: (v[0], v[3], v[4]) for key, v in tables[method].items() if any(v)}
                    for method in methods
                ]
                if any(d != denominators[0] for d in denominators[1:]):
                    error = "CLASS_DENOMINATOR_MISMATCH across methods"
            for method in methods:
                audit.append(dict(sample=sample, reference_mode=mode, chrom=chrom, track=track, method=method,
                                  status="SKIPPED" if error else "INCLUDED", detail=error or "QC_PASS",
                                  source=str(paths[method].resolve())))
            if error:
                continue
            included_groups += 1
            for method, table in tables.items():
                base = (mode, sample, track, method)
                accepted[base].add(chrom)
                classes[(mode, sample, track)].update(table)
                for category, values in table.items():
                    acc = totals[base + category]
                    for i, value in enumerate(values):
                        acc[i] += value

    output_rows = {track: [] for track in METHODS}
    for mode, sample in individuals:
        for track, methods in METHODS.items():
            categories = sorted(classes[(mode, sample, track)],
                                key=lambda k: ({"overall": 0, "broad": 1, "sv_class": 2, "sv_type": 3}.get(k[0], 9), k[1]))
            for method in methods:
                base = (mode, sample, track, method)
                observed = [chrom for chrom in expected if chrom in accepted[base]]
                missing = [chrom for chrom in expected if chrom not in accepted[base]]
                coverage = "NO_DATA" if not observed else ("PARTIAL" if missing else "COMPLETE")
                for level, category in categories:
                    values = totals[base + (level, category)]
                    scored = values[3]
                    row = dict(sample=sample, reference_mode=mode, track=track, method=method,
                               metric=METRIC, scope=SCOPE, level=level, variant_class=category,
                               n_chromosomes=len(observed), n_expected_chromosomes=len(expected),
                               chromosomes=",".join(observed) or ".", missing_chromosomes=",".join(missing) or ".",
                               chromosome_coverage=coverage,
                               concordance=format(values[1] / scored, ".12g") if scored else "NA",
                               discordance=format(values[2] / scored, ".12g") if scored else "NA",
                               discordance_pct=format(100 * values[2] / scored, ".12g") if scored else "NA")
                    row.update(zip(COUNTS, values))
                    output_rows[track].append(row)

    args.outdir.mkdir(parents=True, exist_ok=True)
    for track, rows in output_rows.items():
        write_tsv(args.outdir / (track + ".individual.discordance.tsv"), FIELDS, rows)
    overall = [row for rows in output_rows.values() for row in rows if row["level"] == "overall"]
    write_tsv(args.outdir / "individual.overall.discordance.tsv", FIELDS, overall)
    write_tsv(args.outdir / "input.audit.tsv", AUDIT_FIELDS, audit)
    print("Individuals: {}; included sample/chromosome/track groups: {}".format(len(individuals), included_groups), file=sys.stderr)
    print("Skipped input groups: {}; inspect input.audit.tsv and chromosome_coverage".format(len(runs) * len(METHODS) - included_groups), file=sys.stderr)
    print("Output: " + str(args.outdir.resolve()), file=sys.stderr)
    return 0 if included_groups else 1

if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, csv.Error) as exc:
        print("ERROR: " + str(exc), file=sys.stderr)
        sys.exit(1)
