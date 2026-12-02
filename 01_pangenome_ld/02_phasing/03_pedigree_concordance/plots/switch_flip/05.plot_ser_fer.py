#!/usr/bin/env python3
"""Plot per-individual non-flip switch rates and flips per covered marker."""
import argparse
import sys
from pathlib import Path

from phasing_plot_common import METHODS, TRACKS, count, number, options, prepare, read_tsv, render, select_scopes, track_name

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--summary", type=Path, help="One same-mode summary TSV from summarize_pairwise.awk")
    inputs.add_argument("--summary-dir", type=Path, help="Directory of per-individual summary TSVs, e.g. 2.ser_fer_full")
    parser.add_argument("--pattern", default="*.autosomes.SER_FER.tsv",
                        help="Filename glob used with --summary-dir (default: *.autosomes.SER_FER.tsv)")
    options(parser)
    args = parser.parse_args()
    args.methods = tuple(method for method in METHODS if method in args.methods)
    paths = [args.summary] if args.summary is not None else sorted(args.summary_dir.glob(args.pattern))
    if not paths:
        raise ValueError("No summary files matched " + str(args.summary_dir / args.pattern))
    records = []
    available = set()
    for row in (row for path in paths for row in read_tsv(path)):
        track = track_name(row.get("scope", row.get("track", "")))
        method = row.get("method", "").strip()
        if track not in TRACKS or method not in args.methods:
            continue
        if row.get("reference_mode", args.mode) != args.mode:
            continue
        available.add(track)
        if args.scopes is not None and track not in args.scopes:
            continue
        sample = row["sample"]
        nchr = count(row["n_chromosomes"], "n_chromosomes")
        for category, rate_field, numerator_field, denominator_field in (
            ("nonflip_SER", "nonflip_SER", "nonflip_switches", "P_pairs"),
            ("FER", "FER_per_variant", "F_flips", "N_variants"),
        ):
            numerator = count(row[numerator_field], numerator_field)
            denominator = count(row[denominator_field], denominator_field)
            rate = numerator / denominator if denominator else None
            supplied = number(row.get(rate_field))
            if rate is not None and supplied is not None and abs(rate - supplied) > 1e-9:
                raise ValueError("Rate/count mismatch for {} {} {} {}".format(sample, track, method, rate_field))
            records.append(dict(sample=sample, reference_mode=args.mode, track=track, method=method, panel="errors",
                                category=category, numerator=numerator, denominator=denominator, rate=rate,
                                n_chromosomes=nchr, chromosomes=""))
    args.scopes = select_scopes(args.scopes, available)
    definitions = [("errors", "nonflip_SER", "Non-flip switch"), ("errors", "FER", "Flip")]
    data, used, audit = prepare(records, definitions, args.min_chromosomes, args.scopes, args.methods)
    render("nonflip_SER_FER", [("errors", "Pedigree phase discordance (%)")], definitions, data, used, audit, args)

if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError) as exc:
        print("ERROR: " + str(exc), file=sys.stderr)
        sys.exit(1)
