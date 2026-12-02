#!/usr/bin/env python3
"""Plot per-individual blockwise Hamming disagreement by variant class."""
import argparse
import sys
from pathlib import Path

from phasing_plot_common import METHODS, TRACKS, count, number, options, prepare, read_tsv, render, select_scopes, track_name

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary-dir", type=Path, required=True,
                        help="04 output directory containing <SCOPE>.individual.discordance.tsv")
    options(parser)
    args = parser.parse_args()
    args.methods = tuple(method for method in METHODS if method in args.methods)
    records = []
    selected = {("broad", c) for c in ("SNP", "INDEL", "SV")} | {("sv_class", c) for c in ("INS", "DEL", "OTHER")}
    available = [track for track in TRACKS if (args.summary_dir / (track + ".individual.discordance.tsv")).is_file()]
    args.scopes = select_scopes(args.scopes, available)
    for track in args.scopes:
        path = args.summary_dir / (track + ".individual.discordance.tsv")
        for row in read_tsv(path):
            if row["reference_mode"] != args.mode or row["method"] not in args.methods:
                continue
            level, category = row["level"], row["variant_class"]
            if (level, category) not in selected:
                continue
            if track_name(row["track"]) != track:
                raise ValueError("Track mismatch in " + str(path))
            if row.get("metric") != "reference_relative_block_hamming_concordance" or row.get("scope") != "all_common_blocks":
                raise ValueError("Expected the v2.1 full matched-benchmark discordance metric")
            numerator = count(row["n_discordant"], "n_discordant")
            denominator = count(row["n_scored"], "n_scored")
            rate = numerator / denominator if denominator else None
            supplied = number(row.get("discordance"))
            if rate is not None and supplied is not None and abs(rate - supplied) > 1e-9:
                raise ValueError("Discordance/count mismatch in " + str(path))
            records.append(dict(sample=row["sample"], reference_mode=args.mode, track=track, method=row["method"],
                                panel=level, category=category, numerator=numerator, denominator=denominator, rate=rate,
                                n_chromosomes=count(row["n_chromosomes"], "n_chromosomes"),
                                chromosomes=row.get("chromosomes", "")))
    definitions = [("broad", c, c) for c in ("SNP", "INDEL", "SV")] + [("sv_class", c, c) for c in ("INS", "DEL", "OTHER")]
    data, used, audit = prepare(records, definitions, args.min_chromosomes, args.scopes, args.methods)
    render("discordance", [("broad", "Phasing discordance (%)"), ("sv_class", "Phasing discordance (%)")],
           definitions, data, used, audit, args)

if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError) as exc:
        print("ERROR: " + str(exc), file=sys.stderr)
        sys.exit(1)
