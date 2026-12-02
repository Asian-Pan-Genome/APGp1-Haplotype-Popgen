#!/usr/bin/env python3
"""Create exact-allele membership catalogues and describe input genotype calls."""
import argparse
import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path
VERSION = "assembly-scaffold-1.0.0"

def allele_case(a):
    if re.fullmatch(r"[ACGTNacgtn.]+", a):
        return a.upper()
    if a.startswith("<"):
        return a
    if "[" in a or "]" in a:
        inside, result = False, []
        for part in re.split(r"([\[\]])", a):
            if part in ("[", "]"):
                inside = not inside
                result.append(part)
            else:
                result.append(part if inside else part.upper())
        return "".join(result)
    return a

def sites(a):
    import pysam
    counts = Counter()
    with pysam.VariantFile(a.input) as source:
        header = pysam.VariantHeader()
        if a.chrom not in source.header.contigs:
            raise ValueError("Contig absent: " + a.chrom)
        length = source.header.contigs[a.chrom].length
        header.contigs.add(a.chrom, **({"length": length} if length else {}))
        header.add_line('##INFO=<ID=END,Number=1,Type=Integer,Description="End position">')
        with pysam.VariantFile(a.output, "wb", header=header) as out:
            previous, group = None, set()
            def flush(pos, alleles):
                for ref, alt in sorted(alleles):
                    out.write(out.new_record(contig=a.chrom, start=pos-1,
                              stop=pos-1+len(ref), alleles=(ref, alt)))
            for rec in source.fetch(a.chrom):
                if previous is not None and rec.pos < previous:
                    raise ValueError("Input not sorted")
                if previous is not None and rec.pos != previous:
                    flush(previous, group)
                    group = set()
                previous = rec.pos
                counts["input_records"] += 1
                for alt in rec.alts or ():
                    key = allele_case(rec.ref), allele_case(alt)
                    counts["expanded_alleles"] += 1
                    if key in group:
                        counts["duplicate_membership_copies_collapsed"] += 1
                    else:
                        counts["unique_alleles"] += 1
                        group.add(key)
            if previous is not None:
                flush(previous, group)
    Path(a.report).write_text(json.dumps(dict(counts), indent=2) + "\n")

def calls(a):
    import pysam
    c = Counter()
    with pysam.VariantFile(a.input) as source:
        if len(source.header.samples) != 1:
            raise ValueError("Call QC requires a single-sample BCF")
        sample = next(iter(source.header.samples))
        for rec in source:
            c["n_records"] += 1
            call = rec.samples[sample]
            gt = call.get("GT") or ()
            if not gt or all(x is None for x in gt):
                c["n_fully_missing_GT"] += 1
            elif any(x is None for x in gt):
                c["n_partially_missing_GT"] += 1
            elif len(gt) != 2:
                c["n_non_diploid_GT"] += 1
            elif sorted(gt) == [0, 1]:
                c["n_phased_het" if call.phased else "n_unphased_het"] += 1
                if call.phased and call.get("PS") is None:
                    c["n_phased_het_missing_PS"] += 1
            else:
                c["n_complete_other_GT"] += 1
    fields = ["n_records", "n_fully_missing_GT", "n_partially_missing_GT",
              "n_non_diploid_GT", "n_complete_other_GT", "n_unphased_het",
              "n_phased_het", "n_phased_het_missing_PS"]
    with open(a.report, "w", newline="") as handle:
        w = csv.writer(handle, delimiter="\t", lineterminator="\n")
        w.writerow(["metric", "value"])
        w.writerows((k, c[k]) for k in fields)
    if a.missing_ps == "error" and c["n_phased_het_missing_PS"]:
        raise ValueError("Phased hets lack PS. Use MISSING_PS=chromosome only for ligated chromosome-wide phase.")

def manifest(a):
    inputs = {}
    for name, value in zip(("reference", "estimate", "scaffold", "panel"), a.files):
        p = Path(value).resolve()
        stat = p.stat()
        inputs[name] = dict(path=str(p), size=stat.st_size, mtime_ns=stat.st_mtime_ns)
    data = dict(version=VERSION, chrom=a.chrom, missing_ps=a.missing_ps,
                duplicate_policy="exclude-all-duplicated-POS-before-GT-filter", inputs=inputs)
    p = Path(a.output)
    p.write_text(json.dumps(data, indent=2) + "\n")

def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    s = sub.add_parser("sites")
    s.add_argument("--input", required=True)
    s.add_argument("--chrom", required=True)
    s.add_argument("--output", required=True)
    s.add_argument("--report", required=True)
    c = sub.add_parser("calls")
    c.add_argument("--input", required=True)
    c.add_argument("--report", required=True)
    c.add_argument("--missing-ps", choices=["error", "chromosome"], required=True)
    m = sub.add_parser("manifest")
    m.add_argument("--files", nargs=4, required=True)
    m.add_argument("--chrom", required=True)
    m.add_argument("--missing-ps", required=True)
    m.add_argument("--output", required=True)
    a = p.parse_args()
    {"sites": sites, "calls": calls, "manifest": manifest}[a.action](a)

if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError) as exc:
        print("ERROR: " + str(exc), file=sys.stderr)
        sys.exit(2)
