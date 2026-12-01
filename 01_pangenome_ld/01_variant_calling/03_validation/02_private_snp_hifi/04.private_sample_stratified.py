#!/usr/bin/env python3
import argparse
import bisect
import csv
import gzip
import glob
import os
from collections import Counter, defaultdict

SUPPORT_DV = {"DV_EXACT_GT", "DV_ALT_GT_DISCORDANT"}
SUPPORT_BAM = {"BAM_ALT_SUPPORTED_GT_COMPATIBLE", "BAM_ALT_SUPPORTED_GT_MISMATCH"}
REFDISC = {"DV_CONFIDENT_REF", "BAM_NO_ALT"}
AMBIG = {"BAM_AMBIGUOUS"}
NONEVAL = {"NON_EVALUABLE"}
DV_GT_EVAL = {"DV_EXACT_GT", "DV_ALT_GT_DISCORDANT", "DV_CONFIDENT_REF"}

CATEGORY_ORDER = [
    "ALL",
    "EASY",
    "DIFFICULT",
    "HOMOPOLYMER",
    "LOWMAPPABILITY",
    "SEGDUP",
    "TANDEMREPEAT",
    "SINGLETON",
    "MAF_LT1",
    "MAF_1_5",
    "MAF_GE5",
]

def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)

class BedIndex:
    def __init__(self, path):
        tmp = defaultdict(list)
        with open_text(path) as f:
            for line in f:
                if not line.strip() or line.startswith("#"):
                    continue
                a = line.rstrip("\n").split("\t")
                if len(a) < 3:
                    continue
                try:
                    start, end = int(a[1]), int(a[2])
                except ValueError:
                    continue
                if end > start:
                    tmp[a[0]].append((start, end))

        self.idx = {}
        for chrom, ivs in tmp.items():
            ivs.sort()
            merged = []
            for start, end in ivs:
                if not merged or start > merged[-1][1]:
                    merged.append([start, end])
                elif end > merged[-1][1]:
                    merged[-1][1] = end
            self.idx[chrom] = ([x[0] for x in merged], [x[1] for x in merged])

    def contains(self, chrom, pos1):
        if chrom not in self.idx:
            return False
        starts, ends = self.idx[chrom]
        p0 = pos1 - 1
        i = bisect.bisect_right(starts, p0) - 1
        return i >= 0 and p0 < ends[i]

def get_categories(row, masks):
    chrom = row["CHROM"]
    pos = int(row["POS"])
    maf = float(row["MAF"])
    mac = int(row["MAC"])

    cats = ["ALL"]

    if masks["EASY"].contains(chrom, pos):
        cats.append("EASY")
    if masks["DIFFICULT"].contains(chrom, pos):
        cats.append("DIFFICULT")
    if masks["HOMOPOLYMER"].contains(chrom, pos):
        cats.append("HOMOPOLYMER")
    if masks["LOWMAP"].contains(chrom, pos):
        cats.append("LOWMAPPABILITY")
    if masks["SEGDUP"].contains(chrom, pos):
        cats.append("SEGDUP")
    if masks["TANDEM"].contains(chrom, pos):
        cats.append("TANDEMREPEAT")

    if mac == 1:
        cats.append("SINGLETON")

    if maf < 0.01:
        cats.append("MAF_LT1")
    elif maf < 0.05:
        cats.append("MAF_1_5")
    else:
        cats.append("MAF_GE5")

    return cats

def update(c, status):
    c["N_PRIVATE_ALT_GENOTYPES"] += 1

    if status in NONEVAL:
        c["NON_EVALUABLE"] += 1
    else:
        c["EVALUABLE"] += 1

    if status in SUPPORT_DV:
        c["DV_RECALLED"] += 1
        c["HIFI_SUPPORTED"] += 1
    elif status in SUPPORT_BAM:
        c["BAM_SUPPORTED"] += 1
        c["HIFI_SUPPORTED"] += 1
    elif status in REFDISC:
        c["REF_DISCORDANT"] += 1
    elif status in AMBIG:
        c["AMBIGUOUS"] += 1

    if status in DV_GT_EVAL:
        c["DV_GT_EVALUABLE"] += 1

    if status == "DV_EXACT_GT":
        c["EXACT_GT"] += 1
    elif status == "DV_ALT_GT_DISCORDANT":
        c["DV_ALT_GT_DISCORDANT"] += 1
    elif status == "BAM_ALT_SUPPORTED_GT_COMPATIBLE":
        c["BAM_GT_COMPATIBLE"] += 1
    elif status == "BAM_ALT_SUPPORTED_GT_MISMATCH":
        c["BAM_GT_MISMATCH"] += 1

def rate(num, den):
    return "." if den == 0 else f"{num / den:.6f}"

ap = argparse.ArgumentParser()
ap.add_argument("--results", required=True)
ap.add_argument("--samples", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--split-dir", default=None)
ap.add_argument("--easy", required=True)
ap.add_argument("--difficult", required=True)
ap.add_argument("--homopolymer", required=True)
ap.add_argument("--lowmap", required=True)
ap.add_argument("--segdup", required=True)
ap.add_argument("--tandem", required=True)
args = ap.parse_args()

samples = [x.strip() for x in open(args.samples) if x.strip()]
if not samples:
    raise SystemExit("ERROR: empty sample list")

masks = {
    "EASY": BedIndex(args.easy),
    "DIFFICULT": BedIndex(args.difficult),
    "HOMOPOLYMER": BedIndex(args.homopolymer),
    "LOWMAP": BedIndex(args.lowmap),
    "SEGDUP": BedIndex(args.segdup),
    "TANDEM": BedIndex(args.tandem),
}

count = defaultdict(Counter)
files = sorted(glob.glob(os.path.join(args.results, "*", "chr*.validation.tsv.gz")))
if not files:
    raise SystemExit(f"ERROR: no validation files found under {args.results}")

for path in files:
    with gzip.open(path, "rt") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        required = {"SAMPLE","SET","CHROM","POS","MAC","MAF","FINAL_STATUS"}
        missing = required - set(rd.fieldnames or [])
        if missing:
            raise SystemExit(f"ERROR: {path} missing columns {sorted(missing)}")

        for row in rd:
            if row["SET"] != "PRIVATE":
                continue
            sample = row["SAMPLE"]
            if sample not in samples:
                continue
            status = row["FINAL_STATUS"]
            for cat in get_categories(row, masks):
                update(count[(sample, cat)], status)

columns = [
    "SAMPLE","CATEGORY","N_PRIVATE_ALT_GENOTYPES","EVALUABLE",
    "DV_RECALLED","BAM_SUPPORTED","HIFI_SUPPORTED","REF_DISCORDANT",
    "AMBIGUOUS","NON_EVALUABLE","DV_GT_EVALUABLE","EXACT_GT",
    "DV_ALT_GT_DISCORDANT","BAM_GT_COMPATIBLE","BAM_GT_MISMATCH",
    "DV_RECALL_RATE","HIFI_SUPPORT_RATE","REF_DISCORDANCE_RATE",
    "AMBIGUOUS_RATE","NON_EVALUABLE_RATE","EXACT_GT_CONCORDANCE"
]

rows_by_category = defaultdict(list)

for sample in samples:
    for cat in CATEGORY_ORDER:
        c = count[(sample, cat)]
        row = [
            sample, cat,
            c["N_PRIVATE_ALT_GENOTYPES"],
            c["EVALUABLE"],
            c["DV_RECALLED"],
            c["BAM_SUPPORTED"],
            c["HIFI_SUPPORTED"],
            c["REF_DISCORDANT"],
            c["AMBIGUOUS"],
            c["NON_EVALUABLE"],
            c["DV_GT_EVALUABLE"],
            c["EXACT_GT"],
            c["DV_ALT_GT_DISCORDANT"],
            c["BAM_GT_COMPATIBLE"],
            c["BAM_GT_MISMATCH"],
            rate(c["DV_RECALLED"], c["EVALUABLE"]),
            rate(c["HIFI_SUPPORTED"], c["EVALUABLE"]),
            rate(c["REF_DISCORDANT"], c["EVALUABLE"]),
            rate(c["AMBIGUOUS"], c["EVALUABLE"]),
            rate(c["NON_EVALUABLE"], c["N_PRIVATE_ALT_GENOTYPES"]),
            rate(c["EXACT_GT"], c["DV_GT_EVALUABLE"]),
        ]
        rows_by_category[cat].append(row)

os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
with open(args.out, "w", newline="") as out:
    w = csv.writer(out, delimiter="\t")
    w.writerow(columns)
    for cat in CATEGORY_ORDER:
        w.writerows(rows_by_category[cat])

if args.split_dir:
    os.makedirs(args.split_dir, exist_ok=True)
    for cat in CATEGORY_ORDER:
        path = os.path.join(args.split_dir, f"{cat}.private_sample_summary.tsv")
        with open(path, "w", newline="") as out:
            w = csv.writer(out, delimiter="\t")
            w.writerow(columns)
            w.writerows(rows_by_category[cat])
