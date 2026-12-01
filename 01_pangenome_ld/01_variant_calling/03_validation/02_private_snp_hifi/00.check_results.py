#!/usr/bin/env python3
"""Reject incomplete/mixed validation outputs before the original summaries run."""
import argparse
import csv
import gzip
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--results", required=True)
ap.add_argument("--samples", required=True)
args = ap.parse_args()
samples = [s.strip() for s in Path(args.samples).read_text(encoding='utf-8').splitlines() if s.strip()]
if len(samples) != 160 or len(set(samples)) != 160:
    raise SystemExit("Expected 160 unique study sample IDs")
root = Path(args.results)
expected = {root / s / f"chr{c}.validation.tsv.gz" for s in samples for c in range(1,23)}
observed = set(root.glob("*/chr*.validation.tsv.gz"))
missing, extra = expected-observed, observed-expected
if missing or extra:
    raise SystemExit(f"Incomplete/mixed run: {len(missing)} missing, {len(extra)} unexpected files")
statuses = {"DV_EXACT_GT", "DV_ALT_GT_DISCORDANT", "DV_CONFIDENT_REF",
            "BAM_ALT_SUPPORTED_GT_COMPATIBLE", "BAM_ALT_SUPPORTED_GT_MISMATCH",
            "BAM_NO_ALT", "BAM_AMBIGUOUS", "NON_EVALUABLE"}
required = {"SAMPLE","SET","SITE","CHROM","POS","MAC","MAF","PRIMARY","FINAL_STATUS"}
n = 0
for path in sorted(expected):
    sample = path.parent.name
    chrom = path.name.split(".")[0]
    with gzip.open(path, "rt") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not required.issubset(reader.fieldnames or []):
            raise SystemExit(f"Missing result columns: {path}")
        for row in reader:
            if (None in row or row["SAMPLE"] != sample or row["CHROM"] != chrom or
                row["SET"] not in {"PRIVATE","SHARED"} or row["PRIMARY"] not in {"0","1"} or
                row["FINAL_STATUS"] not in statuses):
                raise SystemExit(f"Unexpected/mixed validation row: {path}")
            n += 1
print(f"Complete validation run: {len(expected)} files, {n} rows")
