#!/usr/bin/env python3
"""Compare a sample's phase disagreement with informative parental transmissions.

Reads matched BCFs and WhatsHap flags, allowing one haplotype-label swap
per block. Outputs per-marker and per-variant-class diagnostic tables."""
import argparse
import csv
import json
import os
import sys
from collections import Counter, defaultdict
from itertools import combinations, zip_longest
from pathlib import Path

SOURCES = ("reference", "assembly", "panel_scaffold", "plain")
BASE = {("overall", "ALL"), ("broad", "SNP"), ("broad", "INDEL"), ("broad", "SV"),
        ("broad", "OTHER_SMALL"), ("sv_class", "INS"), ("sv_class", "DEL"), ("sv_class", "OTHER")}

def ratio(a, b):
    return format(a/b, ".12g") if b else "NA"

def read_table(path):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError("Missing table header: " + str(path))
        reader.fieldnames = [v.lstrip("#").strip() for v in reader.fieldnames]
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise ValueError("Malformed TSV: " + str(path))
            yield row

def write_table(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

def key(record):
    if len(record.alts or ()) != 1:
        raise ValueError("Matched BCF contains a non-biallelic record")
    return record.contig, record.pos, record.ref, record.alts[0]

def load_matched(group, sample, chrom, annotation, classify, pysam):
    markers, bits = [], {}
    for source in SOURCES:
        values = []
        with pysam.VariantFile(str(group/(source+".bcf"))) as handle:
            if sample not in handle.header.samples:
                raise ValueError("Sample missing from " + source)
            records = handle if source == "reference" else zip_longest(markers, handle)
            for item in records:
                marker, rec = (None, item) if source == "reference" else item
                if rec is None or (source != "reference" and marker is None):
                    raise ValueError("Matched BCF record counts differ")
                k = key(rec)
                if k[0] != chrom or (marker is not None and k != marker["key"]):
                    raise ValueError("Exact matched allele mismatch in " + source)
                call = rec.samples[sample]
                if not call.phased or call.get("GT") not in ((0, 1), (1, 0)):
                    raise ValueError("Unphased/non-heterozygous GT in " + source)
                if source == "reference":
                    broad, sub, svtype, groups = classify(rec, annotation)
                    if markers and rec.pos <= markers[-1]["key"][1]:
                        raise ValueError("Reference POS must be strictly increasing and unique")
                    markers.append(dict(key=k, groups=set(groups)))
                values.append(call["GT"][0])
        bits[source] = values
    if len(markers) < 2:
        raise ValueError("Fewer than two matched markers")
    for source in SOURCES[1:]:
        rows = list(read_table(group/(source+".pairwise.tsv")))
        if (len(rows) != 1 or rows[0]["sample"] != sample or rows[0]["chromosome"] != chrom
                or rows[0]["dataset_name1"] != source or int(rows[0]["intersection_blocks"]) != 1
                or int(rows[0]["covered_variants"]) != len(markers)):
            raise ValueError("Original pairwise metadata does not describe one full matched block")
    return markers, bits

def isolated_centers(flags):
    edges = [int(a != b) for a, b in zip(flags, flags[1:])]
    centers = []
    i = 0
    while i < len(edges):
        if not edges[i]:
            i += 1
            continue
        start = i
        while i < len(edges) and edges[i]:
            i += 1
        if i-start == 2:
            centers.append(start+1)
    return centers

def parental_call(record, child, father, mother):
    genotypes = [record.samples[s].get("GT") for s in (child, father, mother)]
    if any(g is None or len(g) != 2 or any(a not in (0, 1) for a in g) for g in genotypes):
        return "INCOMPLETE_GT", None
    c, f, m = genotypes
    if sorted(c) != [0, 1]:
        return "RAW_CHILD_NOT_HET", None
    paternal = {a for a in f for b in m if sorted((a, b)) == [0, 1]}
    if not paternal:
        return "MENDELIAN_INCONSISTENT", None
    if len(paternal) != 1:
        return "NOT_TRANSMISSION_INFORMATIVE", None
    return "INFORMATIVE", next(iter(paternal))

def load_parental(path, targets, sample, father, mother, pysam):
    if not path.is_file():
        return {k: ("RAW_FILE_ABSENT", None) for k in targets}
    result = {}
    with pysam.VariantFile(str(path)) as handle:
        if any(s not in handle.header.samples for s in (sample, father, mother)):
            raise ValueError("Raw trio BCF lacks child/father/mother from pedigree")
        for rec in handle:
            if len(rec.alts or ()) != 1:
                continue
            k = key(rec)
            if k not in targets:
                continue
            if k in result:
                raise ValueError("Duplicate target allele in raw trio BCF")
            result[k] = parental_call(rec, sample, father, mother)
    return {k: result.get(k, ("RAW_ALLELE_ABSENT", None)) for k in targets}

def audit_track(meta, group, raw, sample, father, mother, annotation, classify, pysam):
    markers, bits = load_matched(group, sample, meta["chrom"], annotation, classify, pysam)
    groups = [m["groups"] for m in markers]
    sizes = Counter(c for g in groups for c in g)
    categories = sorted(BASE | set(sizes))
    pairs, parents, frames = [], [], []
    for left, right in combinations(SOURCES, 2):
        flags = [int(a == b) for a, b in zip(bits[left], bits[right])]
        equal = Counter(c for i, g in enumerate(groups) if flags[i] for c in g)
        isolated = Counter(c for i in isolated_centers(flags) for c in groups[i])
        for level, category in categories:
            c = level, category
            pairs.append(dict(meta, source_a=left, source_b=right, level=level, variant_class=category,
                              N_variants=sizes[c], n_hap0_equal=equal[c], hap0_equal_fraction=ratio(equal[c], sizes[c]),
                              F_isolated_current_GT=isolated[c], isolated_FER_current_GT=ratio(isolated[c], sizes[c])))
    for source in SOURCES[1:]:
        frame = defaultdict(Counter)
        detail, status = "", "PASS_GLOBAL_FRAME"
        try:
            flags = [int(a == b) for a, b in zip(bits["reference"], bits[source])]
            for i, (marker, row) in enumerate(zip_longest(markers, read_table(group/(source+".longest-block.tsv")))):
                if (marker is None or row is None or row["sample"] != sample or row["chromosome"] != meta["chrom"]
                        or row["dataset_name1"] != source or int(row["position"])+1 != marker["key"][1]):
                    raise ValueError("Original longest-block positions/metadata do not match current BCFs")
                f = int(row["phase_agreeing"])
                if f not in (0, 1):
                    raise ValueError("Invalid original phase_agreeing")
                for c in marker["groups"]:
                    frame[c][int(f != flags[i])] += 1
            overall = frame[("overall", "ALL")]
            if overall[0] and overall[1]:
                status = "GT_TSV_FRAME_MISMATCH"
                detail = "Old TSV and current GT differ beyond one whole-block label swap; inspect changed/mixed inputs"
        except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
            status, detail = "TSV_READ_ERROR", str(exc)
        for level, category in categories:
            c = level, category
            frames.append(dict(meta, method=source, level=level, variant_class=category, N_variants=sizes[c],
                               n_TSV_equals_current_GT=frame[c][0], n_TSV_complements_current_GT=frame[c][1],
                               status=status, detail=detail))
    transmission = load_parental(raw, {m["key"] for m in markers}, sample, father, mother, pysam)
    raw_status = defaultdict(Counter)
    for marker in markers:
        for c in marker["groups"]:
            raw_status[c][transmission[marker["key"]][0]] += 1
    for source in SOURCES:
        count = defaultdict(Counter)
        for i, marker in enumerate(markers):
            state, pat = transmission[marker["key"]]
            if state == "INFORMATIVE":
                for c in marker["groups"]:
                    count[c]["n"] += 1
                    count[c]["paternal"] += int(bits[source][i] == pat)
        snp = count[("broad", "SNP")]
        dominant = None if not snp["n"] or 2*snp["paternal"] == snp["n"] else 2*snp["paternal"] > snp["n"]
        for level, category in categories:
            c = level, category
            n, paternal = count[c]["n"], count[c]["paternal"]
            opposite = (n-paternal if dominant else paternal) if dominant is not None else None
            parents.append(dict(meta, source=source, father=father, mother=mother, level=level, variant_class=category,
                                N_variants=sizes[c], N_transmission_informative=n, n_hap0_paternal=paternal,
                                hap0_paternal_fraction=ratio(paternal, n),
                                SNP_hap0_paternal_fraction=ratio(snp["paternal"], snp["n"]),
                                opposite_to_SNP_parent_frame_fraction=ratio(opposite, n) if opposite is not None else "NA",
                                raw_status_counts=json.dumps(dict(raw_status[c]), separators=(",", ":"))))
    return pairs, parents, frames

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", type=Path, required=True, help="Original 01 result root, or its strict/joint directory")
    p.add_argument("--workflow-dir", type=Path, required=True)
    p.add_argument("--pedigree", type=Path, help="Your child father mother file; defaults to workflow inputs/136_trio-01.sample.fam")
    p.add_argument("--sample", default="C069-CHA-NE09-01")
    p.add_argument("--mode", choices=("strict", "joint"), default="strict")
    p.add_argument("--chromosomes", nargs="+", default=["chr"+str(i) for i in range(1, 23)])
    p.add_argument("--tracks", nargs="+", choices=("ALL", "IN_PANEL"), default=["ALL", "IN_PANEL"])
    p.add_argument("--annotation-tsv", type=Path, help="Same allele-keyed annotation as 02/08")
    p.add_argument("-o", "--outdir", type=Path, default=Path("audit_C069"))
    args = p.parse_args()
    if not args.root.is_dir():
        p.error("Original results --root is not a directory")
    sys.path.insert(0, str(args.workflow_dir.resolve()/"classification"))
    import pysam
    from phase_utils import classify, load_annotations
    pedigree = args.pedigree or args.workflow_dir/"inputs/136_trio-01.sample.fam"
    rows = [line.split() for line in pedigree.read_text().splitlines() if line.strip() and not line.lstrip().startswith("#")]
    found = [r for r in rows if r[0] == args.sample]
    if len(found) != 1 or len(found[0]) < 3:
        raise ValueError("Need one child father mother pedigree row for " + args.sample)
    _, father, mother = found[0][:3]
    runs = {}
    for info in args.root.rglob("run_info.tsv"):
        with info.open() as handle:
            data = {r[0]: r[1] for r in csv.reader(handle, delimiter="\t") if len(r) >= 2}
        chrom = data.get("chromosome")
        if data.get("sample") == args.sample and data.get("reference_mode") == args.mode and chrom in args.chromosomes:
            if chrom in runs:
                raise ValueError("Duplicate run_info; choose a narrower root")
            runs[chrom] = info.parent
    pair_rows, parental_rows, frame_rows, issues = [], [], [], []
    cache = {}
    for chrom in dict.fromkeys(args.chromosomes):
        for track in dict.fromkeys(args.tracks):
            meta = dict(sample=args.sample, reference_mode=args.mode, chrom=chrom, track=track)
            try:
                source = runs.get(chrom)
                if source is None:
                    raise ValueError("No original run_info for expected chromosome")
                group = source/track
                ann_path = str(args.annotation_tsv.resolve()) if args.annotation_tsv else ""
                if not args.annotation_tsv:
                    paths = set()
                    for method in SOURCES[1:]:
                        qc = group/(method+".classification.whatshap_qc.json")
                        if qc.is_file():
                            with qc.open() as handle:
                                name = json.load(handle).get("arguments", {}).get("annotation_tsv")
                            if name:
                                paths.add(name)
                    if len(paths) > 1:
                        raise ValueError("Multiple original annotations; specify --annotation-tsv")
                    ann_path = next(iter(paths), os.environ.get("ANNOTATION_TSV", ""))
                if ann_path not in cache:
                    cache[ann_path] = load_annotations(ann_path)
                raw_path = source/"input/raw.trio.bcf"
                pairs, parents, frames = audit_track(meta, group, raw_path, args.sample,
                                                      father, mother, cache[ann_path], classify, pysam)
                pair_rows.extend(pairs); parental_rows.extend(parents); frame_rows.extend(frames)
                bad = sorted({r["status"] for r in frames if r["status"] != "PASS_GLOBAL_FRAME"})
                if not raw_path.is_file():
                    bad.append("RAW_TRIO_ABSENT")
                issues.append(dict(meta, status=";".join(bad) if bad else "PASS", detail=""))
            except (OSError, ValueError, KeyError, TypeError, AttributeError, csv.Error) as exc:
                issues.append(dict(meta, status="AUDIT_ERROR", detail=str(exc)))
            print(chrom+" "+track+": "+issues[-1]["status"], flush=True)
    args.outdir.mkdir(parents=True, exist_ok=True)
    meta_fields = ["sample", "reference_mode", "chrom", "track"]
    write_table(args.outdir/"pairwise.current_GT.tsv", meta_fields+["source_a", "source_b", "level", "variant_class",
                "N_variants", "n_hap0_equal", "hap0_equal_fraction", "F_isolated_current_GT", "isolated_FER_current_GT"], pair_rows)
    write_table(args.outdir/"parental.frame.tsv", meta_fields+["source", "father", "mother", "level", "variant_class",
                "N_variants", "N_transmission_informative", "n_hap0_paternal", "hap0_paternal_fraction",
                "SNP_hap0_paternal_fraction", "opposite_to_SNP_parent_frame_fraction", "raw_status_counts"], parental_rows)
    write_table(args.outdir/"tsv.current_GT_consistency.tsv", meta_fields+["method", "level", "variant_class", "N_variants",
                "n_TSV_equals_current_GT", "n_TSV_complements_current_GT", "status", "detail"], frame_rows)
    write_table(args.outdir/"audit.status.tsv", meta_fields+["status", "detail"], issues)
    print("Output: "+str(args.outdir.resolve()))
    return 2 if any(r["status"] != "PASS" for r in issues) else 0

if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, KeyError, ImportError, csv.Error) as exc:
        print("ERROR: "+str(exc), file=sys.stderr)
        sys.exit(1)
