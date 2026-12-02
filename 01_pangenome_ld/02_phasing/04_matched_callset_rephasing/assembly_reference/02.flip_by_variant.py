#!/usr/bin/env python3
"""Classify mixed-marker isolated flips relative to native assembly phase.

Evaluates all non-scaffold, out-of-panel and in-panel non-scaffold marker sets
separately, then sums chromosome counts within each individual."""
import argparse
import csv
import gzip
import hashlib
import json
import os
import sys
from collections import Counter, defaultdict
from itertools import zip_longest
from pathlib import Path

VERSION = "assembly-scaffold-1.0.0"
TRACKS = ("ALL_NON_SCAFFOLD", "OUT_OF_PANEL", "IN_PANEL_NON_SCAFFOLD")
METHODS = ("statistical",)
BASE = {("overall", "ALL"), ("broad", "SNP"), ("broad", "INDEL"),
        ("broad", "SV"), ("broad", "OTHER_SMALL"), ("sv_class", "INS"),
        ("sv_class", "DEL"), ("sv_class", "OTHER")}
COUNTS = ("N_variants", "N_interior", "F_isolated", "F_unique", "F_lower", "F_upper")
RATES = ("isolated_FER", "unique_FER", "FER_lower", "FER_upper", "FER", "FER_pct")
CLASS_FIELDS = ["sample", "reference_mode", "chrom", "track", "method", "level", "variant_class", *COUNTS, *RATES]
SITE_FIELDS = ["sample", "reference_mode", "chrom", "track", "method", "vcf_pos", "id", "REF", "ALT",
               "broad_class", "sv_class", "sv_type", "status", "switch_run_id", "switch_run_length",
               "n_decompositions", "left_neighbor_pos", "right_neighbor_pos", "raw_phase_agreeing"]
RUN_FIELDS = ["sample", "reference_mode", "chrom", "track", "method", "switch_run_id", "leftmost_marker_pos",
              "rightmost_marker_pos", "n_switches", "n_nonflip_switches", "n_flips", "status", "n_decompositions"]

def read_tsv(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError("Missing TSV header: " + str(path))
        reader.fieldnames = [x.lstrip("#").strip() for x in reader.fieldnames]
        if len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError("Duplicate TSV column: " + str(path))
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise ValueError("Malformed/truncated TSV row: " + str(path))
            yield row

def write_tsv(path, fields, rows):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

def write_json(path, obj):
    with path.open("w") as handle:
        json.dump(obj, handle, indent=2)

def rate(a, b, scale=1):
    return format(scale * a / b, ".12g") if b else "NA"

def add_rates(row):
    n = row["N_variants"]
    row.update(isolated_FER=rate(row["F_isolated"], n), unique_FER=rate(row["F_unique"], n),
               FER_lower=rate(row["F_lower"], n), FER_upper=rate(row["F_upper"], n),
               FER=rate(row["F_lower"], n) if row["F_lower"] == row["F_upper"] else "NA",
               FER_pct=rate(row["F_lower"], n, 100) if row["F_lower"] == row["F_upper"] else "NA")
    return row

def methods_for(track, args):
    return METHODS

def decompose(flags, groups):
    """WhatsHap diploid counts, unique centers, and exact marginal class bounds.

For a maximal run of k switches, WhatsHap reports floor(k/2) flips and k%2
nonflip switches. Even k has one pairing. Odd k=2m+1 has m+1 pairings: the
unpaired switch can occupy offsets 0,2,...,2m. Update class counts in O(k).
"""
    if len(flags) != len(groups) or any(f not in (0, 1) for f in flags):
        raise ValueError("Invalid agreement vector")
    switches = [int(a != b) for a, b in zip(flags, flags[1:])]
    runs, sites = [], []
    isolated, unique = Counter(), Counter()
    low, high = Counter(), Counter()
    i = 0
    while i < len(switches):
        if not switches[i]:
            i += 1
            continue
        start = i
        while i < len(switches) and switches[i]:
            i += 1
        k = i - start
        m = k // 2
        run_id = len(runs) + 1
        status = ("NONFLIP_SWITCH" if k == 1 else "ISOLATED_FLIP" if k == 2 else
                  "UNIQUE_MULTIPLE_FLIPS" if k % 2 == 0 else "AMBIGUOUS_FLIP_LOCATION")
        options = m + 1 if k % 2 else 1
        runs.append(dict(run_id=run_id, start=start, k=k, flips=m, nonflip=k % 2,
                         status=status, options=options))
        if not m:
            continue
        if k % 2 == 0:
            for center in range(start + 1, start + k, 2):
                for category in groups[center]:
                    unique[category] += 1
                    isolated[category] += int(k == 2)
                    low[category] += 1
                    high[category] += 1
                sites.append((center, status, run_id, k, options))
        else:
            categories = set().union(*(groups[x] for x in range(start + 1, start + k)))
            current = Counter(c for x in range(start + 2, start + k, 2) for c in groups[x])
            mins = {c: current[c] for c in categories}
            maxs = dict(mins)
            for j in range(m):
                current.subtract(groups[start + 2*j + 2])
                current.update(groups[start + 2*j + 1])
                for c in categories:
                    mins[c] = min(mins[c], current[c])
                    maxs[c] = max(maxs[c], current[c])
            for c in categories:
                low[c] += mins[c]
                high[c] += maxs[c]
            for center in range(start + 1, start + k):
                sites.append((center, "AMBIGUOUS_FLIP_CANDIDATE", run_id, k, options))
    summary = dict(S_switches=sum(switches), nonflip_switches=sum(r["nonflip"] for r in runs),
                   F_flips=sum(r["flips"] for r in runs), n_ambiguous_runs=sum(r["k"] >= 3 and r["k"] % 2 for r in runs),
                   F_ambiguous=sum(r["flips"] for r in runs if r["k"] % 2))
    return isolated, unique, low, high, runs, sites, summary

def read_keys(path):
    result = []
    with path.open() as handle:
        for line in handle:
            cells = line.rstrip("\r\n").split("\t")
            if len(cells) != 4:
                raise ValueError("Expected CHROM POS REF ALT in " + str(path))
            result.append((cells[0], int(cells[1]), cells[2], cells[3]))
    if any(a[0] != b[0] or a[1] >= b[1] for a, b in zip(result, result[1:])):
        raise ValueError("Keys need one chromosome with strictly increasing, unique POS")
    return result

def load_context(directory, chrom, sample, annotation, classify, pysam):
    keys = read_keys(directory / "reference.keys.tsv")
    markers = []
    digest = hashlib.sha256()
    with pysam.VariantFile(str(directory / "reference.bcf")) as handle:
        if sample not in handle.header.samples:
            raise ValueError("Reference BCF lacks sample " + sample)
        for key, record in zip_longest(keys, handle):
            if key is None or record is None:
                raise ValueError("Reference keys/BCF record counts differ")
            if len(record.alts or ()) != 1 or key != (record.contig, record.pos, record.ref, record.alts[0]) or key[0] != chrom:
                raise ValueError("Reference key/BCF allele mismatch")
            call = record.samples[sample]
            if not call.phased or call.get("GT") not in ((0, 1), (1, 0)):
                raise ValueError("Reference includes an unphased/non-heterozygous call")
            broad, sub, svtype, categories = classify(record, annotation)
            if key[3] in {"*", ".", "<NON_REF>", "<*>"}:
                raise ValueError("Unsupported placeholder allele in assessed marker set")
            markers.append(dict(key=key, id=record.id or ".", broad_class=broad, sv_class=sub,
                                sv_type=svtype, groups=set(categories)))
            digest.update((json.dumps([key, broad, sub, svtype], separators=(",", ":")) + "\n").encode())
    return keys, markers, digest.hexdigest()

def analyze(directory, sample, chrom, track, method, keys, markers, marker_hash, meta):
    pairs = list(read_tsv(directory / (method + ".pairwise.tsv")))
    if len(pairs) != 1:
        raise ValueError("Expected exactly one pairwise row")
    pair = pairs[0]
    if (pair["sample"], pair["chromosome"], pair["dataset_name1"]) != (sample, chrom, method):
        raise ValueError("Pairwise sample/chromosome/method mismatch")
    n = len(keys)
    if int(pair["intersection_blocks"]) != 1 or int(pair["covered_variants"]) != n:
        raise ValueError("Longest-block TSV does not cover all markers; exactly one common block is required")
    if n < 2 or any(int(pair[k]) != n - 1 for k in ("all_assessed_pairs", "largestblock_assessed_pairs")):
        raise ValueError("Assessed-pair count mismatch")
    if any(int(pair[k]) for k in ("blockwise_diff_genotypes", "largestblock_diff_genotypes", "only_snvs")):
        raise ValueError("Requires genotype-concordant comparison of all variant types")
    if read_keys(directory / (method + ".keys.tsv")) != keys:
        raise ValueError("Estimate/reference exact allele sets differ")
    flags = []
    for key, row in zip_longest(keys, read_tsv(directory / (method + ".longest-block.tsv"))):
        if key is None or row is None:
            raise ValueError("Longest-block TSV/reference marker counts differ")
        if (row["sample"], row["chromosome"], row["dataset_name0"], row["dataset_name1"]) != (sample, chrom, pair["dataset_name0"], method):
            raise ValueError("Longest-block metadata mismatch")
        if int(row["position"]) + 1 != key[1]:
            raise ValueError("Longest-block positions must be zero-based and exactly match the reference keys")
        f = int(row["phase_agreeing"])
        if f not in (0, 1):
            raise ValueError("Non-binary phase_agreeing")
        flags.append(f)
    isolated, unique, low, high, runs, sites, totals = decompose(flags, [m["groups"] for m in markers])
    for prefix in ("all", "largestblock"):
        if int(pair[prefix + "_switches"]) != totals["S_switches"]:
            raise ValueError("Reconstructed switches do not match WhatsHap")
        if pair[prefix + "_switchflips"] != str(totals["nonflip_switches"]) + "/" + str(totals["F_flips"]):
            raise ValueError("Reconstructed switch/flip decomposition does not match WhatsHap")
    hamming = min(flags.count(0), flags.count(1))
    if any(int(pair[k]) != hamming for k in ("blockwise_hamming", "largestblock_hamming")):
        raise ValueError("Agreement vector/Hamming count mismatch")
    if totals["S_switches"] != totals["nonflip_switches"] + 2 * totals["F_flips"]:
        raise ValueError("Switch/flip accounting failed")
    overall = ("overall", "ALL")
    if low[overall] != totals["F_flips"] or high[overall] != totals["F_flips"]:
        raise ValueError("Flip-location bounds do not preserve the overall WhatsHap flip count")
    nvars = Counter(c for m in markers for c in m["groups"])
    ninterior = Counter(c for m in markers[1:-1] for c in m["groups"])
    classes = []
    for level, category in sorted(BASE | set(nvars)):
        c = level, category
        classes.append(add_rates(dict(meta, level=level, variant_class=category,
                       N_variants=nvars[c], N_interior=ninterior[c], F_isolated=isolated[c], F_unique=unique[c],
                       F_lower=low[c], F_upper=high[c])))
    def site_rows():
        for center, status, run_id, k, options in sites:
            m = markers[center]
            key = m["key"]
            yield dict(meta, vcf_pos=key[1], id=m["id"], REF=key[2], ALT=key[3], broad_class=m["broad_class"],
                       sv_class=m["sv_class"], sv_type=m["sv_type"], status=status, switch_run_id=run_id,
                       switch_run_length=k, n_decompositions=options, left_neighbor_pos=keys[center-1][1],
                       right_neighbor_pos=keys[center+1][1], raw_phase_agreeing=flags[center])
    run_rows = [dict(meta, switch_run_id=r["run_id"], leftmost_marker_pos=keys[r["start"]][1],
                    rightmost_marker_pos=keys[r["start"]+r["k"]][1], n_switches=r["k"],
                    n_nonflip_switches=r["nonflip"], n_flips=r["flips"], status=r["status"],
                    n_decompositions=r["options"]) for r in runs]
    totals.update(N_variants=n, P_pairs=n-1, H_hamming=hamming,
                  whole_block_hamming_tied=flags.count(0) == flags.count(1))
    return classes, site_rows(), run_rows, totals, marker_hash

def annotations_for(group, methods, args):
    if args.annotation_tsv:
        return str(args.annotation_tsv.resolve())
    found = set()
    for method in methods:
        qc = group / (method + ".classification.whatshap_qc.json")
        if qc.is_file():
            with qc.open() as handle:
                data = json.load(handle)
            if not isinstance(data, dict):
                raise ValueError("Original classification QC is not a JSON object")
            name = data.get("arguments", {}).get("annotation_tsv")
            if name:
                found.add(name)
    if len(found) > 1:
        raise ValueError("Multiple original annotation files; explicitly select --annotation-tsv")
    return next(iter(found), os.environ.get("ANNOTATION_TSV", ""))

def resolve_runs(args, samples):
    result = {}
    for path in args.root.rglob("run_info.tsv"):
        with path.open() as handle:
            info = {r[0]: r[1] for r in csv.reader(handle, delimiter="\t") if len(r) >= 2}
        key = info.get("sample"), info.get("chromosome")
        if info.get("reference_mode") != args.mode or key[0] not in samples or key[1] not in args.chromosomes:
            continue
        if key in result:
            raise ValueError("Duplicate sample/chromosome run_info.tsv; use a narrower --root")
        result[key] = path.parent
    return result

def run(args, samples):
    sys.path.insert(0, str(args.workflow_dir / "classification"))
    try:
        import pysam
        from phase_utils import classify, load_annotations
    except ImportError as exc:
        raise ValueError("Use the original Python environment with pysam and --workflow-dir: " + str(exc))
    runs = resolve_runs(args, set(samples))
    annotations = {}
    statuses = Counter()
    for sample in samples:
        for chrom in args.chromosomes:
            source = runs.get((sample, chrom))
            for track in TRACKS:
                methods = methods_for(track, args)
                context, context_error = None, ""
                annotation_path = ""
                for method in methods:
                    out = args.outdir / args.mode / chrom / sample / track
                    out.mkdir(parents=True, exist_ok=True)
                    prefix = out / (method + ".flip")
                    qcpath = Path(str(prefix) + ".qc.json")
                    meta = dict(sample=sample, reference_mode=args.mode, chrom=chrom, track=track, method=method)
                    if qcpath.is_file() and not args.force:
                        try:
                            with qcpath.open() as handle:
                                old = json.load(handle)
                        except (OSError, ValueError):
                            old = None
                        required = (".classes.tsv", ".sites.tsv.gz", ".switch_runs.tsv.gz")
                        annotation_ok = not args.annotation_tsv or (isinstance(old, dict) and old.get("annotation_tsv") == str(args.annotation_tsv.resolve()))
                        if (isinstance(old, dict) and old.get("status") == "PASS" and old.get("version") == VERSION
                                and all(old.get(k) == v for k, v in meta.items())
                                and old.get("source_directory") == str(source) and annotation_ok
                                and all(Path(str(prefix)+s).is_file() for s in required)):
                            statuses["PASS_REUSED"] += 1
                            continue
                    qc = dict(meta, version=VERSION, status="QC_FAIL", source_directory=str(source) if source else ".")
                    try:
                        if source is None:
                            qc["status"] = "NO_RUN_INFO"
                            raise ValueError("Expected sample/chromosome has no run_info.tsv")
                        if not (source / "SER_FER.complete").is_file():
                            qc["status"] = "MISSING_STAGE1"
                            raise ValueError("SER_FER.complete is missing; finish 01 first")
                        group = source / track
                        if context_error:
                            raise ValueError(context_error)
                        if context is None:
                            try:
                                annotation_path = annotations_for(group, methods, args)
                                if annotation_path not in annotations:
                                    annotations[annotation_path] = load_annotations(annotation_path)
                                context = load_context(group, chrom, sample, annotations[annotation_path], classify, pysam)
                            except (OSError, ValueError, KeyError, TypeError) as exc:
                                context_error = str(exc)
                                raise
                        if (group / "NO_ASSESSABLE_PAIRS.txt").is_file():
                            keys, markers, marker_hash = context
                            if len(keys) >= 2:
                                raise ValueError("NO_ASSESSABLE_PAIRS conflicts with marker count")
                            classes = [add_rates(dict(meta, level=l, variant_class=c,
                                **{name: 0 for name in COUNTS})) for l, c in sorted(BASE)]
                            sites, switch_runs = [], []
                            totals = dict(N_variants=0, P_pairs=0, S_switches=0,
                                nonflip_switches=0, F_flips=0, H_hamming=0,
                                n_ambiguous_runs=0, F_ambiguous=0,
                                n_chromosomes_with_pairs=0, N_input_markers=len(keys))
                        else:
                            classes, sites, switch_runs, totals, marker_hash = analyze(group, sample, chrom, track, method, *context, meta)
                            totals.update(n_chromosomes_with_pairs=1, N_input_markers=len(context[0]))
                        write_tsv(str(prefix)+".classes.tsv", CLASS_FIELDS, classes)
                        write_tsv(str(prefix)+".sites.tsv.gz", SITE_FIELDS, sites)
                        write_tsv(str(prefix)+".switch_runs.tsv.gz", RUN_FIELDS, switch_runs)
                        qc.update(status="PASS", detail=("NO_ASSESSABLE_PAIRS; rates are NA" if not totals["N_variants"] else "All counts match WhatsHap; no whole-block orientation is required"),
                                  marker_class_sha256=marker_hash, annotation_tsv=annotation_path, totals=totals,
                                  scope="all_common_blocks", position_output="one-based VCF POS")
                    except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
                        qc["detail"] = str(exc)
                    write_json(qcpath, qc)
                    statuses[qc["status"]] += 1
                    if qc["status"] != "PASS":
                        print("{} {} {} {}: {}: {}".format(sample, chrom, track, method, qc["status"], qc["detail"]), file=sys.stderr)
            print("Processed {} {}".format(sample, chrom), flush=True)
    print(json.dumps(dict(statuses), indent=2))
    return int(any(k not in {"PASS", "PASS_REUSED", "NO_ASSESSABLE"} for k in statuses)) * 2

def load_result(root, meta):
    prefix = root / meta["reference_mode"] / meta["chrom"] / meta["sample"] / meta["track"] / (meta["method"] + ".flip")
    result = dict(meta, status="NOT_RUN", detail="No flip QC file", rows={}, totals={}, marker_class_sha256="")
    qcpath = Path(str(prefix)+".qc.json")
    if not qcpath.is_file():
        return result
    try:
        with qcpath.open() as handle:
            qc = json.load(handle)
        if not isinstance(qc, dict) or any(qc.get(k) != v for k, v in meta.items()) or qc.get("version") != VERSION:
            raise ValueError("Flip QC metadata/version mismatch")
        result.update(status=qc["status"], detail=qc.get("detail", ""))
        if qc["status"] != "PASS":
            return result
        for row in read_tsv(str(prefix)+".classes.tsv"):
            if any(row[k] != v for k, v in meta.items()):
                raise ValueError("Class metadata mismatch")
            category = row["level"], row["variant_class"]
            if category in result["rows"]:
                raise ValueError("Duplicate class row")
            values = tuple(int(row[k]) for k in COUNTS)
            n, interior, isolated, unique, low, high = values
            if not 0 <= isolated <= unique <= low <= high <= interior <= n:
                raise ValueError("Invalid flip counts/bounds")
            result["rows"][category] = values
        total = qc["totals"]
        overall = result["rows"][("overall", "ALL")]
        if overall[0] != total["N_variants"] or overall[4] != total["F_flips"] or overall[5] != total["F_flips"]:
            raise ValueError("Class/overall WhatsHap flip count mismatch")
        result.update(totals=total, marker_class_sha256=qc["marker_class_sha256"])
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
        result.update(status="BROKEN_OUTPUT", detail=str(exc), rows={})
    return result

def merge(args, samples):
    accum = defaultdict(lambda: [0]*len(COUNTS))
    counts = defaultdict(Counter)
    chromosomes = defaultdict(set)
    categories = {track: set(BASE) for track in TRACKS}
    audit, paired = [], []
    for sample in samples:
        for chrom in args.chromosomes:
            for track in TRACKS:
                methods = methods_for(track, args)
                group = [load_result(args.root, dict(sample=sample, reference_mode=args.mode, chrom=chrom, track=track, method=m)) for m in methods]
                audit.extend({k: v for k, v in r.items() if k not in {"rows", "totals"}} for r in group)
                valid = all(r["status"] == "PASS" for r in group)
                detail = "; ".join(r["method"]+":"+r["status"] for r in group)
                if valid:
                    basis = [{c: v[:2] for c, v in r["rows"].items() if any(v[:2])} for r in group]
                    valid = len({r["marker_class_sha256"] for r in group}) == 1 and all(b == basis[0] for b in basis)
                    if not valid:
                        detail = "Marker alleles/classes or denominators differ across methods"
                paired.append(dict(sample=sample, reference_mode=args.mode, chrom=chrom, track=track,
                                   status="INCLUDED" if valid else "UNRESOLVED", detail=detail))
                if not valid:
                    continue
                for r in group:
                    key = sample, track, r["method"]
                    chromosomes[key].add(chrom)
                    categories[track].update(r["rows"])
                    counts[key].update({k: v for k, v in r["totals"].items() if isinstance(v, int) and not isinstance(v, bool)})
                    for c, values in r["rows"].items():
                        target = accum[key+c]
                        for i, v in enumerate(values):
                            target[i] += v
    rows, serfer = [], []
    coverage_fields = ["n_chromosomes", "n_expected_chromosomes", "chromosomes", "missing_chromosomes", "chromosome_coverage", "n_chromosomes_with_pairs"]
    for sample in samples:
        for track in TRACKS:
            for method in methods_for(track, args):
                key = sample, track, method
                seen = [c for c in args.chromosomes if c in chromosomes[key]]
                missing = [c for c in args.chromosomes if c not in chromosomes[key]]
                meta = dict(sample=sample, reference_mode=args.mode, track=track, method=method,
                            n_chromosomes=len(seen), n_expected_chromosomes=len(args.chromosomes),
                            chromosomes=",".join(seen) or ".", missing_chromosomes=",".join(missing) or ".",
                            chromosome_coverage="NO_DATA" if not seen else "PARTIAL" if missing else "COMPLETE",
                            n_chromosomes_with_pairs=counts[key]["n_chromosomes_with_pairs"])
                for level, category in sorted(categories[track]):
                    row = dict(meta, level=level, variant_class=category,
                               bounds_type="flip_location_identifiability_bounds_NOT_confidence_interval")
                    row.update(zip(COUNTS, accum[key+(level, category)]))
                    rows.append(add_rates(row))
                c = counts[key]
                serfer.append(dict(meta, scope=track, N_variants=c["N_variants"], P_pairs=c["P_pairs"],
                                   S_switches=c["S_switches"], nonflip_switches=c["nonflip_switches"], F_flips=c["F_flips"],
                                   H_hamming=c["H_hamming"], SER=rate(c["S_switches"], c["P_pairs"]),
                                   FER_per_variant=rate(c["F_flips"], c["N_variants"]),
                                   nonflip_SER=rate(c["nonflip_switches"], c["P_pairs"]),
                                   switchflip_event_rate=rate(c["nonflip_switches"]+c["F_flips"], c["P_pairs"]),
                                   Hamming_rate=rate(c["H_hamming"], c["N_variants"])))
    fields = ["sample", "reference_mode", "track", "method", "level", "variant_class", *coverage_fields, *COUNTS, *RATES, "bounds_type"]
    for track in TRACKS:
        write_tsv(args.outdir / (track+".individual.flip.tsv"), fields, [r for r in rows if r["track"] == track])
    write_tsv(args.outdir / "individual.overall.flip.tsv", fields, [r for r in rows if r["level"] == "overall"])
    write_tsv(args.outdir / ("ser_fer.individual."+args.mode+".tsv"),
              ["sample", "scope", "method", "N_variants", "P_pairs", "S_switches", "nonflip_switches", "F_flips", "H_hamming",
               "SER", "FER_per_variant", "nonflip_SER", "switchflip_event_rate", "Hamming_rate", "reference_mode", *coverage_fields], serfer)
    audit_fields = ["sample", "reference_mode", "chrom", "track", "method", "status", "detail", "marker_class_sha256"]
    write_tsv(args.outdir / "classification.audit.tsv", audit_fields, audit)
    write_tsv(args.outdir / "classification.issues.tsv", audit_fields, [r for r in audit if r["status"] != "PASS"])
    write_tsv(args.outdir / "paired_units.tsv", ["sample", "reference_mode", "chrom", "track", "status", "detail"], paired)
    report = dict(version=VERSION, reference_mode=args.mode, expected_individuals=len(samples),
                  expected_chromosomes=args.chromosomes, classification_statuses=dict(Counter(r["status"] for r in audit)),
                  paired_units=dict(Counter(r["status"] for r in paired)),
                  rate_denominator="All covered variants of the category; N_interior is supplementary",
                  estimand="Local flip discordance on the frozen mixed-type matched-marker set")
    write_json(args.outdir / "report.json", report)
    print(json.dumps(report, indent=2))
    return 2 if any(r["status"] != "INCLUDED" for r in paired) else 0

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("action", choices=("run", "merge"))
    p.add_argument("--root", type=Path, required=True, help="run: original 01 results root; merge: this script's output root")
    p.add_argument("--samples", type=Path, required=True, help="One child ID per line, or your custom child-first trio file")
    p.add_argument("--mode", choices=("assembly",), default="assembly")
    p.add_argument("--chromosomes", nargs="+", default=["chr"+str(i) for i in range(1, 23)])
    p.add_argument("--workflow-dir", type=Path, help="Original apgp1_bcftools_whatshap_v2_1 directory, required for run")
    p.add_argument("--annotation-tsv", type=Path, help="Same allele-keyed annotation as 02; otherwise infer it from original QC files")

    p.add_argument("--force", action="store_true", help="Recompute this script's existing PASS outputs; never modifies 01/02 outputs")
    p.add_argument("-o", "--outdir", type=Path, required=True)
    args = p.parse_args()
    args.root = args.root.resolve()
    args.outdir = args.outdir.resolve()
    args.chromosomes = list(dict.fromkeys(args.chromosomes))
    if not args.root.is_dir():
        p.error("--root is not a directory")
    if args.action == "run":
        if not args.workflow_dir or not (args.workflow_dir / "classification" / "phase_utils.py").is_file():
            p.error("run needs --workflow-dir pointing to the original v2.1 workflow")
        args.workflow_dir = args.workflow_dir.resolve()
    samples = []
    with args.samples.open() as handle:
        for line in handle:
            if line.strip() and not line.lstrip().startswith("#"):
                samples.append(line.split()[0])
    if not samples or len(samples) != len(set(samples)):
        p.error("Sample IDs must be nonempty and unique; use child IDs, not generic PLINK family IDs")
    if any("/" in s or s in {".", ".."} for s in samples+args.chromosomes):
        p.error("Sample/chromosome names cannot contain path separators")
    args.outdir.mkdir(parents=True, exist_ok=True)
    return run(args, samples) if args.action == "run" else merge(args, samples)

if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, KeyError, csv.Error) as exc:
        print("ERROR: " + str(exc), file=sys.stderr)
        sys.exit(1)
