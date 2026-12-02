#!/usr/bin/env python3
"""Collect completed blockwise phase classifications across chromosomes.

Resume runs the existing classifier for unfinished units. Merge sums counts
within individuals; tied whole-block orientations remain unresolved."""
import argparse
import csv
import gzip
import json
import os
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

TRACKS = ("ALL", "IN_PANEL")
ALL_METHODS = ("assembly", "plain", "panel_scaffold")
PLOT_METHODS = ("assembly", "panel_scaffold", "plain")
BASE_CLASSES = {("overall", "ALL"), ("broad", "SNP"), ("broad", "INDEL"), ("broad", "SV"),
                ("broad", "OTHER_SMALL"), ("sv_class", "INS"), ("sv_class", "DEL"), ("sv_class", "OTHER")}
COUNTS = ("n_target_rows", "n_concordant", "n_discordant", "n_scored", "n_excluded")
METRIC = "reference_relative_block_hamming_concordance"
SCOPE = "all_common_blocks"
ORIENTATION_PROBLEM = "Retained target block has fewer than 2 rows or tied Hamming orientations; inspect exclusions or use a valid external scaffold direction"
ALLOWED_TIE_PROBLEMS = {ORIENTATION_PROBLEM, "No scored target rows"}
POINT_FIELDS = ["sample", "reference_mode", "track", "method", "metric", "scope", "level", "variant_class",
                "n_chromosomes", "n_expected_chromosomes", "chromosomes", "missing_chromosomes", "chromosome_coverage",
                *COUNTS, "concordance", "discordance", "discordance_pct"]
BOUND_FIELDS = ["sample", "reference_mode", "track", "method", "level", "variant_class",
                "n_chromosomes_bounded", "n_expected_chromosomes", "chromosomes_bounded", "missing_chromosomes",
                "n_tied_chromosomes_this_method", "tied_chromosomes_this_method", "n_scored_bounded",
                "n_discordant_lower", "n_discordant_upper", "discordance_lower", "discordance_upper",
                "discordance_lower_pct", "discordance_upper_pct", "interval_type"]

def read_rows(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames:
            reader.fieldnames = [s.lstrip("#").strip() for s in reader.fieldnames]
        yield from reader

def write_rows(path, fields, rows):
    with Path(path).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

def ratio(numerator, denominator, scale=1):
    return format(scale * numerator / denominator, ".12g") if denominator else "NA"

def filename(directory, track, method, suffix):
    return directory / track / (method + ".classification." + suffix)

def load_case(directory, sample, chrom, track, method):
    case = dict(sample=sample, chrom=chrom, track=track, method=method, directory=directory,
                status="NOT_RUN", detail="", table={}, basis={}, bounds={}, eligible_flag0="NA", eligible_flag1="NA",
                tsv_rows="NA", tsv_flag0="NA", tsv_flag1="NA", reported_hamming="NA", annotation="")
    if directory is None:
        case.update(status="NO_RUN_INFO", detail="Expected individual/chromosome run_info.tsv was not found")
        return case
    if not (directory / "SER_FER.complete").is_file():
        case.update(status="MISSING_STAGE1", detail="SER_FER.complete is missing")
        return case
    if (directory / track / "NO_ASSESSABLE_PAIRS.txt").is_file():
        case.update(status="NO_ASSESSABLE", detail="Fewer than two common markers in stage 1")
        return case
    qcpath = filename(directory, track, method, "whatshap_qc.json")
    if not qcpath.is_file():
        case["detail"] = "Classification QC JSON not written; classification is missing or partial"
        return case
    try:
        with qcpath.open() as handle:
            qc = json.load(handle)
        if not isinstance(qc, dict):
            raise ValueError("QC JSON is not an object")
        if (qc.get("sample"), qc.get("chrom"), qc.get("metric"), qc.get("scope")) != (sample, chrom, METRIC, SCOPE):
            raise ValueError("QC metadata is not this full matched-benchmark sample/chromosome")
        case.update(tsv_rows=qc.get("tsv_rows", "NA"),
                    tsv_flag0=qc.get("tsv_flag_counts", {}).get("0", "NA"),
                    tsv_flag1=qc.get("tsv_flag_counts", {}).get("1", "NA"),
                    reported_hamming=qc.get("reported_largestblock_hamming", "NA"),
                    annotation=qc.get("arguments", {}).get("annotation_tsv") or "")
        for row in read_rows(filename(directory, track, method, "whatshap_classes.tsv")):
            if (row["sample"], row["chrom"], row["metric"], row["scope"]) != (sample, chrom, METRIC, SCOPE):
                raise ValueError("Classification metadata mismatch")
            category = row["level"], row["variant_class"]
            if category in case["table"]:
                raise ValueError("Duplicate class row")
            values = tuple(int(row[k]) for k in COUNTS)
            target, concordant, discordant, scored, excluded = values
            if min(values) < 0 or scored != concordant + discordant or target != scored + excluded:
                raise ValueError("Classification count accounting failed")
            case["table"][category] = values
        if ("overall", "ALL") not in case["table"]:
            raise ValueError("Overall row missing")
        problems = qc.get("problems", [])
        if qc.get("qc_status") == "PASS":
            if problems or case["table"][("overall", "ALL")][3] < 2:
                raise ValueError("Inconsistent PASS QC")
            case.update(status="PASS", detail="Validated classification")
            for category, v in case["table"].items():
                case["basis"][category] = (v[0], v[3], v[4])
                case["bounds"][category] = (v[3], v[2], v[2])
            return case
        case.update(status="QC_FAIL", detail="; ".join(map(str, problems)))
        if ORIENTATION_PROBLEM not in problems or not set(problems).issubset(ALLOWED_TIE_PROBLEMS):
            return case
        flags = defaultdict(Counter)
        for row in read_rows(filename(directory, track, method, "whatshap_sites.tsv.gz")):
            if row["status"] != "ORIENTATION_UNDETERMINED":
                continue
            if row["sample"] != sample or row["chrom"] != chrom:
                raise ValueError("Site diagnostic metadata mismatch")
            flag = int(row["raw_flag"])
            if flag not in {0, 1}:
                raise ValueError("Invalid site phase flag")
            categories = [("overall", "ALL"), ("broad", row["broad_class"])]
            if row["broad_class"] == "SV":
                categories += [("sv_class", row["sv_class"]),
                               ("sv_type", row["sv_type"] if row["sv_type"] != "." else "UNKNOWN")]
            for category in categories:
                flags[category][flag] += 1
        n0, n1 = flags[("overall", "ALL")][0], flags[("overall", "ALL")][1]
        case.update(eligible_flag0=n0, eligible_flag1=n1)
        if n0 + n1 < 2:
            case.update(status="TOO_FEW_ELIGIBLE", detail="Fewer than two retained eligible target rows")
            return case
        if n0 != n1:
            raise ValueError("Orientation failure is not an eligible 0/1 tie")
        excluded_orientation = {}
        for row in read_rows(filename(directory, track, method, "whatshap_exclusions.tsv")):
            if row["reason"] == "ORIENTATION_UNDETERMINED":
                excluded_orientation[(row["level"], row["variant_class"])] = int(row["n"])
        for category, values in case["table"].items():
            a, b = flags[category][0], flags[category][1]
            n = a + b
            if n != excluded_orientation.get(category, 0) or n > values[0]:
                raise ValueError("Tie diagnostic/class denominator mismatch at " + repr(category))
            case["basis"][category] = (values[0], n, values[0] - n)
            case["bounds"][category] = (n, min(a, b), max(a, b))
        case.update(status="TIED_ORIENTATION", detail="Two equally optimal whole-block orientations; overall retained Hamming rate is 0.5")
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
        case.update(status="BROKEN_OUTPUT", detail=str(exc), bounds={}, basis={})
    return case

def resolve_runs(args, samples, chroms):
    runs = {}
    for info in args.root.rglob("run_info.tsv"):
        with info.open(newline="") as handle:
            meta = {r[0]: r[1] for r in csv.reader(handle, delimiter="\t") if len(r) >= 2}
        if meta.get("reference_mode") != args.mode:
            continue
        key = meta.get("sample"), meta.get("chromosome")
        if key[0] not in samples or key[1] not in chroms:
            continue
        if key in runs:
            raise ValueError("Duplicate run_info for " + repr(key) + "; use a narrower root")
        runs[key] = info.parent
    return runs

def resume_case(case, args, annotation):
    status = case["status"]
    if status in {"PASS", "NO_RUN_INFO", "MISSING_STAGE1", "NO_ASSESSABLE"}:
        return case
    if status not in {"NOT_RUN", "BROKEN_OUTPUT"} and not args.retry_failed:
        return case
    directory = case["directory"]
    track, method, sample, chrom = (case[k] for k in ("track", "method", "sample", "chrom"))
    group = directory / track
    prefix = group / (method + ".classification")
    classifier = args.workflow_dir / "classification" / "classify_matched_tsv.py"
    command = [sys.executable, str(classifier), "--context", "matched-benchmark", "--sample", sample, "--chrom", chrom,
               "--longest-block", str(group / (method + ".longest-block.tsv")),
               "--pairwise", str(group / (method + ".pairwise.tsv")),
               "--reference", str(group / "reference.bcf"), "--estimate", str(group / (method + ".bcf")),
               "--targets", str(group / "reference.bcf"), "--input-genotypes", str(directory / "input" / "raw.eligible.bcf"),
               "--alignment", "whatshap", "--position-base", "0", "--out-prefix", str(prefix)]
    if annotation:
        command += ["--annotation-tsv", annotation]
    existing = list(group.glob(method + ".classification.*"))
    if existing:
        backup = Path(tempfile.mkdtemp(prefix=method + ".classification_backup_", dir=group))
        for path in existing:
            if path.is_file():
                shutil.move(str(path), str(backup / path.name))
    logdir = args.outdir / "resume.logs"
    logdir.mkdir(exist_ok=True)
    log = logdir / (sample + "." + chrom + "." + track + "." + method + ".log")
    print("Resuming {} {} {} {}".format(sample, chrom, track, method), flush=True)
    with log.open("a") as handle:
        handle.write("\nCOMMAND: " + repr(command) + "\n")
        handle.flush()
        result = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT)
    current = load_case(directory, sample, chrom, track, method)
    if result.returncode and current["status"] == "NOT_RUN":
        current.update(status="RESUME_ERROR", detail="Classifier exit {}; see {}".format(result.returncode, log))
    return current

def emit_audit(cases, args):
    records = []
    for case in cases.values():
        directory = case["directory"]
        n = case["basis"].get(("overall", "ALL"), (0, 0, 0))[1]
        records.append(dict(case, reference_mode=args.mode, n_eligible=n,
                            original_complete_marker=int(bool(directory and (directory / "DISCORDANCE.complete").is_file())),
                            qc_file=str(filename(directory, case["track"], case["method"], "whatshap_qc.json")) if directory else "."))
    fields = ["sample", "reference_mode", "chrom", "track", "method", "status", "detail", "tsv_rows", "tsv_flag0", "tsv_flag1",
              "eligible_flag0", "eligible_flag1", "n_eligible", "reported_hamming", "original_complete_marker", "qc_file"]
    write_rows(args.outdir / "classification.audit.tsv", fields, records)
    write_rows(args.outdir / "classification.issues.tsv", fields, [r for r in records if r["status"] != "PASS"])

def emit_stage1_coverage(runs, args, samples, chroms):
    rows = []
    for sample in samples:
        for chrom in chroms:
            directory = runs.get((sample, chrom))
            sources = {}
            if directory and (directory / "input_counts.tsv").is_file():
                sources = {r["source"]: r for r in read_rows(directory / "input_counts.tsv")}
            for track in TRACKS:
                counts = {}
                if directory and (directory / track / "marker_counts.tsv").is_file():
                    counts = {r["metric"]: r["value"] for r in read_rows(directory / track / "marker_counts.tsv")}
                row = dict(sample=sample, reference_mode=args.mode, chrom=chrom, track=track,
                           common_before_duplicate_filter=counts.get("common_before_duplicate_filter", "NA"),
                           common_after_duplicate_filter=counts.get("common_after_duplicate_filter", "NA"),
                           excluded_common_records=counts.get("excluded_common_records", "NA"))
                for method in ("trio", "assembly", "plain", "panel_scaffold", "panel_only"):
                    row[method + "_input_phased_hets"] = sources.get(method, {}).get("n_phased_hets", "NA")
                rows.append(row)
    write_rows(args.outdir / "stage1.coverage.tsv",
               ["sample", "reference_mode", "chrom", "track", "common_before_duplicate_filter", "common_after_duplicate_filter", "excluded_common_records",
                "trio_input_phased_hets", "assembly_input_phased_hets", "plain_input_phased_hets", "panel_scaffold_input_phased_hets", "panel_only_input_phased_hets"], rows)

def merge(cases, args, samples, chroms):
    point = defaultdict(lambda: [0] * 5)
    bounds = defaultdict(lambda: [0] * 3)
    unique_chrs, bounded_chrs, tied_chrs = defaultdict(set), defaultdict(set), defaultdict(set)
    categories = {track: set(BASE_CLASSES) for track in TRACKS}
    units = []
    for sample in samples:
        for chrom in chroms:
            for track in TRACKS:
                methods = PLOT_METHODS + (("panel_only",) if track == "IN_PANEL" and args.include_panel_only else ())
                group = [cases[(sample, chrom, track, method)] for method in methods]
                status = "UNRESOLVED"
                reason = "; ".join(c["method"] + ":" + c["status"] for c in group)
                compatible = all(c["status"] in {"PASS", "TIED_ORIENTATION"} for c in group)
                if compatible:
                    bases = [{k: v for k, v in c["basis"].items() if any(v)} for c in group]
                    compatible = all(x == bases[0] for x in bases[1:])
                    if not compatible:
                        reason = "Class denominators differ across compared methods"
                if compatible:
                    is_unique = all(c["status"] == "PASS" for c in group)
                    status = "UNIQUE_ORIENTATION" if is_unique else "ORIENTATION_BOUNDS"
                    for case in group:
                        method = case["method"]
                        key = sample, track, method
                        categories[track].update(case["table"])
                        bounded_chrs[key].add(chrom)
                        if case["status"] == "TIED_ORIENTATION":
                            tied_chrs[key].add(chrom)
                        for category, values in case["bounds"].items():
                            acc = bounds[key + category]
                            for i, value in enumerate(values):
                                acc[i] += value
                        if is_unique:
                            unique_chrs[key].add(chrom)
                            for category, values in case["table"].items():
                                acc = point[key + category]
                                for i, value in enumerate(values):
                                    acc[i] += value
                units.append(dict(sample=sample, reference_mode=args.mode, chrom=chrom, track=track,
                                  status=status, methods=",".join(methods), detail=reason))
    point_rows, bound_rows = [], []
    for sample in samples:
        for track in TRACKS:
            methods = PLOT_METHODS + (("panel_only",) if track == "IN_PANEL" and args.include_panel_only else ())
            for method in methods:
                key = sample, track, method
                observed = [c for c in chroms if c in unique_chrs[key]]
                missing = [c for c in chroms if c not in unique_chrs[key]]
                bounded = [c for c in chroms if c in bounded_chrs[key]]
                tied = [c for c in chroms if c in tied_chrs[key]]
                coverage = "NO_DATA" if not observed else ("PARTIAL" if missing else "COMPLETE")
                for level, category in sorted(categories[track]):
                    values = point[key + (level, category)]
                    row = dict(sample=sample, reference_mode=args.mode, track=track, method=method,
                               metric=METRIC, scope=SCOPE, level=level, variant_class=category,
                               n_chromosomes=len(observed), n_expected_chromosomes=len(chroms),
                               chromosomes=",".join(observed) or ".", missing_chromosomes=",".join(missing) or ".",
                               chromosome_coverage=coverage, concordance=ratio(values[1], values[3]),
                               discordance=ratio(values[2], values[3]), discordance_pct=ratio(values[2], values[3], 100))
                    row.update(zip(COUNTS, values))
                    point_rows.append(row)
                    n, low, high = bounds[key + (level, category)]
                    bound_rows.append(dict(sample=sample, reference_mode=args.mode, track=track, method=method,
                                           level=level, variant_class=category, n_chromosomes_bounded=len(bounded),
                                           n_expected_chromosomes=len(chroms), chromosomes_bounded=",".join(bounded) or ".",
                                           missing_chromosomes=",".join(c for c in chroms if c not in bounded_chrs[key]) or ".",
                                           n_tied_chromosomes_this_method=len(tied), tied_chromosomes_this_method=",".join(tied) or ".",
                                           n_scored_bounded=n, n_discordant_lower=low, n_discordant_upper=high,
                                           discordance_lower=ratio(low, n), discordance_upper=ratio(high, n),
                                           discordance_lower_pct=ratio(low, n, 100), discordance_upper_pct=ratio(high, n, 100),
                                           interval_type="orientation_identifiability_bounds_NOT_confidence_interval"))
    for track in TRACKS:
        write_rows(args.outdir / (track + ".individual.discordance.tsv"), POINT_FIELDS, [r for r in point_rows if r["track"] == track])
    write_rows(args.outdir / "individual.overall.discordance.tsv", POINT_FIELDS, [r for r in point_rows if r["level"] == "overall"])
    write_rows(args.outdir / "individual.orientation_bounds.tsv", BOUND_FIELDS, bound_rows)
    write_rows(args.outdir / "individual.overall.hamming.tsv", BOUND_FIELDS, [r for r in bound_rows if r["level"] == "overall"])
    write_rows(args.outdir / "paired_units.tsv", ["sample", "reference_mode", "chrom", "track", "status", "methods", "detail"], units)
    return dict(Counter(r["status"] for r in units))

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("action", choices=("audit", "resume", "merge"))
    parser.add_argument("--root", type=Path, required=True, help="Original results root or its strict/joint directory")
    parser.add_argument("--samples", type=Path, required=True, help="One child ID per line, or child-first custom trio file")
    parser.add_argument("--mode", choices=("strict", "joint"), default="strict")
    parser.add_argument("--chromosomes", nargs="+", default=["chr" + str(i) for i in range(1, 23)])
    parser.add_argument("--workflow-dir", type=Path, help="Original apgp1_bcftools_whatshap_v2_1 directory; needed for resume")
    parser.add_argument("--annotation-tsv", type=Path, help="Use the same annotation as the original run")
    parser.add_argument("--retry-failed", action="store_true", help="Retry existing QC failures after independently fixing their cause")
    parser.add_argument("--include-panel-only", action="store_true", help="Include panel_only in the paired IN_PANEL merge (default compares only the 3 plotted methods)")
    parser.add_argument("-o", "--outdir", type=Path, required=True)
    args = parser.parse_args()
    args.root = args.root.resolve()
    if not args.root.is_dir():
        parser.error("results root is not a directory")
    samples = []
    with args.samples.open() as handle:
        for line in handle:
            if line.strip() and not line.lstrip().startswith("#"):
                samples.append(line.split()[0])
    if not samples or len(samples) != len(set(samples)):
        parser.error("sample list must be nonempty with unique child IDs")
    chroms = list(dict.fromkeys(args.chromosomes))
    args.outdir.mkdir(parents=True, exist_ok=True)
    runs = resolve_runs(args, set(samples), set(chroms))
    cases = {}
    for sample in samples:
        for chrom in chroms:
            directory = runs.get((sample, chrom))
            for track in TRACKS:
                for method in ALL_METHODS + (("panel_only",) if track == "IN_PANEL" else ()):
                    key = sample, chrom, track, method
                    cases[key] = load_case(directory, sample, chrom, track, method)
    if args.action == "resume":
        if not args.workflow_dir or not (args.workflow_dir / "classification" / "classify_matched_tsv.py").is_file():
            parser.error("resume requires --workflow-dir pointing to the original classifier package")
        annotations = {c["annotation"] for c in cases.values() if c["annotation"]}
        annotation = str(args.annotation_tsv.resolve()) if args.annotation_tsv else os.environ.get("ANNOTATION_TSV", "")
        if not annotation:
            if len(annotations) > 1:
                parser.error("multiple original annotations found; choose the correct --annotation-tsv")
            annotation = next(iter(annotations), "")
        if annotation and not Path(annotation).is_file():
            parser.error("annotation file is missing: " + annotation)
        for key, case in list(cases.items()):
            cases[key] = resume_case(case, args, annotation)
    emit_audit(cases, args)
    emit_stage1_coverage(runs, args, samples, chroms)
    report = dict(reference_mode=args.mode, expected_individuals=len(samples), expected_chromosomes=chroms,
                  expected_sample_chromosome_units=len(samples) * len(chroms),
                  discovered_sample_chromosome_runs=len(runs), classification_statuses=dict(Counter(c["status"] for c in cases.values())),
                  purpose="Unique-orientation conditional estimates plus explicit whole-block orientation bounds; no forced tie resolution")
    if args.action == "merge":
        report["paired_units"] = merge(cases, args, samples, chroms)
    with (args.outdir / "report.json").open("w") as handle:
        json.dump(report, handle, indent=2)
    print(json.dumps(report, indent=2))
    print("Output: " + str(args.outdir.resolve()))

if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, csv.Error) as exc:
        print("ERROR: " + str(exc), file=sys.stderr)
        sys.exit(1)
