#!/usr/bin/env python3
"""Classify blockwise phase disagreement from matched WhatsHap outputs.

Uses one haplotype orientation per block and reports SNP, indel and SV counts."""
import argparse
import csv
import gzip
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

from phase_utils import (
    GROUPS, VERSION, Reader, classify, gt, is_het, load_annotations, write_tsv,
)
from phase_utils import DuplicateAudit, ScaffoldExclusions, scaffold_gt_exclusion

def read_table(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as f:
        header = None
        for line in f:
            if not line.strip() or line.startswith("##"):
                continue
            cells = line.rstrip("\r\n").split("\t") if "\t" in line else line.split()
            if header is None:
                header = [x.lstrip("#").strip() for x in cells]
                if len(header) != len(set(header)):
                    raise ValueError(f"Duplicate column names in {path}")
                continue
            if len(cells) != len(header):
                raise ValueError(f"{path}: expected {len(header)} columns, found {len(cells)}; terminal wrapping is not a TSV newline")
            yield dict(zip(header, cells))

def integer(row, key):
    if key not in row:
        raise ValueError(f"Required WhatsHap column missing: {key}")
    try:
        return int(row[key])
    except ValueError as e:
        raise ValueError(f"Non-integer {key}={row[key]}") from e

def args_parse():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--context", choices=["matched-benchmark", "legacy-out-of-panel"], default="matched-benchmark")
    p.add_argument("--longest-block", required=True)
    p.add_argument("--pairwise", required=True)
    p.add_argument("--reference", help="Override pairwise file_name0 (comparison reference)")
    p.add_argument("--estimate", help="Override pairwise file_name1 (phased estimate)")
    p.add_argument("--sample")
    p.add_argument("--chrom")
    p.add_argument("--panel-sites")
    p.add_argument("--targets")
    p.add_argument("--scaffold", help="Actual scaffold; required for scaffold alignment, optional for filtering in whatshap mode")
    p.add_argument("--alignment", choices=["whatshap", "scaffold"], default="whatshap",
                   help="whatshap: one minimum-Hamming direction for the whole block; scaffold: direction from scaffold rows only")
    p.add_argument("--position-base", type=int, choices=[0, 1], default=0,
                   help="WhatsHap 2.8 longest-block position is ZERO-based; VCF POS is one-based")
    p.add_argument("--min-anchors", type=int, default=2)
    p.add_argument("--allow-longest-block-only", action="store_true",
                   help="Explicitly allow a largest-block subset if multiple common blocks exist")
    p.add_argument("--input-genotypes")
    p.add_argument("--annotation-tsv")
    p.add_argument("--duplicate-policy", choices=["exclude-conflicts", "identical", "error"], default="exclude-conflicts")
    p.add_argument("--out-prefix", required=True)
    p.add_argument("--force", action="store_true")
    a = p.parse_args()
    if not a.panel_sites and not a.targets:
        p.error("Supply --panel-sites and/or an independently defined out-of-panel --targets VCF; TSV filenames are not a target definition")
    if a.alignment == "scaffold" and not a.scaffold:
        p.error("--alignment scaffold needs --scaffold; target rows alone cannot recover scaffold-relative orientation")
    if a.context == "matched-benchmark" and (not a.targets or a.panel_sites or a.scaffold or a.alignment != "whatshap"):
        p.error("Matched benchmark: provide --targets equal to the full matched reference BCF; omit --panel-sites/--scaffold and use --alignment whatshap")
    if a.min_anchors < 1:
        p.error("--min-anchors must be >=1")
    return a

def main():
    a = args_parse()
    pw = [r for r in read_table(a.pairwise)
          if (not a.sample or r.get("sample") == a.sample) and (not a.chrom or r.get("chromosome") == a.chrom)]
    if len(pw) != 1:
        raise ValueError(f"Expected one pairwise comparison; found {len(pw)}. Specify --sample/--chrom or use a two-dataset file.")
    pair = pw[0]
    sample, chrom = pair["sample"], pair["chromosome"]
    rows = [r for r in read_table(a.longest_block)
            if r.get("sample") == sample and r.get("chromosome") == chrom
            and r.get("dataset_name0") == pair.get("dataset_name0")
            and r.get("dataset_name1") == pair.get("dataset_name1")]
    if not rows:
        raise ValueError("No matching longest-block rows for this sample/chromosome/dataset pair")
    n_blocks = integer(pair, "intersection_blocks")
    covered = integer(pair, "covered_variants")
    n_pairs = integer(pair, "largestblock_assessed_pairs")
    expected_rows = n_pairs + 1 if n_pairs > 0 else 0
    if len(rows) != expected_rows:
        raise ValueError(f"Longest-block TSV has {len(rows)} rows, but pairwise requires {expected_rows}; check truncation/wrong sample or files")
    if integer(pair, "largestblock_diff_genotypes") != 0:
        raise ValueError("Largest block contains genotype differences; this adapter requires genotype-concordant diploid heterozygotes")
    all_scope = n_blocks == 1 and len(rows) == covered
    if not all_scope and not a.allow_longest_block_only:
        raise ValueError(f"There are {n_blocks} common blocks; longest TSV covers {len(rows)}/{covered} evaluable variants. Use BCF mode for all blocks, or explicitly --allow-longest-block-only.")
    scope = "all_common_blocks" if all_scope else "longest_common_block_only"
    positions, flags = [], []
    for r in rows:
        pos = integer(r, "position") + (1 if a.position_base == 0 else 0)
        flag = integer(r, "phase_agreeing")
        if pos < 1 or flag not in {0, 1}:
            raise ValueError("Invalid position or non-binary phase_agreeing")
        positions.append(pos)
        flags.append(flag)
    if positions != sorted(positions) or len(positions) != len(set(positions)):
        raise ValueError("Longest-block positions must be sorted and unique; position-only duplicate rows cannot be assigned to alleles safely")
    n_flag0, n_flag1 = flags.count(0), flags.count(1)
    reported_hamming = integer(pair, "largestblock_hamming")
    # Some releases/outputs retain the opposite whole-block label frame. Check
    # both complements, then choose ONE whole-block orientation, never per class.
    if min(n_flag0, n_flag1) != reported_hamming:
        raise ValueError(f"TSV flags disagree with pairwise Hamming: min({n_flag0},{n_flag1}) != {reported_hamming}. Do not classify this pair without resolving the mismatch.")
    reported_rate = float(pair["largestblock_hamming_rate"])
    if abs(reported_rate - reported_hamming/len(rows)) > 1e-5:
        raise ValueError("Pairwise largestblock_hamming_rate does not match count/number of variants")
    a.reference = a.reference or pair["file_name0"]
    a.estimate = a.estimate or pair["file_name1"]
    prefix = Path(a.out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    for suffix in [".whatshap_classes.tsv", ".whatshap_qc.json", ".whatshap_exclusions.tsv", ".whatshap_sites.tsv.gz", ".duplicate_audit.tsv", ".scaffold_exclusions.tsv"]:
        path = Path(str(prefix)+suffix)
        if path.exists() and a.force:
            path.unlink()
    audit = DuplicateAudit(str(prefix)+".duplicate_audit.tsv")
    scaffold_exclusions = ScaffoldExclusions(str(prefix)+".scaffold_exclusions.tsv")
    readers = {"reference": Reader(a.reference, chrom, [sample], "reference", a.duplicate_policy, audit),
               "estimate": Reader(a.estimate, chrom, [sample], "estimate", a.duplicate_policy, audit)}
    for role in ["reference", "estimate"]:
        if sample not in readers[role].samples:
            raise ValueError(f"Sample {sample} absent from {role}")
    for role, path in [("panel", a.panel_sites), ("targets", a.targets),
                       ("scaffold", a.scaffold), ("input", a.input_genotypes)]:
        if path:
            readers[role] = Reader(path, chrom, [sample] if role in {"scaffold", "input"} else [], role, a.duplicate_policy, audit)
    for role in ["input","scaffold"]:
        if role in readers and sample not in readers[role].samples:
            raise ValueError(f"Sample absent from {role}")
    ann = load_annotations(a.annotation_tsv)
    assignments = []
    anchor_flags = Counter()
    scaffold_ref_frames = defaultdict(Counter)
    observed_tsv_frames = Counter()
    qc = Counter()
    groups_seen = set(GROUPS)
    diagnostics = []
    for pos, flag in zip(positions, flags):
        at = {role: rd.at(pos) for role, rd in readers.items()}
        outside_panel = [(key,sr) for key,sr in at.get("scaffold",{}).items() if a.panel_sites and key not in at["panel"]]
        if outside_panel:
            for key,sr in outside_panel:
                scaffold_exclusions.add(sr,"SCAFFOLD_NOT_IN_PANEL",action="EXCLUDED_KEEP_FIXED_MEMBERSHIP")
                qc["scaffold_alleles_not_in_panel"]+=1
            reason="SCAFFOLD_NOT_IN_PANEL_POSITION_EXCLUDED"
            qc[reason]+=1
            diagnostics.append(dict(sample=sample, chrom=chrom, vcf_pos=pos, id=".", broad_class=".", sv_class=".", sv_type=".", raw_flag=flag, final_agree=".", status=reason))
            continue
        # Historical TSVs contain a POS but no REF/ALT. If any phase-input
        # allele there is ambiguous, the row cannot safely be assigned to a
        # different allele at the same POS. Full-BCF mode retains that allele.
        duplicate_conflicts = {role:sorted(set().union(*(rd.conflicts_for(pos,key,sample) for key in at[role])))
                              for role,rd in readers.items() if role not in {"panel","targets"}
                              and any(rd.conflicts_for(pos,key,sample) for key in at[role])}
        if duplicate_conflicts:
            reason="DUPLICATE_CONFLICT_POSITION_EXCLUDED"
            qc[reason]+=1
            diagnostics.append(dict(sample=sample, chrom=chrom, vcf_pos=pos, id=".", broad_class=".", sv_class=".", sv_type=".", raw_flag=flag, final_agree=".", status=reason))
            continue
        skipped_scaffold_calls=False
        for key,sr in at.get("scaffold",{}).items():
            rr=at["reference"].get(key)
            if rr is None:
                continue
            rc,sc=rr.samples[sample],sr.samples[sample]
            reason,failed=scaffold_gt_exclusion(rc,sc)
            if reason is None and is_het(sc) and not sc.phased:
                reason,failed="SCAFFOLD_UNPHASED_HET",True
            if reason:
                skipped_scaffold_calls=True
                scaffold_exclusions.add(sr,reason,sample,rc,sc,action="QC_FAIL" if failed else "SKIPPED_REFERENCE_INCOMPLETE")
                qc["scaffold_call_inconsistencies"]+=int(failed)
                qc["scaffold_unavailable_calls_reference_incomplete"]+=int(not failed)
        if skipped_scaffold_calls:
            reason="SCAFFOLD_CALL_POSITION_EXCLUDED"
            qc[reason]+=1
            diagnostics.append(dict(sample=sample, chrom=chrom, vcf_pos=pos, id=".", broad_class=".", sv_class=".", sv_type=".", raw_flag=flag, final_agree=".", status=reason))
            continue
        candidates = []
        for key, rr in at["reference"].items():
            qr = at["estimate"].get(key)
            if qr is not None and is_het(rr.samples[sample]) and rr.samples[sample].phased and is_het(qr.samples[sample]) and qr.samples[sample].phased:
                candidates.append((key, rr, qr))
        if len(candidates) != 1:
            reason = "POSITION_UNMAPPED" if not candidates else "POSITION_ALLELE_AMBIGUOUS"
            qc[reason] += 1
            diagnostics.append(dict(sample=sample, chrom=chrom, vcf_pos=pos, id=".", broad_class=".", sv_class=".", sv_type=".", raw_flag=flag, final_agree=".", status=reason))
            continue
        key, rr, qr = candidates[0]
        qc["positions_mapped"] += 1
        raw_equal = int(gt(rr.samples[sample])[0] == gt(qr.samples[sample])[0])
        observed_tsv_frames[int(flag != raw_equal)] += 1
        sr = at.get("scaffold", {}).get(key)
        if sr is not None and sample in readers["scaffold"].samples:
            sc = sr.samples[sample]
            if is_het(sc) and sc.phased:
                anchor_flags[flag] += 1
                rb = str(rr.samples[sample].get("PS") or "IMPLICIT")
                sb = str(sc.get("PS") or "IMPLICIT")
                scaffold_ref_frames[(rb, sb)][int(gt(sc)[0] != gt(rr.samples[sample])[0])] += 1
        broad, sub, svtype, groups = classify(rr, ann)
        groups_seen.update(groups)
        reason = None
        if sr is not None:
            reason = "ACTUAL_SCAFFOLD_EXCLUDED"
        elif a.targets and key not in at["targets"]:
            reason = "NOT_IN_TARGET_LIST"
        elif a.panel_sites and key in at["panel"]:
            reason = "IN_PANEL_EXCLUDED"
        elif key[1] in {"*", ".", "<NON_REF>", "<*>"}:
            reason = "UNSUPPORTED_ALLELE"
        is_target = reason is None
        if is_target and a.input_genotypes:
            ir = at["input"].get(key)
            if ir is None:
                reason = "INPUT_SITE_ABSENT"
            elif not is_het(ir.samples[sample]):
                reason = "INPUT_GT_MISSING_OR_DISCORDANT"
        assignments.append((groups, flag, is_target, reason, len(diagnostics)))
        diagnostics.append(dict(sample=sample, chrom=chrom, vcf_pos=pos, id=rr.id or ".", broad_class=broad,
                                sv_class=sub, sv_type=svtype, raw_flag=flag, final_agree=".", status=reason or "PENDING"))
        if reason:
            qc[reason] += 1
    problems = []
    if qc["scaffold_call_inconsistencies"]:
        problems.append("Actual scaffold and reference calls are inconsistent or scaffold heterozygotes are unphased; inspect scaffold_exclusions.tsv")
    if qc["POSITION_UNMAPPED"] or qc["POSITION_ALLELE_AMBIGUOUS"]:
        problems.append("Some TSV positions cannot be assigned to one current biallelic shared heterozygote; check coordinate base, normalization, duplicates and source files")
    if len(observed_tsv_frames) > 1:
        problems.append("TSV agreement pattern and current VCF phase differ beyond a single whole-block label swap; source VCF may have changed")
    if any(len(v) > 1 for v in scaffold_ref_frames.values()):
        problems.append("Actual scaffold phase is not consistent with assembly reference within a common scaffold/reference block")
    if a.alignment == "scaffold":
        if sum(anchor_flags.values()) < a.min_anchors:
            problems.append("TSV lacks enough actual scaffold anchors; use the original full BCF mode, or label the available result as WhatsHap block-relative concordance")
        if len(anchor_flags) > 1:
            problems.append("Actual scaffold rows support conflicting orientations in this common block")
        selected_flag = next(iter(anchor_flags)) if len(anchor_flags) == 1 and sum(anchor_flags.values()) >= a.min_anchors else None
        metric = "scaffold_relative_phase_concordance"
    else:
        # Original TSV Hamming was checked above. Recalculate ONE direction
        # from the retained eligible targets after duplicate/target filtering.
        eligible_flags=Counter(flag for groups,flag,target,reason,index in assignments if target and reason is None)
        n0,n1=eligible_flags[0],eligible_flags[1]
        selected_flag = (0 if n0 > n1 else 1) if n0 != n1 and n0+n1>=2 else None
        if selected_flag is None:
            problems.append("Retained target block has fewer than 2 rows or tied Hamming orientations; inspect exclusions or use a valid external scaffold direction")
        metric = "reference_relative_block_hamming_concordance" if a.context == "matched-benchmark" else "assembly_relative_block_hamming_concordance"
    counts = defaultdict(Counter)
    exclusions = defaultdict(Counter)
    for groups, flag, target, reason, index in assignments:
        if not target:
            continue
        for g in groups:
            counts[g]["n_target_rows"] += 1
        if reason:
            for g in groups:
                exclusions[g][reason] += 1
        elif selected_flag is None:
            for g in groups:
                exclusions[g]["ORIENTATION_UNDETERMINED"] += 1
            diagnostics[index]["status"] = "ORIENTATION_UNDETERMINED"
        else:
            agree = int(flag == selected_flag)
            diagnostics[index]["final_agree"] = agree
            diagnostics[index]["status"] = "CONCORDANT" if agree else "DISCORDANT"
            for g in groups:
                counts[g]["n_concordant" if agree else "n_discordant"] += 1
    if sum(c["n_concordant"]+c["n_discordant"] for g,c in counts.items() if g == ("overall", "ALL")) == 0:
        problems.append("No scored target rows")
    out_rows, exclusion_rows = [], []
    for g in sorted(groups_seen):
        c = counts[g]
        n = c["n_concordant"]+c["n_discordant"]
        excluded = sum(exclusions[g].values())
        if c["n_target_rows"] != n+excluded:
            raise RuntimeError("Internal target denominator accounting failure")
        out_rows.append(dict(sample=sample, chrom=chrom, metric=metric, scope=scope, level=g[0], variant_class=g[1],
                             n_target_rows=c["n_target_rows"], n_concordant=c["n_concordant"], n_discordant=c["n_discordant"],
                             n_scored=n, n_excluded=excluded, concordance=c["n_concordant"]/n if n else "NA",
                             discordance=c["n_discordant"]/n if n else "NA"))
        exclusion_rows.extend(dict(sample=sample, chrom=chrom, level=g[0], variant_class=g[1], reason=k, n=v) for k,v in sorted(exclusions[g].items()))
    write_tsv(str(prefix)+".whatshap_classes.tsv", ["sample","chrom","metric","scope","level","variant_class","n_target_rows","n_concordant","n_discordant","n_scored","n_excluded","concordance","discordance"], out_rows)
    write_tsv(str(prefix)+".whatshap_exclusions.tsv", ["sample","chrom","level","variant_class","reason","n"], exclusion_rows)
    with gzip.open(str(prefix)+".whatshap_sites.tsv.gz", "wt", newline="") as f:
        w = csv.DictWriter(f, delimiter="\t", fieldnames=["sample","chrom","vcf_pos","id","broad_class","sv_class","sv_type","raw_flag","final_agree","status"])
        w.writeheader()
        w.writerows(diagnostics)
    audit.close()
    scaffold_exclusions.close()
    meta = dict(version=VERSION, arguments=vars(a), sample=sample, chrom=chrom, metric=metric, scope=scope,
                analysis_population=("Exact matched bcftools/WhatsHap benchmark marker set; full set used for one block-wide orientation" if a.context == "matched-benchmark" else "Historical WhatsHap-evaluable out-of-panel subset; not complete non-scaffold evaluation"),
                duplicate_conflict_policy="Exclude the entire historical TSV POS if a phase-input allele there conflicts for this sample; TSV lacks REF/ALT. Use full-BCF mode for exact-allele exclusion.",
                duplicate_counts_by_file={role:dict(rd.stats) for role,rd in readers.items()},
                scaffold_exclusion_counts=dict(scaffold_exclusions.counts),
                scaffold_qc_scope="Only historical TSV positions; position rows with a scaffold allele excluded by panel/call QC are conservatively skipped because TSV lacks REF/ALT",
                scaffold_missing_policy="Unavailable scaffold calls with incomplete reference are reported and skipped; a complete reference with incomplete scaffold remains QC failure",
                qc_status="FAIL" if problems else "PASS", problems=problems, pairwise=pair,
                input_position_base=a.position_base, positions_are_one_based_in_output=True,
                tsv_rows=len(rows), covered_variants=covered, intersection_blocks=n_blocks,
                tsv_flag_counts={"0":n_flag0,"1":n_flag1}, reported_largestblock_hamming=reported_hamming,
                selected_agreement_flag=selected_flag, anchor_flag_counts=dict(anchor_flags), qc_counts=dict(qc),
                current_vcf_frame_counts=dict(observed_tsv_frames), panel_membership_verified=bool(a.panel_sites),
                actual_scaffold_checked=bool(a.scaffold), prephasing_genotypes_checked=bool(a.input_genotypes),
                cohort_completeness="Coverage is conditional on the exact matched WhatsHap marker set, not all genotyped heterozygotes",
                scaffold_assumption_if_not_supplied=("No scaffold exclusions apply to this matched benchmark" if a.context == "matched-benchmark" else "All fixed scaffold alleles are in-panel; out-of-panel target list is independently defined"),
                phase_agreement_policy="One direction from retained eligible targets after duplicate/target filtering; never optimize separately by variant class",
                original_pairwise_counts_are_reused=False)
    with open(str(prefix)+".whatshap_qc.json", "w") as f:
        json.dump(meta, f, indent=2)
    print(f"{sample} {chrom}: {len(rows)} TSV rows, {metric}, scope={scope}, QC={meta['qc_status']}", file=sys.stderr)
    for problem in problems:
        print("QC FAIL: "+problem, file=sys.stderr)
    return 2 if problems else 0

if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, OSError, KeyError) as e:
        print("ERROR: "+str(e), file=sys.stderr)
        sys.exit(1)
