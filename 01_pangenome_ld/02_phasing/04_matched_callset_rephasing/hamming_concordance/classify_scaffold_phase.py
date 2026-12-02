#!/usr/bin/env python3
"""Measure blockwise Hamming concordance at non-scaffold assembly alleles.

Exact-allele panel membership and sample-specific duplicate conflicts define
the marker sets. Haplotype orientation is chosen once per phase block."""
import argparse
import csv
import gzip
import hashlib
import json
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import pysam
from phase_utils import (GROUPS, VERSION, DuplicateAudit, DuplicateConflict, DuplicateExclusions, Reader,
                        ScaffoldExclusions, block, call_completeness, classify, gt, is_het,
                        load_annotations, missing_gt, scaffold_gt_exclusion, write_tsv)

FIELDS = ["n_target_records", "n_duplicate_conflict", "n_reference_duplicate_conflict",
          "n_reference_missing", "n_reference_hom", "n_reference_other_gt",
          "n_reference_het", "n_preorientation_eligible", "n_concordant", "n_discordant", "n_evaluated", "n_excluded"]
SITE_FIELDS = ["sample", "chrom", "pos", "id", "panel_stratum", "broad_class", "sv_class", "sv_type",
               "reference_block", "estimate_block", "raw_opposite", "allele_sha256", "status"]

def parse_args():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    for name,help_text in [("reference","Original assembly BCF"),("estimate","Final full phased BCF BEFORE out-of-panel filtering"),
                           ("scaffold","Actual BCF supplied to SHAPEIT5 --scaffold; unavailable calls are checked per sample")]:
        p.add_argument("--"+name,required=True,help=help_text)
    p.add_argument("--panel-sites",help="Full normalized panel allele set; membership annotation, NOT a blanket exclusion")
    p.add_argument("--targets",help="Optional exact-allele restriction; omit for complete non-scaffold evaluation")
    p.add_argument("--input-genotypes",help="Actual input GTs before phasing; missing/discordant GTs excluded")
    p.add_argument("--annotation-tsv")
    p.add_argument("--chrom",required=True)
    selection=p.add_mutually_exclusive_group()
    selection.add_argument("--sample",action="append",help="Sample ID, repeatable")
    selection.add_argument("--samples",help="File with one sample ID per line")
    p.add_argument("--alignment",choices=["whatshap","scaffold"],default="whatshap")
    p.add_argument("--target-scope",choices=["all-non-scaffold","out-of-panel","in-panel-non-scaffold"],default="all-non-scaffold")
    p.add_argument("--missing-ps",choices=["error","chromosome"],default="error")
    p.add_argument("--min-anchors",type=int,default=2)
    p.add_argument("--duplicate-policy",choices=["exclude-conflicts","identical","error"],default="exclude-conflicts",
                   help="exclude-conflicts: collapse equivalent copies; exclude conflicting sample/exact alleles and continue")
    p.add_argument("--write-sites",action="store_true")
    p.add_argument("--out-prefix",required=True)
    p.add_argument("--force",action="store_true")
    a=p.parse_args()
    if a.min_anchors<1:
        p.error("--min-anchors must be >=1")
    if a.target_scope!="all-non-scaffold" and not a.panel_sites:
        p.error("Panel-specific scope requires --panel-sites")
    return a

def choose_samples(a):
    with pysam.VariantFile(a.reference) as f:
        reference=list(f.header.samples)
    with pysam.VariantFile(a.estimate) as f:
        estimate=set(f.header.samples)
    if a.samples:
        with open(a.samples) as f:
            selected=[line.split()[0] for line in f if line.strip() and not line.lstrip().startswith("#")]
    elif a.sample:
        selected=a.sample
    else:
        selected=[s for s in reference if s in estimate]
    if not selected or len(set(selected))!=len(selected):
        raise ValueError("No samples or duplicate sample IDs selected")
    missing=[s for s in selected if s not in reference or s not in estimate]
    if missing:
        raise ValueError(f"Samples absent from reference/estimate: {missing[:20]}")
    return selected

def evaluate(a,meta,audit,duplicate_exclusions,scaffold_exclusions):
    samples=choose_samples(a)
    meta["samples"]=samples
    ann=load_annotations(a.annotation_tsv)
    readers={}
    for role,path in [("reference",a.reference),("estimate",a.estimate),("scaffold",a.scaffold),
                      ("panel",a.panel_sites),("targets",a.targets),("input",a.input_genotypes)]:
        if path:
            if role=="input" and Path(path).resolve()==Path(a.reference).resolve():
                readers["input"]=readers["reference"]
                meta["input_reader_shared_with_reference"]=True
                continue
            readers[role]=Reader(path,a.chrom,[] if role in {"panel","targets"} else samples,role,a.duplicate_policy,audit)
            if role not in {"panel","targets"} and not set(samples)<=readers[role].samples:
                raise ValueError(f"{role} lacks selected samples")
    meta["duplicate_check_scope"]="Selected evaluation samples; membership files ignore genotype/phase"
    meta["duplicate_conflict_policy"]="Exclude sample/exact allele on any phase-input conflict; class conflicts exclude all selected samples; keep actual scaffold membership"
    counts=defaultdict(Counter)
    excluded=defaultdict(Counter)
    site_counts=Counter()
    pending=defaultdict(lambda:[0,0])
    anchor=defaultdict(lambda:[0,0])
    scaffold_ref=defaultdict(lambda:[0,0])
    scaffold_links=defaultdict(set)
    implicit=Counter()
    qc=Counter({name:0 for name in [
        "scaffold_alleles_not_in_panel", "scaffold_reference_genotype_disagreements",
        "scaffold_unphased_heterozygotes", "scaffold_missing_gt_observations",
        "scaffold_partial_missing_gt_observations", "scaffold_fully_missing_gt_observations",
        "scaffold_non_diploid_gt_observations", "scaffold_unusable_calls_skipped",
        "scaffold_unusable_calls_reference_incomplete", "scaffold_incomplete_with_complete_reference"]})
    all_groups=set(GROUPS)
    strata=["ALL_NON_SCAFFOLD", "OUT_OF_PANEL", "IN_PANEL_NON_SCAFFOLD"] if a.panel_sites else ["ALL_NON_SCAFFOLD","PANEL_UNKNOWN"]
    prefix=str(a.out_prefix)
    spool=gzip.open(prefix+".sites.pending.tsv.gz","wt",newline="") if a.write_sites else None
    sw=csv.writer(spool,delimiter="\t") if spool else None
    try:
        rrdr=readers["reference"]
        while rrdr.current is not None:
            pos,records=rrdr.current
            at={role:rd.at(pos) for role,rd in readers.items() if role!="reference"}
            for allele,rr in records.items():
                qc["reference_unique_records"]+=1
                qr=at["estimate"].get(allele)
                sr=at["scaffold"].get(allele)
                in_panel=allele in at.get("panel",{})
                conflicted_readers={role:rd for role,rd in readers.items() if role not in {"panel","targets"}
                                    and rd.current is not None and rd.current[0]==pos and allele in rd.current_conflicts}
                def sample_conflicts(s):
                    return {role:reasons for role,rd in conflicted_readers.items()
                            if (reasons:=rd.conflicts_for(pos,allele,s))}
                if a.targets and allele in at["targets"]:
                    qc["declared_target_records_matched_reference"]+=1
                if sr is not None:
                    qc["actual_scaffold_records_in_reference"]+=1
                    if qr is not None:
                        qc["scaffold_records_matched_estimate"]+=1
                    if a.panel_sites and not in_panel:
                        qc["scaffold_alleles_not_in_panel"]+=1
                        scaffold_exclusions.add(sr,"SCAFFOLD_NOT_IN_PANEL",action="EXCLUDED_KEEP_FIXED_MEMBERSHIP")
                        continue
                    qc["scaffold_alleles_in_call_qc_scope"]+=1
                    for s in samples:
                        conflicts=sample_conflicts(s)
                        if conflicts:
                            qc["scaffold_duplicate_conflict_observations"]+=1
                            duplicate_exclusions.add(rr,s,"SCAFFOLD","ACTUAL_SCAFFOLD",conflicts)
                            continue
                        rc,sc=rr.samples[s],sr.samples[s]
                        reason,failed=scaffold_gt_exclusion(rc,sc)
                        if reason:
                            state=call_completeness(sc)
                            if state!="CALLED_DIPLOID":
                                qc["scaffold_unusable_calls_skipped"]+=1
                                qc["scaffold_"+state.lower()+"_observations"]+=1
                                if state in {"PARTIAL_MISSING_GT","FULLY_MISSING_GT"}:
                                    qc["scaffold_missing_gt_observations"]+=1
                                if not failed:
                                    qc["scaffold_unusable_calls_reference_incomplete"]+=1
                                else:
                                    qc["scaffold_incomplete_with_complete_reference"]+=1
                            if failed:
                                qc["scaffold_reference_genotype_disagreements"]+=1
                            scaffold_exclusions.add(sr,reason,s,rc,sc,action="QC_FAIL" if failed else "SKIPPED_REFERENCE_INCOMPLETE")
                            continue
                        if is_het(sc) and not sc.phased:
                            qc["scaffold_unphased_heterozygotes"]+=1
                            scaffold_exclusions.add(sr,"SCAFFOLD_UNPHASED_HET",s,rc,sc,action="QC_FAIL")
                            continue
                        if not (is_het(rc) and rc.phased and is_het(sc) and sc.phased):
                            continue
                        rb=block(rc,"reference",a,implicit)
                        sb=block(sc,"scaffold",a,implicit)
                        sk=(s,rb,sb)
                        scaffold_ref[sk][int(gt(rc)[0]!=gt(sc)[0])]+=1
                        if qr is not None and is_het(qr.samples[s]) and qr.samples[s].phased:
                            qb=block(qr.samples[s],"estimate",a,implicit)
                            bk=(s,rb,qb)
                            anchor[bk][int(gt(rc)[0]!=gt(qr.samples[s])[0])]+=1
                            scaffold_links[sk].add(bk)
                    continue
                if a.targets and allele not in at["targets"]:
                    continue
                if a.target_scope=="out-of-panel" and in_panel:
                    continue
                if a.target_scope=="in-panel-non-scaffold" and not in_panel:
                    continue
                if rr.alts[0] in {"*",".","<NON_REF>","<*>"}:
                    qc["unsupported_target_records"]+=1
                    continue
                panel_stratum=("IN_PANEL_NON_SCAFFOLD" if in_panel else "OUT_OF_PANEL") if a.panel_sites else "PANEL_UNKNOWN"
                if rrdr.class_conflicted(pos,allele):
                    broad,sub,svtype,groups="UNCLASSIFIED_DUPLICATE",".",".",[("overall","ALL"),("broad","UNCLASSIFIED_DUPLICATE")]
                else:
                    broad,sub,svtype,groups=classify(rr,ann)
                all_groups.update(groups)
                keys=[(st,*g) for st in ["ALL_NON_SCAFFOLD",panel_stratum] for g in groups]
                for k in keys:
                    site_counts[k]+=1
                qc["non_scaffold_target_records"]+=1
                ir=at.get("input",{}).get(allele) if a.input_genotypes else None
                for s in samples:
                    rc=rr.samples[s]
                    conflicts=sample_conflicts(s)
                    if conflicts:
                        qc["target_duplicate_conflict_observations"]+=1
                        duplicate_exclusions.add(rr,s,"TARGET",panel_stratum,conflicts,(broad,sub,svtype))
                        for k in keys:
                            counts[(s,k)]["n_duplicate_conflict"]+=1
                    if "reference" in conflicts:
                        category="n_reference_duplicate_conflict"
                    elif not gt(rc) or any(x is None for x in gt(rc)):
                        category="n_reference_missing"
                    elif is_het(rc):
                        category="n_reference_het"
                    elif len(gt(rc))==2 and gt(rc)[0]==gt(rc)[1] and gt(rc)[0] in {0,1}:
                        category="n_reference_hom"
                    else:
                        category="n_reference_other_gt"
                    for k in keys:
                        counts[(s,k)][category]+=1
                    if category!="n_reference_het":
                        if conflicts and sw:
                            digest=hashlib.sha256((rr.ref+"\0"+rr.alts[0]).encode()).hexdigest()
                            sw.writerow([s,a.chrom,rr.pos,rr.id or ".",panel_stratum,broad,sub,svtype,".",".",".",digest,
                                         "DUPLICATE_"+"_".join(sorted(set().union(*conflicts.values())))+"_CONFLICT"])
                        continue
                    qc_call=qr.samples[s] if qr is not None else None
                    reason=None
                    if conflicts:
                        reason="DUPLICATE_"+"_".join(sorted(set().union(*conflicts.values())))+"_CONFLICT"
                    elif not rc.phased:
                        reason="REFERENCE_UNPHASED"
                    elif a.input_genotypes and ir is None:
                        reason="INPUT_SITE_ABSENT"
                    elif a.input_genotypes and missing_gt(ir.samples[s]):
                        reason="INPUT_GT_MISSING_OR_NON_DIPLOID"
                    elif a.input_genotypes and not is_het(ir.samples[s]):
                        reason="INPUT_GT_DISCORDANT"
                    elif qr is None:
                        reason="ESTIMATE_SITE_ABSENT"
                    elif missing_gt(qc_call):
                        reason="ESTIMATE_GT_MISSING_OR_NON_DIPLOID"
                    elif not is_het(qc_call):
                        reason="ESTIMATE_GT_DISCORDANT"
                    elif not qc_call.phased:
                        reason="ESTIMATE_UNPHASED"
                    rb=qb="."
                    raw="."
                    if reason is None:
                        rb=block(rc,"reference",a,implicit)
                        qb=block(qc_call,"estimate",a,implicit)
                        raw=int(gt(rc)[0]!=gt(qc_call)[0])
                        bk=(s,rb,qb)
                        for k in keys:
                            counts[(s,k)]["n_preorientation_eligible"]+=1
                            pending[(bk,k)][raw]+=1
                    else:
                        for k in keys:
                            excluded[(s,k)][reason]+=1
                    if sw:
                        digest=hashlib.sha256((rr.ref+"\0"+rr.alts[0]).encode()).hexdigest()
                        sw.writerow([s,a.chrom,rr.pos,rr.id or ".",panel_stratum,broad,sub,svtype,rb,qb,raw,digest,reason or "PENDING"])
            rrdr.current=rrdr.next_group()
    finally:
        if spool:
            spool.close()
    if a.targets:
        tr=readers["targets"]
        while tr.current is not None:
            tr.current=tr.next_group()
        qc["declared_target_records_total"]=tr.n_records
        qc["declared_target_records_absent_reference"]=tr.n_records-qc["declared_target_records_matched_reference"]
    bad_ref={k for k,v in scaffold_ref.items() if v[0] and v[1]}
    bad_blocks=set().union(*(scaffold_links[k] for k in bad_ref)) if bad_ref else set()
    block_keys=set(anchor)|{b for b,k in pending}
    directions={}
    block_rows=[]
    for b in sorted(block_keys):
        forward,reverse=anchor.get(b,[0,0])
        target_same,target_opposite=pending.get((b,("ALL_NON_SCAFFOLD","overall","ALL")),[0,0])
        n=target_same+target_opposite
        direction=None
        if a.alignment=="scaffold":
            if b in bad_blocks:
                status="SCAFFOLD_REFERENCE_CONFLICT"
            elif forward and reverse:
                status="CONFLICTING_ANCHORS"
            elif forward+reverse<a.min_anchors:
                status="INSUFFICIENT_ANCHORS"
            else:
                status,direction="OK",int(reverse>0)
        elif n<2:
            status="INSUFFICIENT_TARGETS_FOR_HAMMING"
        elif target_same==target_opposite:
            status="HAMMING_ORIENTATION_TIE"
        else:
            status,direction="OK",int(target_opposite>target_same)
        directions[b]=(status,direction)
        block_rows.append(dict(sample=b[0],chrom=a.chrom,reference_block=b[1],estimate_block=b[2],alignment=a.alignment,
                               anchors_same=forward,anchors_opposite=reverse,n_anchors=forward+reverse,
                               eligible_targets_same=target_same,eligible_targets_opposite=target_opposite,
                               orientation=status if direction is None else ("SWAPPED" if direction else "SAME"),status=status))
    for (b,k),v in pending.items():
        status,direction=directions[b]
        if status=="OK":
            counts[(b[0],k)]["n_concordant"]+=v[direction]
            counts[(b[0],k)]["n_discordant"]+=v[1-direction]
        else:
            excluded[(b[0],k)][status]+=sum(v)
    if a.write_sites:
        with gzip.open(prefix+".sites.pending.tsv.gz","rt") as f,gzip.open(prefix+".sites.tsv.gz","wt",newline="") as out:
            writer=csv.writer(out,delimiter="\t")
            writer.writerow(SITE_FIELDS)
            for row in csv.reader(f,delimiter="\t"):
                if row[-1]=="PENDING":
                    status,direction=directions[(row[0],row[8],row[9])]
                    row[-1]=("CONCORDANT" if int(row[10])==direction else "DISCORDANT") if status=="OK" else status
                writer.writerow(row)
        Path(prefix+".sites.pending.tsv.gz").unlink()
    metric="assembly_relative_block_hamming_concordance" if a.alignment=="whatshap" else "scaffold_relative_phase_concordance"
    summary,exclusion_rows=[],[]
    for s in samples:
        for st in strata:
            for g in sorted(all_groups):
                k=(st,*g)
                c=counts[(s,k)]
                n=c["n_concordant"]+c["n_discordant"]
                e=sum(excluded[(s,k)].values())
                if (c["n_reference_het"]!=n+e or
                    site_counts[k]!=sum(c[x] for x in ["n_reference_duplicate_conflict","n_reference_missing","n_reference_hom","n_reference_other_gt","n_reference_het"]) or
                    not c["n_reference_duplicate_conflict"]<=c["n_duplicate_conflict"]<=site_counts[k]):
                    raise RuntimeError("Target/genotype/phase denominator accounting failure")
                row=dict(sample=s,chrom=a.chrom,metric=metric,target_scope=a.target_scope,stratum=st,level=g[0],variant_class=g[1],**{x:c[x] for x in FIELDS})
                row.update(n_target_records=site_counts[k],n_evaluated=n,n_excluded=e,
                           concordance=c["n_concordant"]/n if n else "NA",discordance=c["n_discordant"]/n if n else "NA",
                           evaluation_fraction=n/c["n_reference_het"] if c["n_reference_het"] else "NA")
                summary.append(row)
                exclusion_rows.extend(dict(sample=s,chrom=a.chrom,stratum=st,level=g[0],variant_class=g[1],reason=r,n=v) for r,v in sorted(excluded[(s,k)].items()))
    write_tsv(prefix+".summary.tsv",["sample","chrom","metric","target_scope","stratum","level","variant_class"]+FIELDS+["concordance","discordance","evaluation_fraction"],summary)
    write_tsv(prefix+".exclusions.tsv",["sample","chrom","stratum","level","variant_class","reason","n"],exclusion_rows)
    write_tsv(prefix+".blocks.tsv",["sample","chrom","reference_block","estimate_block","alignment","anchors_same","anchors_opposite","n_anchors","eligible_targets_same","eligible_targets_opposite","orientation","status"],block_rows)
    n_evaluated=sum(r["n_evaluated"] for r in summary if r["stratum"]=="ALL_NON_SCAFFOLD" and r["level"]=="overall")
    n_conflicts=sum(r["status"] in {"CONFLICTING_ANCHORS","SCAFFOLD_REFERENCE_CONFLICT"} for r in block_rows)
    problems=[]
    if bad_ref:
        problems.append("Actual scaffold phase conflicts with assembly reference within a common block")
    if not qc["actual_scaffold_records_in_reference"]:
        problems.append("No actual scaffold alleles match the reference; verify scaffold path and allele normalization")
    if qc["scaffold_incomplete_with_complete_reference"]:
        problems.append("Actual scaffold has incomplete/non-diploid GT while the corresponding reference is fully called diploid; inspect scaffold_exclusions.tsv")
    if qc["scaffold_unphased_heterozygotes"]:
        problems.append("Actual scaffold contains unphased heterozygotes")
    if qc["scaffold_reference_genotype_disagreements"]:
        problems.append("Actual scaffold genotypes disagree with the supplied assembly reference")
    if a.alignment=="scaffold" and n_conflicts:
        problems.append("Scaffold anchors do not define a consistent orientation")
    if qc["actual_scaffold_records_in_reference"] and not qc["scaffold_records_matched_estimate"]:
        problems.append("Estimate contains no actual scaffold records; use the FULL output before out-of-panel filtering")
    if not n_evaluated:
        problems.append("No evaluated target heterozygotes; inspect exclusions and phase blocks")
    warnings=[]
    if qc["scaffold_alleles_not_in_panel"]:
        warnings.append("Actual scaffold alleles absent from panel were excluded from call QC and anchor orientation, and retained in the fixed-allele exclusion set")
    if qc["scaffold_unusable_calls_reference_incomplete"]:
        warnings.append("Scaffold calls with incomplete/non-diploid GT and incomplete reference were skipped and reported; this is not a strictly no-missing scaffold")
    meta.update(metric=metric,target_scope=a.target_scope,qc_status="FAIL" if problems else "PASS",problems=problems,warnings=warnings,
                qc_counts=dict(qc),implicit_ps_calls=dict(implicit),n_evaluated=n_evaluated,
                n_scaffold_reference_conflicts=len(bad_ref),n_conflicting_common_blocks=n_conflicts,
                panel_membership_verified=bool(a.panel_sites),prephasing_genotypes_checked=bool(a.input_genotypes),
                duplicate_counts_by_file={role:dict(rd.stats) for role,rd in readers.items()},
                duplicate_exclusion_counts=dict(duplicate_exclusions.counts),
                scaffold_exclusion_counts=dict(scaffold_exclusions.counts),
                scaffold_panel_policy="If panel supplied, actual scaffold alleles not in panel are excluded from anchors/call QC but remain fixed and never become targets",
                scaffold_missing_policy="Skip unavailable sample calls; both sides incomplete is reported without QC failure; complete reference with incomplete scaffold remains QC failure",
                scaffold_call_qc_scope="Reference-matched actual scaffold alleles shared with panel when supplied, after duplicate-conflict exclusion; selected samples only",
                target_definition="All reference alleles minus ACTUAL scaffold; optional targets/scope further restrict. Panel membership is a stratum.",
                orientation_population="All preorientation-eligible target heterozygotes in each common block, before panel/type stratification; scaffold mode uses anchors instead",
                missing_reference_policy="Count separately as n_reference_missing; never count as phase concordant or discordant",
                ambiguous_reference_policy="Count as n_reference_duplicate_conflict, not n_reference_het/hom/missing; no representative GT chosen",
                ambiguous_class_policy="Reference END/SVTYPE/SVLEN conflict is UNCLASSIFIED_DUPLICATE, never assigned to a potentially arbitrary variant class",
                singleton_and_hamming_tie_policy="In whatshap alignment, fewer than 2 targets or tied orientations are excluded and reported",
                counting_unit="biallelic records / sample-site observations; BND mates are not collapsed")
    closed=set()
    for rd in readers.values():
        if id(rd) not in closed:
            rd.close()
            closed.add(id(rd))
    print(f"{a.chrom}: {len(samples)} samples; {qc['non_scaffold_target_records']} non-scaffold target alleles; {n_evaluated} scored; alignment={a.alignment}; QC={meta['qc_status']}",file=sys.stderr)
    if qc["scaffold_alleles_not_in_panel"]:
        print(f"Excluded {qc['scaffold_alleles_not_in_panel']} actual scaffold alleles absent from panel from call QC and anchors; retained fixed membership, not target sites. See scaffold_exclusions.tsv.",file=sys.stderr)
    if qc["scaffold_unusable_calls_skipped"]:
        print(f"Unavailable scaffold calls skipped: {qc['scaffold_unusable_calls_skipped']}; corresponding reference also incomplete: {qc['scaffold_unusable_calls_reference_incomplete']}. See scaffold_exclusions.tsv.",file=sys.stderr)
    if duplicate_exclusions.counts:
        print(f"Duplicate conflicts excluded: {qc['target_duplicate_conflict_observations']} target and {qc['scaffold_duplicate_conflict_observations']} scaffold sample/alleles; inspect duplicate_exclusions.tsv and duplicate_audit.tsv.",file=sys.stderr)
    for problem in problems:
        print("QC FAIL: "+problem,file=sys.stderr)
    return 2 if problems else 0

def main():
    a=parse_args()
    prefix=Path(a.out_prefix)
    prefix.parent.mkdir(parents=True,exist_ok=True)
    suffixes=[".summary.tsv",".exclusions.tsv",".blocks.tsv",".metadata.json",".duplicate_audit.tsv",".duplicate_exclusions.tsv",".scaffold_exclusions.tsv",".sites.tsv.gz",".sites.pending.tsv.gz"]
    for suffix in suffixes:
        path=Path(str(prefix)+suffix)
    for suffix in suffixes:
        Path(str(prefix)+suffix).unlink(missing_ok=True)
    meta=dict(version=VERSION,utc=datetime.now(timezone.utc).isoformat(),arguments=vars(a),pysam_version=pysam.__version__,qc_status="ERROR",problems=[])
    audit=DuplicateAudit(str(prefix)+".duplicate_audit.tsv")
    duplicate_exclusions=DuplicateExclusions(str(prefix)+".duplicate_exclusions.tsv")
    scaffold_exclusions=ScaffoldExclusions(str(prefix)+".scaffold_exclusions.tsv")
    try:
        code=evaluate(a,meta,audit,duplicate_exclusions,scaffold_exclusions)
    except Exception as exc:
        meta.update(qc_status="FAIL" if isinstance(exc,DuplicateConflict) else "ERROR",problems=[str(exc)])
        print("ERROR: "+str(exc),file=sys.stderr)
        code=2 if isinstance(exc,DuplicateConflict) else 1
    finally:
        audit.close()
        duplicate_exclusions.close()
        scaffold_exclusions.close()
        with open(str(prefix)+".metadata.json","w") as f:
            json.dump(meta,f,indent=2)
        Path(str(prefix)+".sites.pending.tsv.gz").unlink(missing_ok=True)
    return code

if __name__=="__main__":
    try:
        sys.exit(main())
    except (ValueError,OSError) as exc:
        print("ERROR: "+str(exc),file=sys.stderr)
        sys.exit(1)
