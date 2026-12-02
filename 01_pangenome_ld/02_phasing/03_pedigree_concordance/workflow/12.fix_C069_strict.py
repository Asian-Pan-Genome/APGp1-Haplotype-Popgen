#!/usr/bin/env python3
"""Reconstruct the archived C069 pedigree comparison after correcting parental SV calls.

The allele/transmission reconstruction is specific to the archived C069 inputs.
Use --help for the required archived files and the parent-call correction mode."""
import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

SAMPLE = "C069-CHA-NE09-01"
FATHER = "C069-CHA-NE09-02"
MOTHER = "C069-CHA-NE09-03"
TRACKS = {"ALL": ("assembly", "plain", "panel_scaffold"),
          "IN_PANEL": ("assembly", "plain", "panel_scaffold", "panel_only")}

def table(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

def dump(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False)+"\n")

def run(cmd, log, env=None):
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("a") as handle:
        handle.write("\nCOMMAND: "+repr([str(x) for x in cmd])+"\n"); handle.flush()
        result = subprocess.run([str(x) for x in cmd], stdout=handle, stderr=subprocess.STDOUT, env=env)
    if result.returncode:
        raise ValueError("Command failed (exit {}); inspect {}".format(result.returncode, log))

def allele(rec):
    if len(rec.alts or ()) != 1:
        raise ValueError("Non-biallelic evaluated record")
    return rec.contig, rec.pos, rec.ref, rec.alts[0]

def paternal(rec):
    gt = [rec.samples[s].get("GT") for s in (SAMPLE, FATHER, MOTHER)]
    if any(g is None or len(g) != 2 or any(a not in (0, 1) for a in g) for g in gt):
        raise ValueError("Incomplete/non-diploid parental GT at "+str(allele(rec)))
    child, father, mother = gt
    if sorted(child) != [0, 1]:
        raise ValueError("Raw child is not heterozygous at "+str(allele(rec)))
    possible = {a for a in father for b in mother if sorted((a, b)) == [0, 1]}
    if len(possible) != 1:
        raise ValueError("Not uniquely transmission informative: "+str(allele(rec)))
    return next(iter(possible))

def swap_parent_calls(rec):
    f, m = rec.samples[FATHER], rec.samples[MOTHER]
    fv, mv, fp, mp = dict(f), dict(m), f.phased, m.phased
    for name in fv:
        f[name], m[name] = mv[name], fv[name]
    f.phased, m.phased = mp, fp

def copy_file(src, dest):
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dest)

def repair_unit(old, new, chrom, ann, classify, pysam, args, log):
    new.mkdir(parents=True)
    copy_file(old/"run_info.tsv", new/"run_info.tsv")
    with (new/"run_info.tsv").open("a") as h:
        h.write("reference_repair\tC069_SV_parental_transmission_v1\n")
    frozen, track_counts = {}, {}
    for track in TRACKS:
        with pysam.VariantFile(str(old/track/"reference.bcf")) as handle:
            count = 0
            for rec in handle:
                k = allele(rec); call = rec.samples[SAMPLE]
                if k[0] != chrom or not call.phased or call.get("GT") not in ((0, 1), (1, 0)):
                    raise ValueError("Invalid frozen reference marker: "+str(k))
                value = (call["GT"], classify(rec, ann)[0] == "SV")
                if track == "ALL":
                    if k in frozen:
                        raise ValueError("Duplicate evaluated allele: "+str(k))
                    frozen[k] = value
                elif frozen.get(k) != value:
                    raise ValueError("IN_PANEL is not an identical-phase subset of ALL")
                count += 1
            track_counts[track] = count
    if not frozen:
        raise ValueError("Empty ALL benchmark")
    raw_path = old/"input/raw.trio.bcf"
    old_pat = {}
    with pysam.VariantFile(str(raw_path)) as handle:
        if any(s not in handle.header.samples for s in (SAMPLE, FATHER, MOTHER)):
            raise ValueError("Expected C069 child/father/mother IDs absent from raw trio")
        for rec in handle:
            if len(rec.alts or ()) != 1:
                continue
            k = allele(rec)
            if k in frozen:
                if k in old_pat:
                    raise ValueError("Duplicate evaluated raw allele")
                old_pat[k] = paternal(rec)
    if set(old_pat) != set(frozen):
        raise ValueError("Some frozen alleles are absent from raw trio")
    frames = Counter(int(gt[0] == old_pat[k]) for k, (gt, sv) in frozen.items() if not sv)
    if len(frames) != 1:
        raise ValueError("Non-SV reference must have one unambiguous parental frame")
    hap0_paternal = bool(next(iter(frames)))
    new_pat = dict(old_pat)
    if args.parent_gt == "swap-existing-sv" and any(
            int(gt[0] == old_pat[k]) != hap0_paternal for k, (gt, sv) in frozen.items()):
        raise ValueError("Old reference/raw parental frame differs; do not swap an already-corrected raw trio")
    raw_dest = new/"input/raw.trio.bcf"
    raw_dest.parent.mkdir()
    n_swapped = 0
    with pysam.VariantFile(str(raw_path)) as inp:
        with pysam.VariantFile(str(raw_dest), "wb", header=inp.header) as out:
            for rec in inp:
                k = allele(rec) if len(rec.alts or ()) == 1 else None
                if k in frozen and frozen[k][1] and args.parent_gt == "swap-existing-sv":
                    swap_parent_calls(rec); n_swapped += 1
                    new_pat[k] = paternal(rec)
                    if new_pat[k] != 1-old_pat[k]:
                        raise ValueError("Corrected parental transmission check failed")
                out.write(rec)
    run([args.bcftools, "index", "-f", raw_dest], log)
    for source in (old/"input").glob("raw.eligible.bcf*"):
        copy_file(source, new/"input"/source.name)
    if not (new/"input/raw.eligible.bcf").is_file():
        raise ValueError("Original raw.eligible.bcf is required")
    stats = {}
    audit_path = new/"SV_reference_repair.tsv"
    with audit_path.open("w") as ah:
        ah.write("chrom\ttrack\tPOS\tREF\tALT\told_GT\tnew_GT\told_paternal_allele\tcorrected_paternal_allele\n")
        for track, methods in TRACKS.items():
            group = new/track; group.mkdir()
            for name in ["reference.keys.tsv", "marker_counts.tsv", "excluded_positions.tsv", "NO_ASSESSABLE_PAIRS.txt"]:
                if (old/track/name).is_file(): copy_file(old/track/name, group/name)
            for method in methods:
                for suffix in (".bcf", ".bcf.csi", ".bcf.tbi", ".keys.tsv"):
                    if (old/track/(method+suffix)).is_file():
                        copy_file(old/track/(method+suffix), group/(method+suffix))
            n, sv_n, changed = 0, 0, 0
            with pysam.VariantFile(str(old/track/"reference.bcf")) as inp:
                with pysam.VariantFile(str(group/"reference.bcf"), "wb", header=inp.header) as out:
                    for rec in inp:
                        k = allele(rec); before = rec.samples[SAMPLE]["GT"]
                        if frozen[k][1]:
                            pat = new_pat[k]
                            desired = (pat, 1-pat) if hap0_paternal else (1-pat, pat)
                            rec.samples[SAMPLE]["GT"] = desired
                            rec.samples[SAMPLE].phased = True
                            changed += before != desired; sv_n += 1
                            ah.write("\t".join(map(str, [chrom, track, k[1], k[2], k[3],
                                     "|".join(map(str,before)), "|".join(map(str,desired)), old_pat[k], pat]))+"\n")
                        out.write(rec); n += 1
            run([args.bcftools, "index", "-f", group/"reference.bcf"], log)
            if n != track_counts[track]: raise ValueError("Marker denominator changed")
            # Check exact marker identity, count, GT and ordering in all estimates.
            expected = (old/track/"reference.keys.tsv").read_bytes()
            for method in methods:
                if (group/(method+".keys.tsv")).read_bytes() != expected:
                    raise ValueError("Frozen estimate/reference keys differ")
                if n < 2: continue
                run([args.whatshap, "compare", "--sample", SAMPLE, "--names", "pedigree,"+method,
                     "--tsv-pairwise", group/(method+".pairwise.tsv"),
                     "--switch-error-bed", group/(method+".switches.bed"),
                     "--longest-block-tsv", group/(method+".longest-block.tsv"),
                     group/"reference.bcf", group/(method+".bcf")], group/(method+".whatshap.log"))
                pair = table(group/(method+".pairwise.tsv"))
                original = table(old/track/(method+".pairwise.tsv"))
                if len(pair) != 1 or int(pair[0]["covered_variants"]) != n or int(pair[0]["intersection_blocks"]) != 1 or pair[0]["covered_variants"] != original[0]["covered_variants"]:
                    raise ValueError("WhatsHap marker coverage changed")
            stats[track] = dict(N_variants=n, N_SV=sv_n, changed_SV_phase=changed)
    (new/"SER_FER.complete").touch()
    env = os.environ.copy()
    env.update(BCFTOOLS=args.bcftools, WHATSHAP=args.whatshap, PYTHON=sys.executable)
    if args.annotation_tsv: env["ANNOTATION_TSV"] = str(args.annotation_tsv)
    else: env.pop("ANNOTATION_TSV", None)
    run(["bash", args.workflow_dir/"02.discordance.sh", new], log, env)
    if not (new/"DISCORDANCE.complete").is_file(): raise ValueError("Discordance stage incomplete")
    stats.update(chrom=chrom, hap0_paternal=hap0_paternal, corrected_raw_SV_parent_calls=n_swapped,
                 parent_gt_mode=args.parent_gt, correction_scope="Frozen evaluated SV alleles only")
    dump(new/"C069_SV_parent_repair.json", stats)
    (new/"C069_SV_PARENT_REPAIR.complete").touch()
    print(chrom+": corrected reference, WhatsHap and discordance PASS", flush=True)
    return stats

def snapshot_metadata(src, dest, predicate, exclude_sample=False):
    if not src.is_dir(): return
    for p in src.rglob("*"):
        if p.is_file() and not p.name.endswith(".old") and predicate(p):
            rel = p.relative_to(src)
            if exclude_sample and SAMPLE in rel.parts: continue
            target = dest/rel; target.parent.mkdir(parents=True, exist_ok=True)
            target.symlink_to(p.resolve())

def rewrite_paths(root, replacements, summaries=False):
    for p in root.rglob("*"):
        if p.is_file() and not p.is_symlink() and (p.suffix == ".json" or p.name.endswith(".pairwise.tsv") or summaries and p.suffix == ".tsv"):
            old = p.read_text(); new = old
            for source, target in replacements:
                new = new.replace(str(source), str(target))
            if old != new: p.write_text(new)

def check_other_individuals(old_dir, new_dir):
    keys = ("sample", "reference_mode", "track", "scope", "method", "level", "variant_class")
    for p in new_dir.glob("*.tsv"):
        previous = old_dir/p.name
        if "individual" not in p.name or not previous.is_file(): continue
        def indexed(path):
            result = {}
            for row in table(path):
                if row.get("sample") == SAMPLE: continue
                k = tuple(row.get(c, "") for c in keys)
                if k in result: raise ValueError("Duplicate individual summary key")
                result[k] = row
            return result
        if indexed(previous) != indexed(p):
            raise ValueError("Non-C069 summary rows would change: "+str(previous)+"; check merge settings/summary directory")

def publish(jobs, report_path):
    backups, installed = [], []
    new_files, existing = [], set()
    for source, target, whole_directory in jobs:
        for p in source.rglob("*"):
            if p.is_file(): new_files.append((p, target/p.relative_to(source)))
        candidates = target.rglob("*") if whole_directory and target.is_dir() else [target/p.relative_to(source) for p in source.rglob("*") if p.is_file()]
        existing.update(p for p in candidates if p.is_file() and not p.name.endswith(".old"))
    targets = [str(p) for _, p in new_files]
    if len(targets) != len(set(targets)): raise ValueError("Output directories overlap")
    dump(report_path, dict(status="PUBLISHING", backups=[str(p)+".old" for p in sorted(existing)], new_files=targets))
    for p in sorted(existing):
        b = Path(str(p)+".old")
        p.rename(b)
        backups.append((p,b))
    for src, dest in sorted(new_files, key=lambda x: (x[1].name.endswith(".complete"), str(x[1]))):
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(src), str(dest))
        installed.append(dest)
    dump(report_path, dict(status="COMPLETE", archived_files=len(backups), installed_files=len(installed),
                          sample=SAMPLE, mode="strict", backup_suffix=".old"))

def main():
    package = Path(__file__).resolve().parent
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", type=Path, required=True, help="Existing results root, or its strict directory")
    p.add_argument("--workflow-dir", type=Path, required=True)
    p.add_argument("--flip-root", type=Path, required=True, help="Existing 08 run output root: flip_calls, not its summary")
    p.add_argument("--flip-summary", type=Path, required=True)
    p.add_argument("--discordance-summary", type=Path, required=True)
    p.add_argument("--audit-outdir", type=Path, required=True, help="New/previous audit_C069 output directory")
    p.add_argument("--parent-gt", choices=("swap-existing-sv", "already-corrected"), default="swap-existing-sv",
                   help="Default restores SV parent calls in existing raw.trio.bcf; already-corrected uses those GTs directly")
    p.add_argument("--annotation-tsv", type=Path)
    p.add_argument("--discordance-merge", choices=("auto", "04", "07"), default="auto")
    p.add_argument("--chromosomes", nargs="+", default=["chr"+str(i) for i in range(1,23)])
    p.add_argument("--bcftools", default=os.environ.get("BCFTOOLS", "bcftools"))
    p.add_argument("--whatshap", default=os.environ.get("WHATSHAP", "whatshap"))
    args = p.parse_args()
    for name in ("root", "workflow_dir", "flip_root", "flip_summary", "discordance_summary", "audit_outdir"):
        setattr(args, name, getattr(args,name).resolve())
    if (args.root/"strict").is_dir(): args.root /= "strict"
    if args.flip_root.name == "strict": args.flip_root = args.flip_root.parent
    args.chromosomes = list(dict.fromkeys(args.chromosomes))
    if any(c not in {"chr"+str(i) for i in range(1,23)} for c in args.chromosomes): p.error("Use chr1..chr22")
    if len({args.flip_summary,args.discordance_summary,args.audit_outdir}) != 3: p.error("Summary/audit directories must be distinct")
    sys.path.insert(0,str(args.workflow_dir/"classification"))
    import pysam
    from phase_utils import classify, load_annotations
    originals = {}
    for chrom in args.chromosomes:
        unit = args.root/chrom/SAMPLE
        if not (unit/"SER_FER.complete").is_file(): p.error("Original 01 stage missing: "+str(unit))
        with (unit/"run_info.tsv").open() as h: meta=dict(r[:2] for r in csv.reader(h,delimiter="\t") if len(r)>=2)
        if (meta.get("sample"),meta.get("reference_mode"),meta.get("chromosome")) != (SAMPLE,"strict",chrom): p.error("Unexpected run_info")
        originals[chrom] = unit
    if not args.annotation_tsv:
        annotations=set()
        for unit in originals.values():
            for q in unit.glob("*/*.classification.whatshap_qc.json"):
                a=json.loads(q.read_text()).get("arguments",{}).get("annotation_tsv")
                if a: annotations.add(a)
        if len(annotations)>1: p.error("Multiple annotations; explicitly supply --annotation-tsv")
        if annotations: args.annotation_tsv=Path(next(iter(annotations))).resolve()
    if args.annotation_tsv: args.annotation_tsv=args.annotation_tsv.resolve()
    ann=load_annotations(str(args.annotation_tsv) if args.annotation_tsv else "")
    cohort_table=args.flip_summary/"ALL.individual.flip.tsv"
    if cohort_table.is_file(): samples=sorted({r["sample"] for r in table(cohort_table)})
    else:
        samples=set()
        for info in args.root.rglob("run_info.tsv"):
            with info.open() as h: m=dict(r[:2] for r in csv.reader(h,delimiter="\t") if len(r)>=2)
            if m.get("reference_mode")=="strict": samples.add(m["sample"])
        samples=sorted(samples)
    if SAMPLE not in samples: p.error("C069 absent from cohort manifest")
    panel_table=args.flip_summary/"IN_PANEL.individual.flip.tsv"
    include_panel=any(r.get("method")=="panel_only" for r in table(panel_table)) if panel_table.is_file() else any((args.flip_root/"strict"/c/SAMPLE/"IN_PANEL/panel_only.flip.qc.json").exists() for c in args.chromosomes)
    merge07=args.discordance_merge=="07" or args.discordance_merge=="auto" and (args.discordance_summary/"individual.orientation_bounds.tsv").exists()
    stage=Path(tempfile.mkdtemp(prefix="C069_strict_repair_",dir=args.root.parent))
    print("Staging: "+str(stage),flush=True)
    log=stage/"repair.log"; strict_stage=stage/"results/strict"; flip_stage=stage/"flip_calls"
    stats=[]
    for chrom,unit in originals.items(): stats.append(repair_unit(unit,strict_stage/chrom/SAMPLE,chrom,ann,classify,pysam,args,log))
    sample_file=stage/"C069.list"; sample_file.write_text(SAMPLE+"\n")
    cohort_file=stage/"cohort.list"; cohort_file.write_text("\n".join(samples)+"\n")
    common=["--mode","strict","--chromosomes",*args.chromosomes]
    command=[sys.executable,package/"08.classify_flip_by_variant.py","run","--root",strict_stage,
             "--samples",sample_file,"--workflow-dir",args.workflow_dir,"-o",flip_stage,*common]
    if include_panel: command.append("--include-panel-only")
    if args.annotation_tsv: command.extend(["--annotation-tsv",args.annotation_tsv])
    run(command,log)
    run([sys.executable,package/"10.audit_sample_phase.py","--root",strict_stage,"--workflow-dir",args.workflow_dir,
         "--sample",SAMPLE,"--mode","strict","--chromosomes",*args.chromosomes,
         "--tracks","ALL","IN_PANEL","-o",stage/"audit"],log)
    snapshot_metadata(args.flip_root/"strict",flip_stage/"strict",lambda q:q.name.endswith((".flip.qc.json",".flip.classes.tsv")),True)
    run([sys.executable,package/"08.classify_flip_by_variant.py","merge","--root",flip_stage,"--samples",cohort_file,
         "-o",stage/"flip_summary",*common,*( ["--include-panel-only"] if include_panel else [])],log)
    view=stage/"cohort_view"
    meta_pred=lambda q:q.name in {"run_info.tsv","SER_FER.complete","DISCORDANCE.complete","NO_ASSESSABLE_PAIRS.txt"} or ".classification." in q.name
    snapshot_metadata(args.root,view,meta_pred,True)
    snapshot_metadata(strict_stage,view,meta_pred)
    if merge07:
        run([sys.executable,package/"07.recover_merge_discordance.py","merge","--root",view,"--samples",cohort_file,
             "-o",stage/"discordance_summary",*common,*( ["--include-panel-only"] if include_panel else [])],log)
    else:
        run([sys.executable,package/"04.summarize_discordance.py",view,"-o",stage/"discordance_summary",
             "--chromosomes",*args.chromosomes],log)
    replacements=[(strict_stage,args.root),(flip_stage,args.flip_root),(view,args.root)]
    for d in [strict_stage,flip_stage]: rewrite_paths(d,replacements)
    for d in [stage/"flip_summary",stage/"discordance_summary"]: rewrite_paths(d,replacements,True)
    check_other_individuals(args.flip_summary,stage/"flip_summary")
    check_other_individuals(args.discordance_summary,stage/"discordance_summary")
    for name in ("ALL.individual.flip.tsv","IN_PANEL.individual.flip.tsv"):
        for row in table(stage/"flip_summary"/name):
            if row["sample"]==SAMPLE and row["chromosome_coverage"]!="COMPLETE": raise ValueError("Repaired C069 flip summary incomplete")
    dump(stage/"audit/repair.details.json",dict(sample=SAMPLE,reference_mode="strict",chromosomes=stats,
         cohort_individuals=len(samples),include_panel_only=include_panel,discordance_merger="07" if merge07 else "04",
         estimand="Existing strict matched marker sets; per-chromosome counts recomputed with WhatsHap"))
    copy_file(log,stage/"audit/repair.log")
    jobs=[]
    for chrom,unit in originals.items():
        jobs.append((strict_stage/chrom/SAMPLE,unit,True))
        jobs.append((flip_stage/"strict"/chrom/SAMPLE,args.flip_root/"strict"/chrom/SAMPLE,True))
    jobs.extend([(stage/"flip_summary",args.flip_summary,False),(stage/"discordance_summary",args.discordance_summary,False),
                 (stage/"audit",args.audit_outdir,False)])
    publish(jobs,stage/"publication.json")
    print("COMPLETE: C069 strict repaired; previous files retained with .old suffix",flush=True)
    print("Flip / SER / FER summary: "+str(args.flip_summary))
    print("Discordance summary: "+str(args.discordance_summary))
    print("Audit: "+str(args.audit_outdir))
    shutil.rmtree(stage)
    return 0

if __name__=="__main__":
    try: sys.exit(main())
    except (OSError,ValueError,ImportError,csv.Error) as exc:
        print("ERROR: "+str(exc),file=sys.stderr);sys.exit(1)
