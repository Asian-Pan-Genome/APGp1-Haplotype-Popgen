#!/usr/bin/env python3
"""Sum non-scaffold Hamming-concordance counts across chromosomes."""
import argparse
import csv
import glob
import json
from collections import Counter,defaultdict
from pathlib import Path
from classify_scaffold_phase import FIELDS
from phase_utils import write_tsv

COUNTS=FIELDS

def quantile(values,p):
    values=sorted(values)
    if not values:
        return "NA"
    x=(len(values)-1)*p
    k=int(x)
    return values[k]+(values[min(k+1,len(values)-1)]-values[k])*(x-k)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--summaries",nargs="+",required=True)
    p.add_argument("--out-prefix",required=True)
    p.add_argument("--force",action="store_true")
    a=p.parse_args()
    files=[]
    for pattern in a.summaries:
        found=glob.glob(pattern)
        if not found:
            p.error(f"No files match {pattern}")
        files.extend(found)
    if len(files)!=len(set(files)):
        p.error("An input file was supplied more than once")
    prefix=Path(a.out_prefix)
    prefix.parent.mkdir(parents=True,exist_ok=True)
    for suffix in [".per_sample.tsv",".cohort.tsv",".exclusions.tsv",".metadata.json"]:
        if Path(str(prefix)+suffix).exists() and not a.force:
            p.error(f"Output exists: {prefix}{suffix}")
    data=defaultdict(Counter)
    chromosomes=defaultdict(set)
    unique_sites={}
    exclusions=Counter()
    seen=set()
    policy=None
    versions=set()
    for path in sorted(files):
        if not path.endswith(".summary.tsv"):
            p.error(f"Expected .summary.tsv: {path}")
        stem=path[:-len(".summary.tsv")]
        with open(stem+".metadata.json") as f:
            meta=json.load(f)
        if meta["qc_status"]!="PASS":
            p.error(f"Refusing QC-failed/incomplete result: {path}")
        if not str(meta["version"]).startswith("3."):
            p.error("Only V3 full-BCF summaries are supported")
        args=meta["arguments"]
        settings=(meta["metric"],args["target_scope"],args["missing_ps"],args["min_anchors"],args["duplicate_policy"],
                  bool(args.get("panel_sites")),bool(args.get("targets")),bool(args.get("input_genotypes")),bool(args.get("annotation_tsv")))
        if policy is not None and settings!=policy:
            p.error("Different metric, target scope or evaluation policies were mixed")
        policy=settings
        versions.add(meta["version"])
        with open(path) as f:
            for row in csv.DictReader(f,delimiter="\t"):
                if row["metric"]!=meta["metric"] or row["target_scope"]!=args["target_scope"] or row["sample"] not in meta["samples"] or row["chrom"]!=args["chrom"]:
                    p.error("TSV does not match metadata")
                fullkey=tuple(row[x] for x in ["sample","chrom","stratum","level","variant_class"])
                if fullkey in seen:
                    p.error(f"Duplicate sample/chromosome/stratum/class: {fullkey}")
                seen.add(fullkey)
                key=(fullkey[0],*fullkey[2:])
                vals={x:int(row.get(x,0)) for x in COUNTS}
                if (min(vals.values())<0 or vals["n_evaluated"]!=vals["n_concordant"]+vals["n_discordant"] or
                    vals["n_reference_het"]!=vals["n_evaluated"]+vals["n_excluded"] or
                    vals["n_target_records"]!=sum(vals[x] for x in ["n_reference_duplicate_conflict","n_reference_missing","n_reference_hom","n_reference_other_gt","n_reference_het"]) or
                    not vals["n_reference_duplicate_conflict"]<=vals["n_duplicate_conflict"]<=vals["n_target_records"]):
                    p.error("Invalid denominator counts")
                data[key].update(vals)
                chromosomes[key].add(fullkey[1])
                site_key=fullkey[1:]
                if site_key in unique_sites and unique_sites[site_key]!=vals["n_target_records"]:
                    p.error("Unique target record counts differ among samples for a chromosome/stratum/class")
                unique_sites[site_key]=vals["n_target_records"]
        with open(stem+".exclusions.tsv") as f:
            for row in csv.DictReader(f,delimiter="\t"):
                key=tuple(row[x] for x in ["sample","stratum","level","variant_class","reason"])
                exclusions[key]+=int(row["n"])
    if len(versions)!=1:
        p.error("Different evaluator versions were mixed")
    metric,scope=policy[:2]
    per_sample=[]
    totals=defaultdict(Counter)
    rates=defaultdict(list)
    members=defaultdict(set)
    chroms=defaultdict(set)
    for key,c in sorted(data.items()):
        sample,st,level,cls=key
        n=c["n_evaluated"]
        rate=c["n_concordant"]/n if n else "NA"
        per_sample.append(dict(sample=sample,metric=metric,target_scope=scope,stratum=st,level=level,variant_class=cls,
                               n_chromosomes=len(chromosomes[key]),**{x:c[x] for x in COUNTS},concordance=rate,
                               discordance=c["n_discordant"]/n if n else "NA",evaluation_fraction=n/c["n_reference_het"] if c["n_reference_het"] else "NA"))
        g=(st,level,cls)
        totals[g].update({x:c[x] for x in COUNTS[1:]})
        members[g].add(sample)
        chroms[g].update(chromosomes[key])
        if n:
            rates[g].append(rate)
    cohort=[]
    for g,c in sorted(totals.items()):
        n=c["n_evaluated"]
        n_unique=sum(v for (chrom,st,level,cls),v in unique_sites.items() if (st,level,cls)==g)
        cohort.append(dict(metric=metric,target_scope=scope,stratum=g[0],level=g[1],variant_class=g[2],
                           n_samples=len(members[g]),n_samples_with_evaluations=len(rates[g]),n_chromosomes=len(chroms[g]),
                           n_unique_target_records=n_unique,**{x:c[x] for x in COUNTS[1:]},
                           pooled_concordance=c["n_concordant"]/n if n else "NA",pooled_discordance=c["n_discordant"]/n if n else "NA",
                           median_sample_concordance=quantile(rates[g],0.5),q25_sample_concordance=quantile(rates[g],0.25),q75_sample_concordance=quantile(rates[g],0.75)))
    lead=["metric","target_scope","stratum","level","variant_class"]
    write_tsv(str(prefix)+".per_sample.tsv",["sample"]+lead+["n_chromosomes"]+COUNTS+["concordance","discordance","evaluation_fraction"],per_sample)
    write_tsv(str(prefix)+".cohort.tsv",lead+["n_samples","n_samples_with_evaluations","n_chromosomes","n_unique_target_records"]+COUNTS[1:]+["pooled_concordance","pooled_discordance","median_sample_concordance","q25_sample_concordance","q75_sample_concordance"],cohort)
    write_tsv(str(prefix)+".exclusions.tsv",["sample","stratum","level","variant_class","reason","n"],
              [dict(zip(["sample","stratum","level","variant_class","reason","n"],[*k,v])) for k,v in sorted(exclusions.items())])
    with open(str(prefix)+".metadata.json","w") as f:
        json.dump(dict(version=next(iter(versions)),qc_status="PASS",metric=metric,target_scope=scope,input_files=sorted(files),
                       rates_are_fractions=True,confidence_intervals="not calculated",notes="ALL_NON_SCAFFOLD includes its panel strata; variant levels overlap. Do not add overlapping rows."),f,indent=2)
    print(f"Combined {len(files)} V3 files; metric={metric}; target_scope={scope}")

if __name__=="__main__":
    main()
