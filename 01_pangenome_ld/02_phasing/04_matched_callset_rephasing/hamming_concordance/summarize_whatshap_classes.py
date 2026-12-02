#!/usr/bin/env python3
"""Pool variant-class counts from existing WhatsHap comparisons by individual."""
import argparse
import csv
import glob
import json
from collections import Counter, defaultdict
from pathlib import Path

from classify_scaffold_phase import write_tsv
from summarize_concordance import quantile

COUNTS = ["n_target_rows", "n_concordant", "n_discordant", "n_scored", "n_excluded"]

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--summaries", nargs="+", required=True, help=".whatshap_classes.tsv files or quoted globs")
    p.add_argument("--out-prefix", required=True)
    p.add_argument("--force", action="store_true")
    a = p.parse_args()
    files = []
    for pattern in a.summaries:
        matches = glob.glob(pattern)
        if not matches:
            p.error(f"No files match {pattern}")
        files.extend(matches)
    if len(files) != len(set(files)):
        p.error("The same file was supplied more than once")
    prefix = Path(a.out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    for suffix in [".whatshap_per_sample.tsv", ".whatshap_cohort.tsv", ".whatshap_metadata.json"]:
        if Path(str(prefix)+suffix).exists() and not a.force:
            p.error(f"Output exists: {prefix}{suffix}; choose a new prefix or --force")
    seen, versions, data = set(), set(), defaultdict(Counter)
    chromosomes = defaultdict(set)
    policy = None
    for path in sorted(files):
        if not path.endswith(".whatshap_classes.tsv"):
            p.error(f"Expected a .whatshap_classes.tsv file: {path}")
        stem = path[:-len(".whatshap_classes.tsv")]
        with open(stem+".whatshap_qc.json") as f:
            meta = json.load(f)
        if meta["qc_status"] != "PASS":
            p.error(f"Refusing QC-failed results: {path}")
        args = meta["arguments"]
        settings = (meta["metric"], meta["scope"], args["min_anchors"], args.get("duplicate_policy","identical"),
                    bool(args.get("panel_sites")), bool(args.get("targets")),
                    bool(args.get("scaffold")), bool(args.get("input_genotypes")), bool(args.get("annotation_tsv")))
        if policy is not None and settings != policy:
            p.error("Different metric, scope or evaluation policies: summarize these outputs separately")
        policy = settings
        versions.add(meta["version"])
        with open(path) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                if (row["sample"], row["chrom"], row["metric"], row["scope"]) != (meta["sample"], meta["chrom"], meta["metric"], meta["scope"]):
                    p.error(f"TSV does not match its QC metadata: {path}")
                key = (row["sample"], row["chrom"], row["level"], row["variant_class"])
                if key in seen:
                    p.error(f"Duplicate sample/chromosome/class: {key}")
                seen.add(key)
                vals = {k:int(row[k]) for k in COUNTS}
                if any(v < 0 for v in vals.values()) or vals["n_scored"] != vals["n_concordant"]+vals["n_discordant"] or vals["n_target_rows"] != vals["n_scored"]+vals["n_excluded"]:
                    p.error(f"Invalid denominator counts in {path}")
                g = (key[0], key[2], key[3])
                data[g].update(vals)
                chromosomes[g].add(key[1])
    if len(versions) != 1:
        p.error("Different evaluator versions were mixed")
    metric, scope = policy[:2]
    per_sample, pooled = [], defaultdict(Counter)
    rates, samples, chroms = defaultdict(list), defaultdict(set), defaultdict(set)
    for (sample, level, cls), c in sorted(data.items()):
        n = c["n_scored"]
        rate = c["n_concordant"]/n if n else "NA"
        per_sample.append(dict(sample=sample, metric=metric, scope=scope, level=level, variant_class=cls,
                               n_chromosomes=len(chromosomes[(sample,level,cls)]), **{k:c[k] for k in COUNTS},
                               concordance=rate, discordance=c["n_discordant"]/n if n else "NA"))
        g = (level,cls)
        pooled[g].update(c)
        samples[g].add(sample)
        chroms[g].update(chromosomes[(sample,level,cls)])
        if n:
            rates[g].append(rate)
    cohort = []
    for g,c in sorted(pooled.items()):
        n = c["n_scored"]
        cohort.append(dict(metric=metric, scope=scope, level=g[0], variant_class=g[1], n_samples=len(samples[g]),
                           n_samples_with_evaluations=len(rates[g]), n_chromosomes=len(chroms[g]),
                           **{k:c[k] for k in COUNTS}, pooled_concordance=c["n_concordant"]/n if n else "NA",
                           pooled_discordance=c["n_discordant"]/n if n else "NA",
                           median_sample_concordance=quantile(rates[g],0.5),
                           q25_sample_concordance=quantile(rates[g],0.25), q75_sample_concordance=quantile(rates[g],0.75)))
    write_tsv(str(prefix)+".whatshap_per_sample.tsv", ["sample","metric","scope","level","variant_class","n_chromosomes"]+COUNTS+["concordance","discordance"], per_sample)
    write_tsv(str(prefix)+".whatshap_cohort.tsv", ["metric","scope","level","variant_class","n_samples","n_samples_with_evaluations","n_chromosomes"]+COUNTS+["pooled_concordance","pooled_discordance","median_sample_concordance","q25_sample_concordance","q75_sample_concordance"], cohort)
    with open(str(prefix)+".whatshap_metadata.json", "w") as f:
        json.dump(dict(version=next(iter(versions)), qc_status="PASS", input_files=sorted(files), metric=metric, scope=scope,
                       rates_are_fractions=True, denominator="Existing WhatsHap-evaluable out-of-panel non-scaffold target observations; not all assembly heterozygotes",
                       counts_are_sample_observations=True, confidence_intervals="not calculated"), f, indent=2)
    print(f"Combined {len(files)} files; metric={metric}, scope={scope}")

if __name__ == "__main__":
    main()
