#!/usr/bin/env python3
"""Integration fixture: use real bcftools and WhatsHap from the active environment."""
import argparse
import csv
import json
import os
import subprocess
from pathlib import Path
import pysam

WORKFLOW = Path(__file__).resolve().parents[1]

def read(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

def fixture(root):
    import pysam.bcftools
    root.mkdir(parents=True, exist_ok=True)
    header = pysam.VariantHeader()
    header.contigs.add("chr22", length=100000)
    header.formats.add("GT", 1, "String", "Genotype")
    header.info.add("SVTYPE", 1, "String", "SV class")
    header.info.add("SVLEN", 1, "Integer", "SV length")
    for sample in ("S1", "S2", "S3"):
        header.add_sample(sample)
    records = [
        (100,"A","C","anchor"), (120,"A","G","fixed_nonpanel"),
        (1000,"A","C","SNP"), (1200,"A","A"+"C"*50,"INS"),
        (1400,"A","AC","INDEL"), (1600,"A"+"C"*50,"A","DEL"),
        (1800,"A","G","SNP"), (2000,"A","T","SNP"),
        (2200,"a","c","SNP"), (2400,"A"+"C"*50,"A"+"G"*50,"INV"),
        (2600,"A","G","SNP"), (2800,"A","AT","INDEL"),
        (3000,"A","C","ref_partial"), (3200,"A","G","est_partial"),
        (3400,"A","T","both_missing"), (3600,"A","C","dup1"),
        (3600,"A","G","dup2"), (3800,"A","C","exact_dup1"),
        (3800,"A","C","exact_dup2"), (4000,"A","G","no_estimate"),
        (4200,"A","T","unphased"), (4400,"A","C","hom"),
    ]
    for label in ("reference","estimate","scaffold","panel"):
        h = header.copy()
        output = root/(label+".bcf")
        with pysam.VariantFile(output, "wb", header=h) as out:
            for pos, ref, alt, kind in records:
                if label=="estimate" and kind=="no_estimate":
                    continue
                if label=="scaffold" and pos not in (100,120):
                    continue
                if label=="panel" and pos not in (100,2200,2400,2600,2800,3000,3200,3400):
                    continue
                if label in ("estimate","panel") and pos==2200:
                    ref, alt = ref.upper(), alt.upper()
                alleles = (ref,alt,"G") if label=="panel" and pos==2200 else (ref,alt)
                r=out.new_record(contig="chr22",start=pos-1,stop=pos-1+len(ref),id=kind,alleles=alleles)
                if kind in ("INS","DEL","INV"):
                    r.info["SVTYPE"]=kind
                    r.info["SVLEN"]=50
                for sample in header.samples:
                    gt=(0,1)
                    if label=="reference" and kind in ("ref_partial","both_missing"):
                        gt=(0,None)
                    if label=="estimate":
                        if pos in (1200,2400): gt=(1,0)
                        if kind=="est_partial": gt=(1,None)
                        if kind=="both_missing": gt=(None,None)
                        if kind=="exact_dup2": gt=(1,0)
                        if sample=="S2" and pos==2400: gt=(0,0)
                        if sample=="S3" and pos in (2400,2600,2800): gt=(0,0)
                    if kind=="hom": gt=(0,0)
                    if label=="scaffold" and pos==120: gt=(1,None)
                    r.samples[sample]["GT"]=gt
                    r.samples[sample].phased=not (label=="estimate" and kind=="unphased")
                out.write(r)
        pysam.bcftools.index("-f",str(output))
    (root/"samples.txt").write_text("S1\nS2\nS3\n")
    return root/"samples.txt"

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workdir",type=Path,required=True)
    a=p.parse_args()
    root=a.workdir.resolve()
    ids=fixture(root/"input")
    env=os.environ.copy()
    for key,filename in (("REFERENCE","reference"),("ESTIMATE","estimate"),("SCAFFOLD","scaffold"),("PANEL","panel")):
        env[key]=str(root/"input"/(filename+".bcf"))
    env["MISSING_PS"]="chromosome"
    output=root/"results"
    def run(command, expected=0):
        result=subprocess.run(command,env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        if result.returncode!=expected:
            (root/"last_failed_command.log").write_text(result.stdout)
            raise AssertionError(str(command)+"\n"+result.stdout[-12000:])
        return result
    run(["bash",str(WORKFLOW/"run_chr.sh"),"chr22",str(ids),str(output)])
    n_expected={"S1":(10,6,4),"S2":(9,6,3),"S3":(7,6,1)}
    scopes=["ALL_NON_SCAFFOLD","OUT_OF_PANEL","IN_PANEL_NON_SCAFFOLD"]
    for sample, ns in n_expected.items():
        for scope,n in zip(scopes,ns):
            group=output/"assembly"/"chr22"/sample/scope
            lines=(group/"reference.keys.tsv").read_text().splitlines()
            positions=[int(x.split("\t")[1]) for x in lines]
            assert len(positions)==n,(sample,scope,positions)
            assert not set(positions)&{100,120,3000,3200,3400,3600,3800,4000,4200,4400}
    group=output/"assembly/chr22/S1"
    for scope,N,S,F in [("ALL_NON_SCAFFOLD",10,4,2),("OUT_OF_PANEL",6,2,1),("IN_PANEL_NON_SCAFFOLD",4,2,1)]:
        row=read(group/scope/"statistical.pairwise.tsv")[0]
        assert int(row["covered_variants"])==N and int(row["all_switches"])==S,row
        assert row["all_switchflips"]=="0/"+str(F),row
    classes=read(output/"flip_calls/assembly/chr22/S1/ALL_NON_SCAFFOLD/statistical.flip.classes.tsv")
    sv=next(x for x in classes if x["level"]=="broad" and x["variant_class"]=="SV")
    assert int(sv["F_isolated"])==2 and int(sv["N_variants"])==3
    assert abs(float(sv["isolated_FER"])-2/3)<1e-10
    fixed=read(output/"prepared/chr22/summary.tsv")
    assert next(x["value"] for x in fixed if x["metric"]=="actual_scaffold_alleles_outside_panel")=="1"
    assert next(x["value"] for x in fixed if x["metric"]=="excluded_duplicate_POS")=="2"
    missing={x["metric"]:int(x["value"]) for x in read(group/"input/reference.call_qc.tsv")}
    assert missing["n_partially_missing_GT"]==2
    no_pairs=json.loads((output/"flip_calls/assembly/chr22/S3/IN_PANEL_NON_SCAFFOLD/statistical.flip.qc.json").read_text())
    assert no_pairs["status"]=="PASS" and no_pairs["totals"]["N_variants"]==0
    assert no_pairs["totals"]["N_input_markers"]==1
    run([env.get("PYTHON","python3"),str(WORKFLOW/"02.flip_by_variant.py"),"merge",
         "--root",str(output/"flip_calls"),"--samples",str(ids),"--chromosomes","chr22",
         "-o",str(output/"autosome")])
    rows=read(output/"autosome/ser_fer.individual.assembly.tsv")
    assert len(rows)==9 and all(x["chromosome_coverage"]=="COMPLETE" for x in rows)
    bad=next(x for x in rows if x["sample"]=="S3" and x["scope"]=="IN_PANEL_NON_SCAFFOLD")
    assert bad["FER_per_variant"]=="NA" and bad["n_chromosomes_with_pairs"]=="0"
    run([env.get("PYTHON","python3"),str(WORKFLOW/"04.plot_results.py"),
         "--summary-dir",str(output/"autosome"),"-o",str(output/"plots")])
    expected_plots = {kind+".assembly."+scope+".pdf"
                      for kind in ("ser_fer", "isolated_FER")
                      for scope in ("ALL_NON_SCAFFOLD", "OUT_OF_PANEL", "IN_PANEL_NON_SCAFFOLD")}
    assert {p.name for p in (output/"plots").glob("*.pdf")} == expected_plots
    # Explicit phase-block mode requires PS tags on the comparison genotypes.
    run([env.get("PYTHON","python3"),str(WORKFLOW/"cohort_tools.py"),"calls",
         "--input",str(group/"input/reference.single.bcf"),"--report",str(root/"missing_PS.tsv"),
         "--missing-ps","error"],expected=2)
    run([env.get("PYTHON","python3"),str(WORKFLOW/"02.flip_by_variant.py"),"merge",
         "--root",str(output/"flip_calls"),"--samples",str(ids),
         "-o",str(output/"incomplete_merge")],expected=2)
    incomplete=read(output/"incomplete_merge/ser_fer.individual.assembly.tsv")
    assert all(x["chromosome_coverage"]=="PARTIAL" and x["n_chromosomes"]=="1" for x in incomplete)
    print("PASS: exact strata, 3 samples, native WhatsHap counts, missing GT, duplicated POS, case normalization, multiallelic panel membership, fixed non-panel scaffold, isolated SV flips, no-pair NA, merge coverage and plotting.")
    print("Results: "+str(output))

if __name__=="__main__":
    main()
