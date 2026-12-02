#!/usr/bin/env python3
"""Collapse exact-allele copies with equivalent genotype, phase and variant class.

Conflicting copies are excluded from phase evaluation and recorded in an audit.
The source VCF/BCF is read and a separate indexed comparison BCF is written."""
import argparse
import csv
import hashlib
import itertools
import json
import os
import sys
import tempfile
from pathlib import Path

try:
    import pysam
    import pysam.bcftools
except ImportError:
    sys.exit("Install pysam in the same Python environment: python3 -m pip install pysam")

VERSION = "1.0.0"
PHASE_TAGS = ("GT", "PS", "HP")
CLASS_TAGS = ("SVTYPE", "SVLEN")

def freeze(value):
    return tuple(freeze(x) for x in value) if isinstance(value, (list, tuple)) else value

def phase_signature(record, sample):
    call = record.samples[sample]
    return (call.phased,) + tuple(freeze(call.get(tag)) if tag in record.format else None for tag in PHASE_TAGS)

def class_signature(record):
    return (record.stop,) + tuple(freeze(record.info.get(tag)) if tag in record.header.info else None for tag in CLASS_TAGS)

def snapshot(record, sample):
    sig = phase_signature(record, sample)
    return dict(id=record.id or ".", phased=sig[0], **dict(zip(PHASE_TAGS, sig[1:])))

def index(path):
    pysam.bcftools.index("-f", "-c", str(path))

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Indexed, position-sorted VCF.gz or BCF")
    parser.add_argument("--chrom", required=True)
    parser.add_argument("--out-prefix", required=True, help="New output prefix, without .bcf")
    parser.add_argument("--sample", action="append", help="Retain/check only these samples; repeatable. Default: ALL samples")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    prefix = Path(args.out_prefix).resolve()
    prefix.parent.mkdir(parents=True, exist_ok=True)
    output = Path(str(prefix)+".dedup.bcf")
    conflict_path = Path(str(prefix)+".conflicts.bcf")
    report_path = Path(str(prefix)+".duplicates.tsv")
    meta_path = Path(str(prefix)+".qc.json")
    destinations = [output, Path(str(output)+".csi"), conflict_path, Path(str(conflict_path)+".csi"), report_path, meta_path]
    if Path(args.input).resolve() in destinations:
        parser.error("Input must differ from every output path")
    for path in destinations:
        if path.exists() and not args.force:
            parser.error(f"Output exists: {path}; use a new prefix or --force")
    for path in destinations:
        if path.exists():
            path.unlink()
    counts = dict(input_records=0, candidate_unique_alleles=0, exact_duplicate_groups=0,
                  redundant_copies_collapsed=0, conflicting_duplicate_groups=0,
                  positions_with_multiple_distinct_alleles=0)
    meta = dict(version=VERSION, arguments=vars(args), qc_status="ERROR", counts=counts,
                duplicate_key="CHROM,POS,REF,ordered ALT tuple",
                compared_phase_fields=["phased"]+list(PHASE_TAGS),
                compared_class_fields=["END/record.stop"]+list(CLASS_TAGS),
                other_fields_policy="Keep the first record including ID/QUAL/FILTER/other annotations; no consensus. Output is for phase evaluation only.",
                all_input_samples_checked=not bool(args.sample))
    temporary = None
    conflict_writer = None
    try:
        with pysam.VariantFile(args.input) as source:
            samples = list(source.header.samples)
            if args.sample:
                requested = list(dict.fromkeys(args.sample))
                missing = sorted(set(requested)-set(samples))
                if missing:
                    raise ValueError(f"Missing samples: {missing}")
                source.subset_samples(requested)
                samples = list(source.header.samples)
            meta["samples_checked_and_retained"] = samples
            if args.chrom not in source.header.contigs:
                raise ValueError(f"Contig absent from header: {args.chrom}")
            handle, temporary = tempfile.mkstemp(prefix=prefix.name+".", suffix=".bcf", dir=prefix.parent)
            os.close(handle)
            fields = ["chrom", "pos", "ref_length", "alt_lengths", "allele_sha256", "ids", "n_records", "status", "n_conflicting_samples", "details_json"]
            with pysam.VariantFile(temporary, "wb", header=source.header) as dest, open(report_path, "w", newline="") as report:
                writer = csv.DictWriter(report, fieldnames=fields, delimiter="\t")
                writer.writeheader()
                previous = -1
                for pos, group in itertools.groupby(source.fetch(args.chrom), key=lambda r:r.pos):
                    if pos < previous:
                        raise ValueError("Input is not position sorted")
                    previous = pos
                    records = list(group)
                    counts["input_records"] += len(records)
                    alleles = {}
                    for record in records:
                        alleles.setdefault((record.ref, record.alts or ()), []).append(record)
                    counts["positions_with_multiple_distinct_alleles"] += int(len(alleles)>1)
                    for (ref, alts), copies in alleles.items():
                        counts["candidate_unique_alleles"] += 1
                        first = copies[0]
                        if len(copies)>1:
                            counts["exact_duplicate_groups"] += 1
                            class_conflict = any(class_signature(r)!=class_signature(first) for r in copies[1:])
                            bad_samples = [s for s in samples if any(phase_signature(r,s)!=phase_signature(first,s) for r in copies[1:])]
                            conflict = class_conflict or bool(bad_samples)
                            details = dict(class_fields_differ=class_conflict)
                            if class_conflict:
                                details["class_values"] = [dict(id=r.id or ".", END=r.stop,
                                                               **{k:r.info.get(k) if k in r.header.info else None for k in CLASS_TAGS}) for r in copies]
                            if bad_samples:
                                details["sample_phase_differences"] = {s:[snapshot(r,s) for r in copies] for s in bad_samples}
                            digest = hashlib.sha256(json.dumps([ref,list(alts)],separators=(",", ":")).encode()).hexdigest()
                            writer.writerow(dict(chrom=args.chrom, pos=pos, ref_length=len(ref), alt_lengths=",".join(str(len(a)) for a in alts),
                                                  allele_sha256=digest, ids=";".join(r.id or "." for r in copies), n_records=len(copies),
                                                  status="CONFLICT" if conflict else "EQUIVALENT", n_conflicting_samples=len(bad_samples),
                                                  details_json=json.dumps(details,separators=(",", ":"))))
                            if conflict:
                                counts["conflicting_duplicate_groups"] += 1
                                if conflict_writer is None:
                                    conflict_writer = pysam.VariantFile(str(conflict_path), "wb", header=source.header)
                                for record in copies:
                                    conflict_writer.write(record)
                            else:
                                counts["redundant_copies_collapsed"] += len(copies)-1
                        dest.write(first)
            if conflict_writer is not None:
                conflict_writer.close()
                conflict_writer = None
                index(conflict_path)
            if counts["conflicting_duplicate_groups"]:
                meta.update(qc_status="FAIL", output_bcf=None,
                            message="Conflicting GT/phase/class found. No dedup BCF released. Inspect duplicates.tsv and conflicts.bcf; no record chosen automatically.")
                return_code = 2
            else:
                index(temporary)
                os.replace(temporary, output)
                os.replace(temporary+".csi", str(output)+".csi")
                meta.update(qc_status="PASS", output_bcf=str(output), output_records=counts["candidate_unique_alleles"],
                            message="Only evaluation-equivalent exact copies collapsed. Distinct ALT alleles at the same POS retained.")
                return_code = 0
    except Exception as exc:
        meta.update(qc_status="ERROR", output_bcf=None, message=str(exc))
        return_code = 1
    finally:
        if conflict_writer is not None:
            conflict_writer.close()
        if temporary:
            Path(temporary).unlink(missing_ok=True)
            Path(temporary+".csi").unlink(missing_ok=True)
        with open(meta_path, "w") as f:
            json.dump(meta, f, indent=2)
    print(f"QC={meta['qc_status']}; duplicate groups={counts['exact_duplicate_groups']}; conflicting groups={counts['conflicting_duplicate_groups']}; redundant copies={counts['redundant_copies_collapsed']}",file=sys.stderr)
    print(meta["message"],file=sys.stderr)
    return return_code

if __name__ == "__main__":
    sys.exit(main())
