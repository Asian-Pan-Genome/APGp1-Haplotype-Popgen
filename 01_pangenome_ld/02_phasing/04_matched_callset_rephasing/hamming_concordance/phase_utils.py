"""Shared allele matching, variant classification and phase-block utilities.

Keys use chromosome, position, REF and ALT. Duplicate conflicts and unusable
scaffold calls are tracked per sample without changing source genotypes."""
import csv
import gzip
import hashlib
import json
import sys
from collections import Counter
import pysam
from safe_dedup_phasing import phase_signature, class_signature
VERSION = "3.2.0"
GROUPS = [("overall", "ALL"), ("broad", "SNP"), ("broad", "INDEL"), ("broad", "SV"), ("broad", "OTHER_SMALL"), ("sv_class", "INS"), ("sv_class", "DEL"), ("sv_class", "OTHER")]

def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)

def scalar(x):
    return x[0] if isinstance(x, (tuple, list)) and x else x

def number(x):
    if x in (None, "", "."):
        return None
    try:
        return int(float(str(scalar(x)).split(",")[0]))
    except (ValueError, TypeError):
        return None

def info_value(rec, name):
    """Handle input VCFs without an SVTYPE/SVLEN header definition."""
    return rec.info.get(name) if name in rec.header.info else None

def load_annotations(path):
    if not path:
        return {}
    result = {}
    with open_text(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        aliases = {str(x).lstrip("#").upper(): x for x in (reader.fieldnames or [])}
        for k in ["CHROM", "POS", "REF", "ALT"]:
            if k not in aliases:
                raise ValueError(f"Annotation needs column {k}; ID-only matches are not used.")
        for row in reader:
            row = {k: row[v] for k, v in aliases.items()}
            key = (row["CHROM"], int(row["POS"]), row["REF"], row["ALT"])
            if key in result:
                raise ValueError(f"Duplicate annotation key at {key[0]}:{key[1]}")
            result[key] = row
    return result

def trim_alleles(ref, alt):
    k = 0
    while k < min(len(ref), len(alt)) and ref[k] == alt[k]:
        k += 1
    ref, alt = ref[k:], alt[k:]
    k = 0
    while k < min(len(ref), len(alt)) and ref[-1-k] == alt[-1-k]:
        k += 1
    return (ref[:-k], alt[:-k]) if k else (ref, alt)

def classify(rec, annotation):
    """Assign a broad variant class and SV subtype from alleles and INFO tags."""
    key = (rec.contig, rec.pos, rec.ref, rec.alts[0])
    ann = annotation.get(key, {})
    svtype = str(scalar(ann.get("SVTYPE") or info_value(rec, "SVTYPE") or "")).upper()
    svtype = svtype.split(":")[0]
    alt = rec.alts[0]
    symbolic = alt.startswith("<")
    bnd = "[" in alt or "]" in alt
    if not svtype and symbolic:
        svtype = alt.strip("<>").split(":")[0].upper()
    if bnd:
        svtype = "BND"
    size = number(ann.get("SVLEN"))
    if size is None:
        size = number(info_value(rec, "SVLEN"))
    if size is not None:
        size = abs(size)
    elif symbolic and rec.stop > rec.pos:
        size = rec.stop - rec.pos
    ref_trim, alt_trim = ("", "") if symbolic or bnd else trim_alleles(rec.ref, alt)
    if not symbolic and not bnd and size is None:
        size = max(len(ref_trim), len(alt_trim))
    group = str(ann.get("GROUP") or "").upper()
    if group and group not in {"SNP", "INDEL", "SV", "OTHER_SMALL"}:
        raise ValueError(f"Invalid annotation GROUP={group} at {rec.contig}:{rec.pos}")
    if not group:
        if not symbolic and not bnd and len(rec.ref) == len(alt) == 1 and alt not in {"*", "."}:
            group = "SNP"
        elif bnd or (symbolic and size is None) or (size is not None and size >= 50):
            group = "SV"
        elif (not ref_trim or not alt_trim) and not symbolic and not bnd and ref_trim != alt_trim:
            group = "INDEL"
        elif symbolic and svtype in {"INS", "DEL"} and size is not None and size < 50:
            group = "INDEL"
        else:
            group = "OTHER_SMALL"
    if group == "SV":
        if not svtype and not symbolic and not bnd:
            svtype = "INS" if not ref_trim else ("DEL" if not alt_trim else "COMPLEX")
        subclass = svtype if svtype in {"INS", "DEL"} else "OTHER"
    else:
        subclass = "."
    groups = [("overall", "ALL"), ("broad", group)]
    if group == "SV":
        groups += [("sv_class", subclass), ("sv_type", svtype or "UNKNOWN")]
    return group, subclass, svtype or ".", groups

class DuplicateConflict(ValueError):
    pass

class DuplicateAudit:
    def __init__(self, path):
        self.handle = open(path, "w", newline="")
        self.writer = csv.DictWriter(self.handle, delimiter="\t", fieldnames=[
            "role", "chrom", "pos", "allele_sha256", "first_id", "duplicate_id", "status", "details_json"])
        self.writer.writeheader()

    def add(self, role, first, duplicate, status, details):
        self.writer.writerow(dict(role=role, chrom=first.contig, pos=first.pos,
            allele_sha256=hashlib.sha256((first.ref+"\0"+details["matched_ALT"]).encode()).hexdigest(),
            first_id=first.id or ".", duplicate_id=duplicate.id or ".", status=status,
            details_json=json.dumps(details, separators=(",", ":"))))
        self.handle.flush()

    def close(self):
        self.handle.close()

def duplicate_reasons(first, duplicate, sample):
    """Describe conflicts without treating a homozygous GT change as a switch."""
    a, b = phase_signature(first, sample), phase_signature(duplicate, sample)
    if a == b:
        return set()
    reasons = set()
    normalize = lambda g: tuple(sorted(g, key=lambda x: -1 if x is None else x)) if g is not None else None
    if normalize(a[1]) != normalize(b[1]):
        reasons.add("GT")
    if a[0] != b[0] or a[2:] != b[2:] or (a[1] != b[1] and normalize(a[1]) == normalize(b[1])):
        reasons.add("PHASE")
    return reasons

class DuplicateExclusions:
    """One row per excluded sample/exact allele; allele strings stay in the BCF."""
    def __init__(self, path):
        self.handle = open(path, "w", newline="")
        self.fields = ["sample", "chrom", "pos", "id", "ref_length", "alt_length", "allele_sha256",
                       "context", "panel_stratum", "broad_class", "sv_class", "sv_type",
                       "conflict_roles", "conflict_reasons", "details_json"]
        self.writer = csv.DictWriter(self.handle, delimiter="\t", fieldnames=self.fields)
        self.writer.writeheader()
        self.counts = Counter()

    def add(self, record, sample, context, stratum, conflicts, classification=None):
        broad, sub, svtype = classification[:3] if classification else (".", ".", ".")
        reasons = sorted(set().union(*(set(v) for v in conflicts.values())))
        self.writer.writerow(dict(sample=sample, chrom=record.contig, pos=record.pos, id=record.id or ".",
            ref_length=len(record.ref), alt_length=len(record.alts[0]),
            allele_sha256=hashlib.sha256((record.ref+"\0"+record.alts[0]).encode()).hexdigest(),
            context=context, panel_stratum=stratum, broad_class=broad, sv_class=sub, sv_type=svtype,
            conflict_roles=",".join(sorted(conflicts)), conflict_reasons=",".join(reasons),
            details_json=json.dumps({k:sorted(v) for k,v in sorted(conflicts.items())}, separators=(",", ":"))))
        self.counts[context+"_sample_alleles"] += 1
        for reason in reasons:
            self.counts[context+"_"+reason] += 1

    def close(self):
        self.handle.close()

class ScaffoldExclusions:
    """Allele-wide exclusions and unavailable sample calls, with separate units."""
    def __init__(self, path):
        self.handle = open(path, "w", newline="")
        fields = ["scope", "sample", "chrom", "pos", "id", "ref_length", "alt_length", "allele_sha256",
                  "reason", "reference_gt", "scaffold_gt", "reference_phased", "scaffold_phased", "action"]
        self.writer = csv.DictWriter(self.handle, delimiter="\t", fieldnames=fields)
        self.writer.writeheader()
        self.counts = Counter()

    def add(self, record, reason, sample=None, reference_call=None, scaffold_call=None, action="SKIP"):
        def format_gt(call):
            if call is None:
                return "."
            values = gt(call)
            return ("|" if call.phased else "/").join("." if x is None else str(x) for x in values) if values else "."
        scope = "SAMPLE_CALL" if sample is not None else "ALLELE"
        self.writer.writerow(dict(scope=scope, sample=sample or ".", chrom=record.contig, pos=record.pos,
            id=record.id or ".", ref_length=len(record.ref), alt_length=len(record.alts[0]),
            allele_sha256=hashlib.sha256((record.ref+"\0"+record.alts[0]).encode()).hexdigest(), reason=reason,
            reference_gt=format_gt(reference_call), scaffold_gt=format_gt(scaffold_call),
            reference_phased=reference_call.phased if reference_call is not None else ".",
            scaffold_phased=scaffold_call.phased if scaffold_call is not None else ".", action=action))
        self.counts[scope+":"+reason+":"+action] += 1

    def close(self):
        self.handle.close()

def call_completeness(call):
    values = gt(call)
    if not values or all(x is None for x in values):
        return "FULLY_MISSING_GT"
    if any(x is None for x in values):
        return "PARTIAL_MISSING_GT"
    return "CALLED_DIPLOID" if len(values) == 2 else "NON_DIPLOID_GT"

def scaffold_gt_exclusion(reference_call, scaffold_call):
    """Incomplete on both sides is unscorable, rather than a false QC failure."""
    reference_state = call_completeness(reference_call)
    scaffold_state = call_completeness(scaffold_call)
    if scaffold_state != "CALLED_DIPLOID":
        return "SCAFFOLD_"+scaffold_state, reference_state == "CALLED_DIPLOID"
    if reference_state != "CALLED_DIPLOID":
        return "REFERENCE_"+reference_state, True
    if sorted(gt(reference_call)) != sorted(gt(scaffold_call)):
        return "SCAFFOLD_REFERENCE_GT_DISAGREEMENT", True
    return None, False

class Reader:
    def __init__(self, path, chrom, samples=None, role="", duplicate_policy="exclude-conflicts", audit=None):
        self.role = role
        self.duplicate_policy = duplicate_policy
        self.audit = audit
        self.stats = Counter()
        self.membership_only = role in {"panel", "targets"}
        self.vf = pysam.VariantFile(path)
        if chrom not in self.vf.header.contigs:
            raise ValueError(f"{role}: contig {chrom} absent from VCF header: {path}")
        if samples is not None:
            keep = [s for s in samples if s in self.vf.header.samples]
            self.vf.subset_samples(keep)
        self.samples = set(self.vf.header.samples)
        try:
            self.it = self.vf.fetch(chrom)
        except (ValueError, OSError) as e:
            raise ValueError(f"{role}: indexed chromosome access failed for {path}; create a CSI/TBI index. {e}") from e
        self.pending = None
        self.last_pos = 0
        self.n_records = 0
        self.current_conflicts = {}
        self.current = self.next_group()

    def next_group(self):
        rec = self.pending if self.pending is not None else next(self.it, None)
        self.pending = None
        self.current_conflicts = {}
        if rec is None:
            return None
        pos = rec.pos
        if pos < self.last_pos:
            raise ValueError(f"{self.role}: VCF is not position sorted")
        copies = {}
        while rec is not None and rec.pos == pos:
            self.stats["raw_records_read"] += 1
            if not rec.alts or (len(rec.alts) != 1 and not self.membership_only):
                raise ValueError(f"{self.role}: non-biallelic record at {rec.contig}:{pos}; use the SAME normalization/splitting as the phasing pipeline")
            if len(rec.alts)>1:
                self.stats["membership_multiallelic_records_expanded"] += 1
            for alt in rec.alts:
                key = (rec.ref, alt)
                copies.setdefault(key, []).append(rec)
            rec = next(self.it, None)
        next_record = rec
        result = {}
        for key, records in copies.items():
            first = records[0]
            result[key] = first  # Presence is retained, even when every sample is excluded.
            self.n_records += 1
            self.stats["unique_alleles_read"] += 1
            entry = {"class_conflict":False, "samples":{}}
            for rec in records[1:]:
                alt = key[1]
                class_diff = not self.membership_only and class_signature(first)!=class_signature(rec)
                differences = {} if self.membership_only else {s:duplicate_reasons(first,rec,s) for s in sorted(self.samples)}
                bad_samples = [s for s,v in differences.items() if v]
                conflict = class_diff or bool(bad_samples)
                rejected = (conflict and self.duplicate_policy!="exclude-conflicts") or (not self.membership_only and self.duplicate_policy=="error")
                details = dict(matched_ALT=alt, class_fields_differ=class_diff, conflicting_samples=bad_samples,
                               samples_checked=0 if self.membership_only else len(self.samples), membership_only=self.membership_only,
                               n_group_records=len(records), conflict_reasons_by_sample={s:sorted(differences[s]) for s in bad_samples})
                if class_diff:
                    details["class_values"] = [dict(id=r.id or ".", END=r.stop,
                        SVTYPE=info_value(r,"SVTYPE"), SVLEN=info_value(r,"SVLEN")) for r in [first,rec]]
                if bad_samples:
                    from safe_dedup_phasing import snapshot
                    details["phase_differences"] = {s:[snapshot(first,s),snapshot(rec,s)] for s in bad_samples}
                if self.audit:
                    status = ("EXCLUDED_CONFLICT" if not rejected else "CONFLICT") if conflict else ("POLICY_ERROR" if rejected else "COLLAPSED_EQUIVALENT")
                    self.audit.add(self.role,first,rec,status,details)
                if conflict:
                    self.stats["duplicate_conflicts"] += 1
                    entry["class_conflict"] |= class_diff
                    for s in bad_samples:
                        entry["samples"].setdefault(s,set()).update(differences[s])
                if rejected:
                    raise DuplicateConflict(f"{self.role}: duplicate exact allele at {rec.contig}:{pos}; conflicting GT/phase/class or strict policy. Inspect duplicate_audit.tsv; safe_dedup_phasing.py can audit all groups.")
                if not conflict:
                    self.stats["equivalent_duplicate_copies_collapsed"] += 1
            if entry["class_conflict"] or entry["samples"]:
                self.current_conflicts[key] = entry
                self.stats["conflicting_allele_groups"] += 1
                self.stats["conflicting_sample_alleles"] += len(self.samples) if entry["class_conflict"] else len(entry["samples"])
                self.stats["class_conflict_allele_groups"] += int(entry["class_conflict"])
        self.pending = next_record
        self.last_pos = pos
        return pos, result

    def at(self, pos):
        while self.current is not None and self.current[0] < pos:
            self.current = self.next_group()
        return self.current[1] if self.current is not None and self.current[0] == pos else {}

    def conflicts_for(self, pos, allele, sample):
        if self.current is None or self.current[0] != pos:
            return set()
        entry = self.current_conflicts.get(allele, {})
        reasons = set(entry.get("samples", {}).get(sample, set()))
        if entry.get("class_conflict"):
            reasons.add("CLASS")
        return reasons

    def class_conflicted(self, pos, allele):
        return self.current is not None and self.current[0] == pos and self.current_conflicts.get(allele,{}).get("class_conflict",False)

    def close(self):
        self.vf.close()

def gt(call):
    v = call.get("GT")
    return tuple(v) if v is not None else ()

def is_het(call):
    return sorted(gt(call), key=lambda x: -1 if x is None else x) == [0, 1]

def missing_gt(call):
    v = gt(call)
    return len(v) != 2 or any(x is None for x in v)

def block(call, role, args, implicit):
    """Return the phase-block ID, using chromosome-wide phase only when requested."""
    ps = call.get("PS")
    if ps is None:
        if args.missing_ps == "error":
            raise ValueError(f"{role}: phased heterozygote lacks PS. Use --missing-ps chromosome ONLY after confirming chromosome-wide phase/ligation.")
        implicit[role] += 1
        return "IMPLICIT_CHROMOSOME"
    return str(ps)

def write_tsv(path, fields, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, delimiter="\t", fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
